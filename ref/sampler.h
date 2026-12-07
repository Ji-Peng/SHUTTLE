/*
 * sampler.h -- 96-bit reverse-CDT discrete-Gaussian base sampler and
 * SampleY pool-format primitives.
 *
 * Owns two Gaussian sampling surfaces:
 *   1. Keygen secret-noise magnitude (`cdt_scan96`,
 * `noise_magnitude_batch`) over the 96-bit reverse-CDT noise tables
 * (`SHUTTLE_RCDT_NOISE_*`).
 *   2. Signing wide-Gaussian candidate sampling (`SampleY`, `r = 825`,
 *      `k = 256`, `sigma_s = 825/256`) over `SHUTTLE_RCDT_Z` using lazy
 * pool resolution: each candidate reads 16 fresh CDT bits, an 8-bit
 * uniform `y`, and an 8-bit fresh Bernoulli byte `u_h`, drawing low bits
 * from per-attempt CDT, Bernoulli, and zero-fold pools only on ties /
 * zero candidates, and comparing the 63-bit uniform word `U` against the
 * Q63 threshold `shuttle_exp63_thr(x, y)`.
 *
 * INV-NOMAX table invariant (asserted offline in tools/gen_rcdt.py): every
 * RCDT row has mid and high 32-bit limbs != 0xFFFFFFFF, so folding the
 * incoming borrow into the threshold limb `Z_i + b_{i-1}` never wraps 32
 * bits.
 */
#ifndef SHUTTLE_SAMPLER_H
#define SHUTTLE_SAMPLER_H

#include <stddef.h>
#include <stdint.h>

#include "ct.h"
#include "params.h"

/* Mini-batch sizes (multiples of 16 so 16/32-lane SIMD kernels tile
 * cleanly). */
#define GAUSS_BATCH 32
#define NOISE_BATCH 32
_Static_assert(GAUSS_BATCH == 32,
               "SampleY mini-batch size is 32 candidates");
_Static_assert(NOISE_BATCH % 16 == 0,
               "NOISE_BATCH must be a whole number of 16-sample units");

/* Keygen noise (ExpandS) per-mini-batch byte layout (unchanged). */
#define CDT96_SAMPLE_BYTES \
    (THETA / 8) /* 12 bytes / sample (3x32-bit limbs) */
_Static_assert(CDT96_SAMPLE_BYTES == 12,
               "THETA must be 96 (3x32-bit limbs)");

#define NOISE_CDT_BYTES (NOISE_BATCH * CDT96_SAMPLE_BYTES) /* 384 */
#define NOISE_TAIL_BYTES (NOISE_BATCH / 4)                 /* 8   */
#define NOISE_MINIBATCH_RAND_BYTES \
    (NOISE_CDT_BYTES + NOISE_TAIL_BYTES) /* 392 */

/* Sign-flip bias used by the AVX2 signed-compare RCDT scan. */
#define CDT96_FLIP 0x80000000U

/* ===================================================================== *
 *  SampleY single-stream pool-format layout                              *
 * ===================================================================== *
 * One continuous candidate stream produces all KVEC*N coefficients of y
 * across polynomial boundaries, carved from SAMPLE_Y_LANES
 * domain-separated XOF sub-streams XOF(0x08 || seed_y || LE8(j)), 0 <= j <
 * SAMPLE_Y_LANES, concatenated in lane-major units of SAMPLE_Y_LANES *
 * SAMPLE_Y_LANE_UNIT_BYTES bytes (lane 0's U bytes, then lane 1's U bytes,
 * ...):
 *
 *   - SHA3_MODE: L = 8 lanes; at SHUTTLE_MODE == 128, SHAKE128 with
 *     U = 168 B (one SHAKE128 rate block per lane, 1344 B unit); at
 *     SHUTTLE_MODE in {256, 512}, SHAKE256 with U = 136 B (one SHAKE256
 *     rate block per lane, 1088 B unit), matching 8-way Keccak-f[1600]
 *     without block splitting.
 *   - NGCC default mode: L = 16 SM3 Hash_DRBG XOF lanes, U = 128 B
 *     (4 * SM3XOF_OUTLEN = XOF_SQUEEZE_GRANULARITY_BYTES).  Under SM3
 *     Hash_DRBG each squeeze call hashes U/32 counter blocks SM3(V + i)
 * and then performs one DRBG state update (plus a 16x16 word transpose in
 *     16-way SIMD).  Choosing U = 128 B amortizes that per-call update and
 *     transpose 4x over U = 32 B while keeping each 2048 B unit compact
 *     enough (~6.2 / 10.2 / 19.6 units on average for modes 128 / 256 /
 * 512) to avoid large trailing-unit waste.
 *
 * Per-attempt stream layout:
 *   1. Sign block: SAMPLE_Y_SIGN_BYTES = ceil(KVEC * N / 8) bytes; bit k
 *      (signs[k >> 3] >> (k & 7)) & 1 signs the k-th accepted output.
 *   2. Pool block (898 / 1071 / 1418 B for modes 128 / 256 / 512):
 *        - SAMPLE_Y_POOL_S_WORDS = 33 / 37 / 45 CDT words of 10 B LE
 *          (80 bits each),
 *        - SAMPLE_Y_POOL_T_WORDS = 80 / 99 / 136 Bernoulli words of 7 B LE
 *          (low 55 bits used; bit 55 ignored),
 *        - SAMPLE_Y_POOL_F_WORDS = 1 / 1 / 2 zero-fold words of 8 B LE
 *          (64 / 64 / 128 bits total).
 *   3. Up to SAMPLE_Y_BATCH_CAP mini-batches of 128 B (32 candidates
 *      each):
 *        - [0..63]   : 32 x 2 B LE16 fresh CDT top word f (16 bits)
 *        - [64..95]  : 32 x 1 B uniform low Gaussian part y in {0..255}
 *        - [96..127] : 32 x 1 B fresh Bernoulli top byte u_h (8 bits)
 *
 * CDT draw: 96-bit word V = f * 2^80 + w_s; ambiguous iff f == 0 or f
 * equals the top 16 bits (row[2] >> 16) of a SHUTTLE_RCDT_Z row, in which
 * case w_s is the next 80-bit word from the CDT pool. Zero-fold draw (over
 * consumed candidates up to KVEC * N): when z = 256 * x + y == 0, `fold`
 * is the next bit from the zero-fold pool. Bernoulli draw (over consumed
 * candidates up to KVEC * N): 63-bit word U = u_h * 2^55 + w_t compared
 * against Q63 thr; ambiguous iff u_h == (thr >> 55), in which case w_t is
 * the next 55-bit word from the Bernoulli pool. Candidate z is accepted
 * iff U <_u thr and not (z == 0 and fold == 1). If any pool overflows or
 * KVEC * N outputs are not produced within SAMPLE_Y_BATCH_CAP
 * mini-batches, SampleY returns 1 and Sign restarts under the next kappa.
 */
#if defined(SHA3_MODE)
#    define SAMPLE_Y_LANES 8
#    if SHUTTLE_MODE == 128
#        define SAMPLE_Y_LANE_UNIT_BYTES 168
#    else
#        define SAMPLE_Y_LANE_UNIT_BYTES 136
#    endif
#else
#    define SAMPLE_Y_LANES 16
#    define SAMPLE_Y_LANE_UNIT_BYTES 128
#endif
#define SAMPLE_Y_UNIT_BYTES (SAMPLE_Y_LANES * SAMPLE_Y_LANE_UNIT_BYTES)
_Static_assert((SAMPLE_Y_LANES & (SAMPLE_Y_LANES - 1)) == 0,
               "SAMPLE_Y_LANES must be a power of two");

#define SAMPLE_Y_SIGN_BYTES ((KVEC * N + 7) / 8)
#define SAMPLE_Y_SIGN_PAD 8

#define SAMPLE_Y_CDT_FRESH_BYTES 2
#define SAMPLE_Y_CDT_FRESH_BITS 16
#define SAMPLE_Y_CDT_POOL_BITS (THETA - SAMPLE_Y_CDT_FRESH_BITS) /* 80 */
#define SAMPLE_Y_CDT_RAND_BYTES \
    (GAUSS_BATCH * SAMPLE_Y_CDT_FRESH_BYTES) /* 64 */

#define SAMPLE_Y_Y_RAND_BYTES GAUSS_BATCH /* 32 */

#define SAMPLE_Y_TAIL_FRESH_BYTES 1
#define SAMPLE_Y_TAIL_FRESH_BITS 8
#define SAMPLE_Y_TAIL_POOL_BITS 55
#define SAMPLE_Y_TAIL_BITS \
    (SAMPLE_Y_TAIL_FRESH_BITS + SAMPLE_Y_TAIL_POOL_BITS) /* 63 */
#define SAMPLE_Y_TAIL_RAND_BYTES \
    (GAUSS_BATCH * SAMPLE_Y_TAIL_FRESH_BYTES) /* 32 */

#define SAMPLE_Y_BATCH_BYTES                           \
    (SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES + \
     SAMPLE_Y_TAIL_RAND_BYTES) /* 128 */

#if SHUTTLE_MODE == 128
#    define SAMPLE_Y_POOL_S_WORDS 33
#    define SAMPLE_Y_POOL_T_WORDS 80
#    define SAMPLE_Y_POOL_T_STRIDE 80
#    define SAMPLE_Y_POOL_T_ALLOC 96
#    define SAMPLE_Y_POOL_F_WORDS 1
#elif SHUTTLE_MODE == 256
#    define SAMPLE_Y_POOL_S_WORDS 37
#    define SAMPLE_Y_POOL_T_WORDS 99
#    define SAMPLE_Y_POOL_T_STRIDE 112
#    define SAMPLE_Y_POOL_T_ALLOC 128
#    define SAMPLE_Y_POOL_F_WORDS 1
#elif SHUTTLE_MODE == 512
#    define SAMPLE_Y_POOL_S_WORDS 45
#    define SAMPLE_Y_POOL_T_WORDS 136
#    define SAMPLE_Y_POOL_T_STRIDE 144
#    define SAMPLE_Y_POOL_T_ALLOC 160
#    define SAMPLE_Y_POOL_F_WORDS 2
#else
#    error "Unsupported SHUTTLE_MODE (expected 128, 256, or 512)"
#endif
#define SAMPLE_Y_POOL_S_STRIDE 48
#define SAMPLE_Y_POOL_S_WORD_BYTES 10
#define SAMPLE_Y_POOL_S_BYTES \
    (SAMPLE_Y_POOL_S_WORDS * SAMPLE_Y_POOL_S_WORD_BYTES)

#define SAMPLE_Y_POOL_T_WORD_BYTES 7
#define SAMPLE_Y_POOL_T_BYTES \
    (SAMPLE_Y_POOL_T_WORDS * SAMPLE_Y_POOL_T_WORD_BYTES)

#define SAMPLE_Y_POOL_F_WORD_BYTES 8
#define SAMPLE_Y_POOL_F_BYTES \
    (SAMPLE_Y_POOL_F_WORDS * SAMPLE_Y_POOL_F_WORD_BYTES)
#define SAMPLE_Y_POOL_F_BITS (64 * SAMPLE_Y_POOL_F_WORDS)

#define SAMPLE_Y_POOL_BYTES                          \
    (SAMPLE_Y_POOL_S_BYTES + SAMPLE_Y_POOL_T_BYTES + \
     SAMPLE_Y_POOL_F_BYTES) /* 898 / 1071 / 1418 B */

#if SHUTTLE_MODE == 128
#    define SAMPLE_Y_BATCH_CAP 73
#elif SHUTTLE_MODE == 256
#    define SAMPLE_Y_BATCH_CAP 120
#elif SHUTTLE_MODE == 512
#    define SAMPLE_Y_BATCH_CAP 231
#else
#    error "Unsupported SHUTTLE_MODE (expected 128, 256, or 512)"
#endif

_Static_assert(SAMPLE_Y_CDT_FRESH_BITS == 8 * SAMPLE_Y_CDT_FRESH_BYTES,
               "CDT fresh width is 2 whole bytes (16 bits)");
_Static_assert(SAMPLE_Y_CDT_POOL_BITS == 8 * SAMPLE_Y_POOL_S_WORD_BYTES,
               "CDT pool word is 10 whole bytes (80 bits)");
_Static_assert(
    SAMPLE_Y_POOL_S_WORDS <= SAMPLE_Y_POOL_S_STRIDE &&
        (SAMPLE_Y_POOL_S_STRIDE % 16) == 0,
    "CDT pool stride covers SAMPLE_Y_POOL_S_WORDS in 16-lane blocks");
_Static_assert(SAMPLE_Y_TAIL_FRESH_BITS == 8 * SAMPLE_Y_TAIL_FRESH_BYTES,
               "tail fresh byte is 8-bit u_h");
_Static_assert(SAMPLE_Y_TAIL_POOL_BITS ==
                   8 * SAMPLE_Y_POOL_T_WORD_BYTES - 1,
               "Bernoulli pool word uses low 55 bits of 7 bytes");
_Static_assert(
    SAMPLE_Y_POOL_T_WORDS <= SAMPLE_Y_POOL_T_STRIDE &&
        (SAMPLE_Y_POOL_T_STRIDE % 16) == 0 &&
        SAMPLE_Y_POOL_T_STRIDE <= SAMPLE_Y_POOL_T_ALLOC &&
        (SAMPLE_Y_POOL_T_ALLOC % 32) == 0,
    "Bernoulli pool stride/alloc cover SAMPLE_Y_POOL_T_WORDS cleanly");
_Static_assert(SAMPLE_Y_POOL_F_BITS == 8 * SAMPLE_Y_POOL_F_BYTES &&
                   SAMPLE_Y_POOL_F_WORDS <= 2,
               "Zero-fold pool consists of 1 or 2 64-bit words");
_Static_assert(SAMPLE_Y_TAIL_BITS == 63,
               "Bernoulli threshold comparison is Q63");
_Static_assert(SAMPLE_Y_BATCH_BYTES == 128,
               "SampleY mini-batch is 128 bytes");

/* ===================================================================== *
 *  Per-set RCDT table selection (noise tables for ExpandS; wide table)   *
 * ===================================================================== */
#define RCDT_Z_ENTRIES WIDE_RCDT_LEN /* 36 */
_Static_assert(RCDT_Z_ENTRIES == 36,
               "wide RCDT table is 36 rows (sigma_s=825/256)");

#if SHUTTLE_MODE == 128
#    define RCDT_NOISE_S SHUTTLE_RCDT_NOISE_0_85
#    define RCDT_NOISE_E SHUTTLE_RCDT_NOISE_0_85
#    define RCDT_NOISE_S_ENTRIES 9
#    define RCDT_NOISE_E_ENTRIES 9
#elif SHUTTLE_MODE == 256
#    define RCDT_NOISE_S SHUTTLE_RCDT_NOISE_0_80
#    define RCDT_NOISE_E SHUTTLE_RCDT_NOISE_0_90
#    define RCDT_NOISE_S_ENTRIES 9
#    define RCDT_NOISE_E_ENTRIES 10
#elif SHUTTLE_MODE == 512
#    define RCDT_NOISE_S SHUTTLE_RCDT_NOISE_0_80
#    define RCDT_NOISE_E SHUTTLE_RCDT_NOISE_0_80
#    define RCDT_NOISE_S_ENTRIES 9
#    define RCDT_NOISE_E_ENTRIES 9
#endif

_Static_assert(BS_ENC == RCDT_NOISE_S_ENTRIES,
               "BS_ENC must equal the sigma_1 noise support");
_Static_assert(BE_ENC == RCDT_NOISE_E_ENTRIES + ALPHA_B / 2,
               "BE_ENC must equal the sigma_2 noise support + alpha_b/2");

/* ===================================================================== *
 *  Branchless little-endian & constant-time helpers                      *
 * ===================================================================== */

static inline uint32_t load_le16(const uint8_t *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8);
}

static inline uint32_t load_le24(const uint8_t *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16);
}

static inline uint32_t load_le32(const uint8_t *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static inline uint64_t load_le64(const uint8_t *p)
{
    return (uint64_t)load_le32(p) | ((uint64_t)load_le32(p + 4) << 32);
}

static inline uint32_t ct_lt_u32(uint32_t a, uint32_t b)
{
    uint32_t r = (uint32_t)(((uint64_t)a - (uint64_t)b) >> 32) & 1u;
    return ct_barrier_u32(r);
}

static inline uint32_t ct_is_zero_u32(uint32_t x)
{
    uint32_t r = (uint32_t)(((uint64_t)x - 1u) >> 32) & 1u;
    return ct_barrier_u32(r);
}

static inline int32_t ct_sel_i32(uint32_t bit, int32_t a, int32_t b)
{
    return ct_select_i32(bit, a, b);
}

/* 1u iff the 16-bit fresh CDT word f is 0 or matches Z[i][2] >> 16 for
 * some row i in [0, entries) (in which case the low 80 bits from the pool
 * decide). */
static inline uint32_t cdt_top16_ambiguous(uint32_t f,
                                           const uint32_t Z[][3],
                                           int entries)
{
    uint32_t a = ct_is_zero_u32(f);
    int i;
    for (i = 0; i < entries; i++) {
        a |= ct_is_zero_u32(f ^ (Z[i][2] >> 16)); /* ct: no branch */
    }
    return a;
}

/* 1u iff the 8-bit fresh Bernoulli top byte u_h equals thr63 >> 55.
 * When thr63 >= 2^63 (at y == 0), thr63 >> 55 >= 0x100 > u_h, so
 * tail_ambiguous is 0 without consuming a pool word. */
static inline uint32_t tail_ambiguous(uint32_t u_h, uint64_t thr63)
{
    return ct_is_zero_u32((u_h & 0xFFu) ^
                          (uint32_t)(thr63 >> SAMPLE_Y_TAIL_POOL_BITS));
}

/* Returns current pool counter idx, advances *cnt by amb (0/1), and sets
 * *exhausted if amb == 1 with idx >= words. */
static inline uint32_t pool_take(uint32_t *cnt, uint32_t *exhausted,
                                 uint32_t amb, uint32_t words)
{
    uint32_t idx = *cnt;
    *exhausted |= amb & (1u ^ ct_lt_u32(idx, words)); /* ct: no branch */
    *cnt = idx + amb;                                 /* ct: no branch */
    return idx;
}

/* Constant-time full-scan pool word read (0 when idx >= words). */
static inline uint32_t pool_select_u32(const uint32_t *w, uint32_t words,
                                       uint32_t idx)
{
    uint32_t r = 0;
    uint32_t k;
    for (k = 0; k < words; k++) {
        uint32_t m =
            ct_mask_u32(ct_is_zero_u32(idx ^ k)); /* ct: no branch */
        r |= w[k] & m;                            /* ct: no branch */
    }
    return r;
}

static inline uint64_t pool_select_u64(const uint64_t *w, uint32_t words,
                                       uint32_t idx)
{
    uint64_t r = 0;
    uint32_t k;
    for (k = 0; k < words; k++) {
        uint64_t m =
            ct_mask_u64(ct_is_zero_u32(idx ^ k)); /* ct: no branch */
        r |= w[k] & m;                            /* ct: no branch */
    }
    return r;
}

/* Constant-time bit read from `fwords` 64-bit zero-fold words (0 when
 * idx >= 64 * fwords). */
static inline uint32_t pool_select_bit(const uint64_t *fw, uint32_t fwords,
                                       uint32_t idx)
{
    uint64_t w = pool_select_u64(fw, fwords, idx >> 6);
    return (uint32_t)(ct_shr_u64(w, idx & 63u) & 1u);
}

/* ===================================================================== *
 *  SampleY per-attempt pool state                                        *
 * ===================================================================== */
typedef struct {
    uint32_t
        s_lo[SAMPLE_Y_POOL_S_STRIDE]; /* bits 0..31 of 80-bit CDT word  */
    uint32_t
        s_mid[SAMPLE_Y_POOL_S_STRIDE]; /* bits 32..63 of 80-bit CDT word */
    uint32_t
        s_hi[SAMPLE_Y_POOL_S_STRIDE];  /* bits 64..79 of 80-bit CDT word */
    uint64_t t[SAMPLE_Y_POOL_T_ALLOC]; /* 55-bit Bernoulli tail word    */
    uint64_t f[SAMPLE_Y_POOL_F_WORDS]; /* 64-bit zero-fold bit words    */
#if defined(USE_AVX512_SAMPLER) || defined(USE_AVX2_SAMPLER)
    uint32_t cb[SAMPLE_Y_POOL_S_STRIDE];
    uint32_t fw32[8];
#endif
#if defined(USE_AVX2_SAMPLER)
    uint8_t t_plane[7][SAMPLE_Y_POOL_T_ALLOC];
#endif
#if defined(USE_AVX512_SAMPLER)
    uint32_t t_lo[SAMPLE_Y_POOL_T_ALLOC];
    uint32_t t_hi[SAMPLE_Y_POOL_T_ALLOC];
#endif
    uint32_t cnt_s, cnt_t, cnt_f, exhausted;
} gauss_pool;

/* Synchronize derived SIMD pool tables (cb, t_plane / t_lo+t_hi, fw32)
 * from p->s_{lo,mid,hi}, p->t, and p->f.  No-op in scalar builds; called
 * by gauss_pool_load and whenever callers/tests mutate pool arrays
 * directly. */
void gauss_pool_prepare(gauss_pool *p);

/* ===================================================================== *
 *  Public API                                                            *
 * ===================================================================== */

/* Keygen / generic 96-bit borrow-fold RCDT scan over grouped 12-byte
 * draws. */
void cdt_scan96(int32_t *out, const uint8_t *rand, const uint32_t Z[][3],
                int entries, int batch);

void noise_magnitude_batch(int32_t *m_out, const uint8_t *rand,
                           const uint32_t Z[][3], int entries);

/* Load the SAMPLE_Y_POOL_BYTES SampleY pool block at `rand` and reset pool
 * counters. */
void gauss_pool_load(gauss_pool *p, const uint8_t *rand);

/* Base sampler over one 32-candidate mini-batch of 2-byte LE16 fresh CDT
 * words at `cdt_rand` (64 B), resolving ties from `pool`. */
void sampler_sigma2(int32_t *x_out, const uint8_t *cdt_rand,
                    gauss_pool *pool);

/* Q63 acceptance thresholds thr[0..31] = shuttle_exp63_thr(x[j], y[j]). */
void sampler_thresh63_batch(uint64_t *thr, const int32_t *x,
                            const uint8_t *y);

/* Single-candidate SampleY accept / zero-fold / output-sign finalize.
 * Accepts iff ((u_h << 55) | tail_lo) <_u thr63 and not (256*x + y == 0
 * and (fold_bit & 1) == 1); writes (-1)^sign_bit * (256*x + y) to *out. */
int gauss_finalize(int32_t *out, uint32_t x, uint32_t y, uint64_t thr63,
                   uint32_t u_h, uint64_t tail_lo, uint32_t fold_bit,
                   uint32_t sign_bit);

/* Mini-batch finalize stopped when *coefcnt reaches `len`.  Advances
 * pool->cnt_f / pool->cnt_t / pool->exhausted over consumed candidates and
 * returns the number of candidates consumed (0..GAUSS_BATCH).  `signs`
 * must be readable 8 bytes past `(len + 7) / 8`. */
int gauss_finalize_batch(int32_t *r, size_t *coefcnt, size_t len,
                         const int32_t *x, const uint8_t *y,
                         const uint64_t *thr, const uint8_t *rej,
                         const uint8_t *signs, gauss_pool *pool);

#if defined(USE_AVX512_SAMPLER)
int gauss_minibatch_avx512(int32_t *r, size_t *coefcnt, size_t len,
                           const uint8_t *batch, const uint8_t *signs,
                           gauss_pool *pool);
size_t gauss_minibatch_run_avx512(int32_t *r, size_t *coefcnt, size_t len,
                                  const uint8_t *batches,
                                  size_t avail_bytes, size_t max_batches,
                                  const uint8_t *signs, gauss_pool *pool);
#endif

#if defined(USE_AVX2_SAMPLER)
int gauss_minibatch_avx2(int32_t *r, size_t *coefcnt, size_t len,
                         const uint8_t *batch, const uint8_t *signs,
                         gauss_pool *pool);
#endif

#endif /* SHUTTLE_SAMPLER_H */
