/*
 * sampler.h -- 96-bit reverse-CDT (RCDT) discrete-Gaussian BASE sampler
 *              (scalar reference).
 *
 * This header owns the RCDT *kernel* contract: the constant-time 96-bit
 * borrow-FOLD compare `cdt_scan96`, the two table-parameterized entry
 * points
 * (`sampler_sigma2` for the wide masking / BLISS base sampler, and
 * `noise_magnitude_batch` for the keygen secret-noise magnitude), the
 * grouped 12-byte-per-sample uniform-draw layout, the batch-size /
 * byte-budget macros, the branchless scalar helpers, and the per-set
 * selection of WHICH physical noise table feeds s (sigma_1) and e
 * (sigma_2).
 *
 * It does NOT own: the wide-sampler uniform-y / ApproxExp Bernoulli
 * accept, the keygen vector loop that consumes the magnitudes, nor the
 * sign / zero-fold fold.  This file exposes only the RAW unsigned
 * magnitude scan; the caller supplies the output-indexed sign bit and the
 * candidate-indexed fold bit to the finalizer (see sampler.c).
 *
 * The threshold tables themselves live in tools/rcdt_tables.h (the
 * @@AUTOGEN:rcdt@@ region emitted by tools/gen_rcdt.py) as `static const`
 * arrays; they are MODE-INDEPENDENT for the wide table (sigma_s = 825/256)
 * and per-sigma for the three noise tables (sigma in {0.85, 0.9, 1.0}).
 *
 *   ===================  INV-NOMAX (table invariant)
 * =================== Every threshold row's MID and HIGH 32-bit limb is !=
 * 0xFFFFFFFF (the LOW limb is unconstrained -- it never receives an
 * incoming borrow).  This is what makes the single-compare borrow-FOLD
 * form `b_i = [v_i <_u Z_i + b_{i-1}]` bit-exact to the textbook
 * "less-or-(equal-and-borrow)" 96-bit compare: under INV-NOMAX, Z_i +
 * b_{i-1} <= 0xFFFFFFFE + 1 = 0xFFFFFFFF, so the threshold-side add never
 * wraps.  The invariant constrains only the PUBLIC table and is asserted
 * offline at table-gen (tools/gen_rcdt.py) and re-asserted at runtime by
 * the test; it is therefore invisible to the constant-time argument.  See
 * sampler.c for the full borrow-chain proof.
 *   =========================================================================
 */
#ifndef SHUTTLE_SAMPLER_H
#define SHUTTLE_SAMPLER_H

#include <stddef.h>
#include <stdint.h>

#include "ct.h"     /* ct_barrier_u64, ct_mask_u32 */
#include "params.h" /* SHUTTLE_MODE, THETA, WIDE_RCDT_LEN */

/* ---- batch sizes (carried over from the prior 93-bit baseline; both
 * must be whole 16-sample units so the AVX2 16-lane / AVX512 32-lane SIMD
 * forks tile the mini-batch exactly -- byte-budget / lane-equivalence).
 * ----
 */
#define GAUSS_BATCH 32
#define NOISE_BATCH 32
_Static_assert(GAUSS_BATCH % 16 == 0,
               "GAUSS_BATCH must be a whole number of 16-sample units");
_Static_assert(NOISE_BATCH % 16 == 0,
               "NOISE_BATCH must be a whole number of 16-sample units");

/* ---- per-sample / per-mini-batch random-byte budgets.  Each sample
 * is THETA/8 = 12 bytes (3 x 32-bit limbs); the prior 93-bit baseline
 * masked off 3 bits, the 96-bit version uses the full 12 bytes (same
 * budget). ---- */
#define CDT96_SAMPLE_BYTES \
    (THETA / 8) /* 12 bytes / sample (3x32-bit limbs) */
_Static_assert(CDT96_SAMPLE_BYTES == 12,
               "THETA must be 96 (3x32-bit limbs)");

#define SIGMA2_RAND_BYTES (GAUSS_BATCH * CDT96_SAMPLE_BYTES) /* 384 */
#define NOISE_CDT_BYTES (NOISE_BATCH * CDT96_SAMPLE_BYTES)   /* 384 */
/* 4 candidates share one tail byte: bit0 = sign, bit1 = zero-fold
 * (LSB-first); the caller consumes the whole tail block up front for
 * cross-backend determinism. */
#define NOISE_TAIL_BYTES (NOISE_BATCH / 4) /* 8   */
#define NOISE_MINIBATCH_RAND_BYTES \
    (NOISE_CDT_BYTES + NOISE_TAIL_BYTES) /* 392 */

/* ---- AVX2 sign-flip / borrow mask K (see sampler.c flip-commute lemma).
 * The scalar reference does not use it; it is the canonical name shared
 * with the SIMD forks (sketched in sampler.c comments). ---- */
#define CDT96_FLIP 0x80000000U

/* ===================================================================== *
 *  Wide-Gaussian (SampleDGauss / SampleY) pool-format byte layout        *
 * ===================================================================== *
 * A wide candidate needs a 96-bit CDT word V (x = #{i : V < Z_i}), one
 * byte y, a 64-bit Bernoulli word U (accept iff U < p_hat(x, y)) and a
 * fold bit.  Almost every comparison is decided by the top bits alone, so
 * the stream carries only those; the low bits of a candidate whose top
 * bits tie with a threshold ("ambiguous") come from a small per-lane,
 * per-attempt pool, one unused pool word per ambiguous candidate in
 * candidate order.  Fresh and pool bits are independent and uniform, so
 * an ambiguous candidate sees an exact uniform full-width word and a
 * non-ambiguous one never depends on its low bits: as long as no pool runs
 * out, the emitted law is exactly that of the full-width sampler.  Running
 * out sets `exhausted` and Sign restarts the attempt (per attempt
 * probability below 2^-172, tools/certify_pool.py).
 *
 * Candidate j of a GAUSS_BATCH mini-batch reads the little-endian 64-bit
 * word Q = LE64(batch + 8j):
 *   bit  0        fold bit (drops a z == 0 candidate with probability 1/2)
 *   bits 1..23    u_h, the top SAMPLE_Y_EXP_FRESH_BITS bits of U
 *   bits 24..31   y (Y_BITS = 8, k = 256)
 *   bits 32..63   f, the top 32 bits of V (the high limb v2)
 * The pool block holds SAMPLE_Y_POOL_S_WORDS CDT words (8 bytes each, the
 * low limbs v0 || v1 of V) then SAMPLE_Y_POOL_T_WORDS Bernoulli words
 * (6 bytes each, low SAMPLE_Y_EXP_POOL_BITS bits used as the low bits of
 * U). */
#define SAMPLE_Y_CAND_BYTES 8
/* 256 bytes per mini-batch */
#define SAMPLE_Y_BATCH_BYTES (GAUSS_BATCH * SAMPLE_Y_CAND_BYTES)
#define SAMPLE_Y_EXP_FRESH_BITS 23
#define SAMPLE_Y_EXP_POOL_BITS (64 - SAMPLE_Y_EXP_FRESH_BITS) /* 41 */
#define SAMPLE_Y_POOL_S_WORDS 8
#define SAMPLE_Y_POOL_T_WORDS 10
#define SAMPLE_Y_POOL_S_WORD_BYTES 8
#define SAMPLE_Y_POOL_T_WORD_BYTES 6
#define SAMPLE_Y_POOL_S_BYTES \
    (SAMPLE_Y_POOL_S_WORDS * SAMPLE_Y_POOL_S_WORD_BYTES) /* 64 */
#define SAMPLE_Y_POOL_BYTES  \
    (SAMPLE_Y_POOL_S_BYTES + \
     SAMPLE_Y_POOL_T_WORDS * SAMPLE_Y_POOL_T_WORD_BYTES) /* 124 */
_Static_assert(SAMPLE_Y_EXP_FRESH_BITS + 1 + 8 + 32 == 64,
               "candidate word = fold bit || u_h || y || f");
_Static_assert(SAMPLE_Y_EXP_POOL_BITS <= 8 * SAMPLE_Y_POOL_T_WORD_BYTES,
               "Bernoulli pool word holds the low bits of U");

/* One OUTPUT-indexed sign bit per emitted coefficient, squeezed up front
 * (the output-indexed sign convention).  The magnitude sign of the k-th
 * accepted output is
 * signs[(coefcnt+k)>>3] >> ((coefcnt+k)&7) & 1.  AVX512 over-reads an
 * 8-byte LE window in gauss_finalize_batch, hence SIGN_PAD_AVX512. */
#define SIGN_BYTES_PER_POLY ((N + 7) / 8)
#define SIGN_PAD_AVX512 8

/* ===================================================================== *
 *  Per-set RCDT table selection (which physical noise table per sigma)  *
 * ===================================================================== *
 * The wide table (RCDT_Z) is shared across all three sets (sigma_s =
 * 825/256).  The keygen noise sampler uses sigma_1 for s and sigma_2 for
 * e:
 *   SHUTTLE-128: (sigma_1, sigma_2) = (0.85, 0.85) -> 0.85 (9) / 0.85 (9)
 *   SHUTTLE-256: (sigma_1, sigma_2) = (0.80, 0.90) -> 0.80 (9) / 0.90 (10)
 *   SHUTTLE-512: (sigma_1, sigma_2) = (0.80, 0.80) -> 0.80 (9) / 0.80 (9)
 * (row counts in parentheses; the row count is the largest magnitude the
 * table outputs).
 *
 * RCDT_NOISE_S / RCDT_NOISE_E expand to the table symbol names defined in
 * tools/rcdt_tables.h, so a TU that uses them must include rcdt_tables.h.
 * The `*_ENTRIES` macros give the row counts (used to drive the scan and
 * to size caller buffers); ref/sampler.c static-asserts them against the
 * table sizes.  RCDT_Z_ENTRIES mirrors WIDE_RCDT_LEN from params.h. */
#define RCDT_Z_ENTRIES WIDE_RCDT_LEN /* 36 */
_Static_assert(RCDT_Z_ENTRIES == 36,
               "wide RCDT table is 36 rows (sigma_s=825/256)");

#if SHUTTLE_MODE == 128 /* (0.85, 0.85) */
#    define RCDT_NOISE_S SHUTTLE_RCDT_NOISE_0_85
#    define RCDT_NOISE_E SHUTTLE_RCDT_NOISE_0_85
#    define RCDT_NOISE_S_ENTRIES 9
#    define RCDT_NOISE_E_ENTRIES 9
#elif SHUTTLE_MODE == 256 /* (0.80, 0.90) */
#    define RCDT_NOISE_S SHUTTLE_RCDT_NOISE_0_80
#    define RCDT_NOISE_E SHUTTLE_RCDT_NOISE_0_90
#    define RCDT_NOISE_S_ENTRIES 9
#    define RCDT_NOISE_E_ENTRIES 10
#elif SHUTTLE_MODE == 512 /* (0.80, 0.80) */
#    define RCDT_NOISE_S SHUTTLE_RCDT_NOISE_0_80
#    define RCDT_NOISE_E SHUTTLE_RCDT_NOISE_0_80
#    define RCDT_NOISE_S_ENTRIES 9
#    define RCDT_NOISE_E_ENTRIES 9
#else
#    error "Unsupported SHUTTLE_MODE (expected 128, 256, or 512)"
#endif

/* The secret-key encoding bounds are the noise supports: |s| <= the
 * sigma_1 table's row count, and e' = e + delta with the RoundB rounding
 * error delta in (-alpha_b/2, alpha_b/2]. */
_Static_assert(BS_ENC == RCDT_NOISE_S_ENTRIES,
               "BS_ENC must equal the sigma_1 noise support");
_Static_assert(BE_ENC == RCDT_NOISE_E_ENTRIES + ALPHA_B / 2,
               "BE_ENC must equal the sigma_2 noise support + alpha_b/2");

/* ===================================================================== *
 *  Branchless scalar helpers (all backends share the contract)         *
 * ===================================================================== */

/* little-endian 32-bit load: p[0] | p[1]<<8 | p[2]<<16 | p[3]<<24.  Reads
 * the full 32 bits (NO 31-bit mask -- that was the 93-bit shortcut). */
static inline uint32_t load_le32(const uint8_t *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

/* constant-time unsigned less-than at FULL 32-bit width via a 64-bit
 * subtract: the borrow-out of (a-b) lands in bit 32, so >>32 & 1 is
 * exactly [a <_u b]. Exact for all 32-bit a,b -- this is the scalar oracle
 * the SIMD must match. */
static inline uint32_t ct_lt_u32(uint32_t a, uint32_t b)
{
    return (uint32_t)(((uint64_t)a - (uint64_t)b) >> 32) & 1u;
}

/* 1 iff x == 0, else 0 (constant-time).  (x-1) borrows out only when x==0.
 */
static inline uint32_t ct_is_zero_u32(uint32_t x)
{
    return (uint32_t)(((uint64_t)x - 1u) >> 32) & 1u;
}

/* constant-time select: bit ? a : b (bit must be 0 or 1). */
static inline int32_t ct_sel_i32(uint32_t bit, int32_t a, int32_t b)
{
    uint32_t m = (uint32_t)0u - (bit & 1u); /* 0xFFFFFFFF if bit, else 0 */
    return (int32_t)((m & (uint32_t)a) | (~m & (uint32_t)b));
}

/* little-endian 64-bit load. */
static inline uint64_t load_le64(const uint8_t *p)
{
    return (uint64_t)load_le32(p) | ((uint64_t)load_le32(p + 4) << 32);
}

/* ---- pool-format helpers (SampleY; all backends share them) ---- */

/* 1 iff the fresh high limb f ties with the high limb of some row of the
 * public table Z (then the low limbs decide the row compare).  The rows
 * whose high limb is 0 make f == 0 ambiguous too. */
static inline uint32_t cdt_top_ambiguous(uint32_t f, const uint32_t Z[][3],
                                         int entries)
{
    uint32_t a = 0;
    int i;
    for (i = 0; i < entries; i++)
        a |= ct_is_zero_u32(f ^ Z[i][2]); /* ct: no branch */
    return a;
}

/* Index of the pool word for a candidate with ambiguity flag amb (0/1):
 * the current count c, which then advances by amb; `exhausted` records an
 * ambiguous candidate with c >= words (no word left). */
static inline uint32_t pool_take(uint32_t *cnt, uint32_t *exhausted,
                                 uint32_t amb, uint32_t words)
{
    uint32_t idx = *cnt;
    *exhausted |= amb & (1u ^ ct_lt_u32(idx, words)); /* ct: no branch */
    *cnt = idx + amb;                                 /* ct: no branch */
    return idx;
}

/* Constant-time w[idx] (0 when idx >= words): masked ORs over every word,
 * no secret-dependent address.  The barrier keeps the compiler from
 * turning the masked OR back into a branch on the secret index. */
static inline uint32_t pool_select_u32(const uint32_t *w, uint32_t words,
                                       uint32_t idx)
{
    uint32_t r = 0, k;
    for (k = 0; k < words; k++) {
        uint32_t m = ct_mask_u32(ct_is_zero_u32(idx ^ k));
        r |= w[k] & m; /* ct: no branch */
    }
    return r;
}
static inline uint64_t pool_select_u64(const uint64_t *w, uint32_t words,
                                       uint32_t idx)
{
    uint64_t r = 0;
    uint32_t k;
    for (k = 0; k < words; k++) {
        uint64_t m = ct_barrier_u64((uint64_t)0 - ct_is_zero_u32(idx ^ k));
        r |= w[k] & m; /* ct: no branch */
    }
    return r;
}

/* ===================================================================== *
 *  Public API                                                          *
 * ===================================================================== */

/* Core RCDT scan over an arbitrary public table Z[entries][3] (satisfying
 * INV-NOMAX).  Reads the grouped 12-byte-per-sample layout
 * (group*96 + j*32 + lane*4, group = s>>3, lane = s&7) from `rand` and
 * writes `batch` int32 magnitudes to `out` in sample order. Constant-time:
 * the loop count is the PUBLIC table length, no secret-dependent
 * branch/index/shift. The scalar reference; the SIMD forks supply
 * cdt_scan96_avx2 / cdt_scan96_avx512 (bit-identical). */
void cdt_scan96(int32_t *out, const uint8_t *rand, const uint32_t Z[][3],
                int entries, int batch);

/* ===================================================================== *
 *  Pool of one SampleY lane (per attempt)                               *
 * ===================================================================== *
 * s_lo[k] / s_hi[k]: the v0 / v1 limbs of CDT pool word k; t[k]: the
 * SAMPLE_Y_EXP_POOL_BITS-bit low part of Bernoulli pool word k.  cnt_s /
 * cnt_t count the ambiguous candidates of each kind so far (every
 * candidate of every processed mini-batch); candidate number c of a kind
 * takes word c, and `exhausted` records an ambiguous candidate that finds
 * no word left.  Every field is secret. */
typedef struct {
    uint32_t s_lo[SAMPLE_Y_POOL_S_WORDS];
    uint32_t s_hi[SAMPLE_Y_POOL_S_WORDS];
    uint64_t t[SAMPLE_Y_POOL_T_WORDS];
    uint32_t cnt_s, cnt_t, exhausted;
} gauss_pool;

/* Load the SAMPLE_Y_POOL_BYTES pool block at `rand` and reset the
 * counters. */
void gauss_pool_load(gauss_pool *p, const uint8_t *rand);

/* Wide base sampler (RCDT_Z, sigma_s = 825/256) over one GAUSS_BATCH
 * mini-batch of candidate words at `batch`: x_out[j] = #{i : V_j < Z_i}
 * for V_j = f_j * 2^64 + (CDT pool word taken by candidate j).  Advances
 * pool->cnt_s / pool->exhausted.  The y / ApproxExp / sign steps live in
 * the caller. */
void sampler_sigma2(int32_t *x_out, const uint8_t *batch,
                    gauss_pool *pool);

/* Bernoulli words of one mini-batch: u_out[j] = u_h_j * 2^41 + (Bernoulli
 * pool word taken by candidate j); candidate j is ambiguous iff u_h_j ==
 * p_hat[j] >> 41.  Advances pool->cnt_t / pool->exhausted. */
void gauss_resolve_u(uint64_t *u_out, const uint8_t *batch,
                     const uint64_t *p_hat, gauss_pool *pool);

/* Keygen secret-noise magnitude scan over a noise table (RCDT_NOISE_S /
 * RCDT_NOISE_E), NOISE_BATCH samples; reads NOISE_CDT_BYTES from `rand`.
 * Returns RAW unsigned magnitudes; the caller applies the sign and
 * the 1/2 zero-fold rejection from the tail bytes.  Generalized to take
 * the table
 * + entries because SHUTTLE-256 needs TWO distinct noise tables. */
void noise_magnitude_batch(int32_t *m_out, const uint8_t *rand,
                           const uint32_t Z[][3], int entries);

/* ===================================================================== *
 *  Wide-Gaussian per-candidate finalize (SampleDGauss step 5-8)         *
 * ===================================================================== *
 * Combines the base magnitude x, the uniform byte y, the Q64 ApproxExp
 * threshold p_hat, the resolved 64-bit Bernoulli word u (gauss_resolve_u),
 * the OUTPUT-indexed sign bit and the candidate's fold bit into the signed
 * wide-Gaussian coefficient (or a rejection).  Returns the {0,1} keep flag
 * = (u < p_hat) and not (256x + y == 0 and fold_bit == 1); *out =
 * (-1)^sign * (256x + y).  The output sign cannot influence acceptance. */
int gauss_finalize(int32_t *out, int32_t x, int32_t y, uint64_t p_hat,
                   uint64_t u, uint32_t sign_bit, uint32_t fold_bit);

/* ===================================================================== *
 *  Vectorized SIGN-INDEPENDENT gauss finalize precompute (SIMD only)     *
 * ===================================================================== *
 *  Vectorizes the per-candidate part of gauss_finalize that does NOT     *
 *  depend on the OUTPUT-indexed sign bit (which is only known one accept *
 *  at a time): over a whole GAUSS_BATCH mini-batch it computes, for      *
 *  every candidate j in [0,GAUSS_BATCH),                                 *
 *                                                                        *
 *      cand[j]    = WIDE_K*x[j] + y[j]            (256x+y, int32, exact) *
 *      accept[j]  = ( u[j] <_u p_hat[j] )         (0/1, the 64-bit       *
 *                                                  Bernoulli compare)   *
 *      z0[j]      = ( cand[j] == 0 )              (0/1, the zero-fold) *
 *      negcand[j] = -cand[j]                                             *
 *                                                                        *
 *  EVERY op is an EXACT integer op (no float, no rounding): the 64-bit   *
 *  UNSIGNED compare is bit-identical to the scalar ct_lt_u64 (avx2: the  *
 *  high-bit sign-flip + signed cmpgt; avx512: native cmplt_epu64_mask).  *
 *  So accept[]/z0[]/cand[]/negcand[] are BIT-IDENTICAL to GAUSS_BATCH    *
 *  scalar gauss_finalize calls; the caller finishes each candidate with  *
 *  the cheap OUTPUT-indexed-sign zero-fold + compaction (byte-exact      *
 *  schedule, KAT-preserving).  Constant-time: pure data-oblivious SIMD   *
 *  arithmetic, no branch / gather / v-dependent index (see sampler.c).   *
 *                                                                        *
 *  Defined ONLY in the SIMD forks (avx2/avx512 sampler.c) under          *
 *  USE_AVX{2,512}_SAMPLER; ref/sampler.c has no SIMD body so it is NOT   *
 *  declared there.  `accept` and `z0` are written as int32 0/1 flags. */
#if (defined(USE_AVX2_SAMPLER) && defined(__AVX2__)) || \
    (defined(USE_AVX512_SAMPLER) && defined(__AVX512F__))
void gauss_finalize_batch(int32_t *cand, int32_t *negcand, int32_t *accept,
                          int32_t *z0, const int32_t *x, const int32_t *y,
                          const uint64_t *p_hat, const uint64_t *u,
                          int batch);
#endif

#endif /* SHUTTLE_SAMPLER_H */
