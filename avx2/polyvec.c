/*
 * polyvec.c -- vector-level XOF-driven sampling surface (AVX2 FORK).
 *
 * =========================================================================
 *  What this is
 * =========================================================================
 * This is the AVX2 fork of ref/polyvec.c.  It is BYTE-EXACT to the scalar
 * reference: every Expand / Sample routine consumes the IDENTICAL PRNG
 * stream (same nonces, same order, same amount) and produces the IDENTICAL
 * sampled coefficients, so make check-kat reproduces the EXACT ref
 * NGCC/SHA3 hashes. Only the INSTRUCTION SELECTION of two hot inner loops
 * changes:
 *
 *   1. ExpandA uniform-[0,q) rejection scan (uniform_reject_chunk):
 *      vectorized to a 16-wide AVX2 reject + BMI2 (pdep/pext) compaction,
 *      consuming the SAME contiguous 2-byte candidates in the SAME
 * ascending order with the SAME mask + unsigned-q test as the scalar
 *      us_next_candidate -> dst stream.  (ExpandA is ~25% of Sign and
 *      ~83% of Verify -- the headline lever.)
 *
 *   2. ExpandS / SampleY BaseSampler magnitude scan goes through the AVX2
 *      cdt_scan96 (the sampler.c fork), which is bit-identical to the
 *      scalar borrow chain.  The wide-Gaussian finalize, the
 * zero-fold/sign logic and the ApproxExp Bernoulli
 * (approx_exp_accept_q64_x4) are kept scalar (cheap per candidate, already
 * bit-exact, low register pressure)
 *      -- they are called from this file gauss_stream_chunk /
 * noise_minibatch exactly as the scalar reference does.
 *
 * Everything else (ExpandSeeds/ExpandSigningSeeds/SampleC, the
 * gauss_stream orchestration, the per-attempt byte schedule, the
 * OUTPUT-indexed sign stream) is copied VERBATIM from ref/polyvec.c.  When
 * -DUSE_AVX2_SAMPLER is NOT defined the file is bit-for-bit the scalar
 * reference.
 *
 * Read polyvec.h FIRST for the binding NGCC-DRBG no-rate-cursor rule and
 * the 16-stream nonce layout.  The PINNED PRNG byte schedules are
 * documented in ref/polyvec.c and are UNCHANGED here.
 */
#include "polyvec.h"

#include <stdlib.h> /* malloc/free for the N-way batched-fill scratch */
#include <string.h>

#include "approx_exp.h" /* approx_exp_accept_q64_x4, approx_exp_accept_q64 */
#include "ct.h"         /* ct_select_i32 (value-barrier select) */
#include "rcdt_tables.h" /* SHUTTLE_RCDT_Z, SHUTTLE_RCDT_NOISE_* */
#include "test/prof.h" /* PT_G_SHAKE/BASESAMP/APPROXEXP/FINAL -- ((void)0) unless PROF_TIME */
#include "zeroize.h"

#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
#    include <immintrin.h>
#endif

/* ===================================================================== *
 *  N-way batched XOF refill (USE_AVX2_XOF_NWAY)                          *
 * ===================================================================== *
 *
 *  ExpandA / ExpandS / SampleY each partition their work into the fixed
 *  XOF_STREAMS (=16) logical streams.  The scalar reference fills the
 *  16 lanes one at a time with 16 SEQUENTIAL single-stream xof128/256
 *  squeezes -- and profiling shows that squeeze (the SM3/SHAKE XOF) is the
 *  dominant cost of ExpandA (~83% of Verify, ~25% of Sign) and a large
 * part of SampleY.
 *
 *  This fork keeps the *bytes* identical but computes the 16 streams'
 *  initial blocks N-AT-A-TIME with the already-built, lane-equivalent
 * N-way primitives (8-way SM3 under NGCC_MODE, 4-way SHAKE under
 * SHA3_MODE), filling all 16 lane buffers in XOF_STREAMS/XOF_LANES_AVX2
 * batched passes (2 passes of 8-way SM3, or 4 passes of 4-way SHAKE)
 * instead of 16 sequential single-stream squeezes.
 *
 *  WHY THIS IS BYTE-EXACT (lane-equivalence, test-verified):
 *  lane k of an N-way init+squeeze over the per-lane nonce
 *      tag || seed || LE16(stream_idx) || LE16(refill)
 *  produces the IDENTICAL byte stream as the scalar xof128/256 over the
 *  SAME absorbed nonce.  The N-way SM3/SHAKE kernels were proven
 *  byte-for-byte equal to the scalar reference (test_xof_nway, the
 * existing sm3-test sweep).  We do NOT change which bytes a stream gets,
 * only compute them N-at-a-time -- so the sampled coefficients and the KAT
 * are unchanged.  The N-way DRBG has no sub-call rate cursor (each lane
 * draws its WHOLE block in one squeeze), which is exactly the
 * one-squeeze-per- fill / no-rate-cursor discipline the scalar streams
 * already use (see polyvec.h), so the 16-lane split is the natural
 * batching.
 *
 *  Only the INITIAL block (refill==0) of every lane is batched here --
 * that is the block that is ALWAYS drawn (16 of them per Expand/Sample
 * call). The statistically rare continuation refills (rc>=1, almost never
 * hit; see UNIFORM_BLOCK / GAUSS_STREAM_BLOCK sizing) fall back to the
 * scalar per-lane us_fill / gs_fill, byte-identical to ref.  This keeps
 * the refill nonce/rc bookkeeping in exactly one place and matters not at
 * all for throughput.
 */
#if defined(SAMPLE_Y_AVX2_STREAM) && defined(__AVX2__)
#    define SHUTTLE_XOF_DECLARE_AVX2 1
#    include "symmetric.h" /* xof_ctx_avx2, xof128/256_avx2_init/squeeze */
#    if defined(SHA3_MODE)
#        include "fips202.h"
#    endif
#endif

#if defined(USE_AVX2_XOF_NWAY) && defined(__AVX2__)

/* At most XOF_STREAMS/XOF_LANES_AVX2 N-way passes cover the 16 logical
 * streams (2 for 8-way SM3, 4 for 4-way SHAKE).  XOF_STREAMS is a multiple
 * of XOF_LANES_AVX2 for both MODEs (16 % 8 == 0, 16 % 4 == 0), so the
 * passes tile the streams exactly with no partial trailing pass; a caller
 * that needs only nfill streams drives ceil(nfill / lanes) of them. */
_Static_assert(
    (XOF_STREAMS % XOF_LANES_AVX2) == 0,
    "16 logical streams must tile the N-way lane count exactly");

#    if defined(SHA3_MODE) && !defined(EXPAND_A_FIRST_DRAW)
/* Initial ExpandA fill per lane under SHAKE128: 1.1x the expected number
 * of bytes for UNIFORM_LANE_COEFFS accepted candidates, rounded up to
 * whole rate blocks (3 / 4 / 8 blocks for the three sets).  The lane
 * shortfall probability stays below 2^-60 for every set; a short lane
 * continues on the scalar path, which re-derives the SAME SHAKE128 byte
 * stream past the bytes already drawn, so the output never depends on this
 * size.  It only avoids squeezing the margin blocks of UNIFORM_DRAW (9
 * blocks at the 512 set) that are almost never read. */
#        define EXPAND_A_FIRST_DRAW_RAW                \
            ((11u * UNIFORM_LANE_COEFFS * (size_t)BQ * \
                  (size_t)(1u << DQ_BITS) +            \
              10u * (size_t)Q - 1u) /                  \
             (10u * (size_t)Q))
#        define EXPAND_A_FIRST_DRAW_BLK                        \
            (((EXPAND_A_FIRST_DRAW_RAW + SHAKE128_RATE - 1u) / \
              SHAKE128_RATE) *                                 \
             SHAKE128_RATE)
/* Never more than one lane buffer (tests shrink UNIFORM_DRAW). */
#        define EXPAND_A_FIRST_DRAW                         \
            (EXPAND_A_FIRST_DRAW_BLK < (size_t)UNIFORM_DRAW \
                 ? EXPAND_A_FIRST_DRAW_BLK                  \
                 : (size_t)UNIFORM_DRAW)
#    elif !defined(EXPAND_A_FIRST_DRAW)
#        define EXPAND_A_FIRST_DRAW UNIFORM_DRAW
#    endif
_Static_assert(EXPAND_A_FIRST_DRAW <= UNIFORM_DRAW,
               "initial ExpandA fill fits the lane buffer");

/* Batch-fill the refill==0 block of the leading `nfill` lanes (slots
 * 0..nfill-1) with the N-way XOF.  `nonces[t]` is the fully-built absorbed
 * nonce for stream t (tag||seed||LE16(t)||LE16(0)); `nonce_len` is shared
 * (the producer builds them all the same length).  `dst[t]` receives
 * `block_len` bytes for stream t.  `use_xof128` selects the 128 (public,
 * ExpandA) vs 256 family; under NGCC_MODE the two collapse to the same SM3
 * DRBG (the 128/256 XOF collapse).
 *
 * Callers compact their active lanes into the leading `nfill` slots, so we
 * issue only ceil(nfill / lanes) passes: a pass whose lanes are all >=
 * nfill would fill nothing the caller reads.  When the lane width covers
 * all 16 streams in one pass this is always a single pass; the win is in
 * the SHAKE path, where a caller needing <= lanes streams skips the
 * trailing passes entirely.
 *
 * Lane k of pass p serves logical stream (p*XOF_LANES_AVX2 + k), matching
 * shuttle_xof_stream_of() -- so dst[stream_idx] gets lane k's bytes, which
 * the N-way primitive guarantees equals the scalar xof over
 * nonces[stream]. */
static int xof_nway_fill16(uint8_t *const dst[XOF_STREAMS],
                           const uint8_t *const nonces[XOF_STREAMS],
                           size_t nonce_len, size_t block_len,
                           int use_xof128, unsigned nfill)
{
    const unsigned passes =
        (nfill + (unsigned)XOF_LANES_AVX2 - 1) / (unsigned)XOF_LANES_AVX2;
    unsigned pass, k;
#    if defined(SHA3_MODE)
    /* SHAKE128 in whole rate blocks: run the lanes eight at a time on two
     * round-interleaved 4-way states (f1600x4x2), which keeps both
     * dependency chains in flight instead of permuting one 4-way state at
     * a time.  Lane k of each group is stream (8*group + k). */
    if (use_xof128 && (block_len % SHAKE128_RATE) == 0) {
        unsigned g;
        for (g = 0; g < (nfill + 7u) / 8u; g++)
            shake128x8_squeeze_once(dst + 8u * g,
                                    block_len / SHAKE128_RATE,
                                    nonces + 8u * g, nonce_len);
        return 0;
    }
#    endif
    for (pass = 0; pass < passes; pass++) {
        const uint8_t *seedp[XOF_LANES_AVX2];
        uint8_t *outp[XOF_LANES_AVX2];
        xof_ctx_avx2 ctx;
        int rc;
        for (k = 0; k < (unsigned)XOF_LANES_AVX2; k++) {
            unsigned s = pass * (unsigned)XOF_LANES_AVX2 + k;
            seedp[k] = nonces[s];
            outp[k] = dst[s];
        }
        if (use_xof128) {
            xof128_avx2_init(&ctx, seedp, nonce_len);
            rc = xof128_avx2_squeeze(&ctx, outp, block_len);
        } else {
            xof256_avx2_init(&ctx, seedp, nonce_len);
            rc = xof256_avx2_squeeze(&ctx, outp, block_len);
        }
        shuttle_zeroize(&ctx, sizeof(ctx));
        if (rc != 0)
            return -1;
    }
    return 0;
}
#endif /* USE_AVX2_XOF_NWAY && __AVX2__ */

/* ===================================================================== *
 *  Local little-endian byte helpers (data-independent schedule)         *
 * ===================================================================== */
static void put_le16(uint8_t *p, uint16_t x)
{
    p[0] = (uint8_t)(x & 0xFFu);
    p[1] = (uint8_t)((x >> 8) & 0xFFu);
}
static void put_le32(uint8_t *p, uint32_t x)
{
    p[0] = (uint8_t)(x & 0xFFu);
    p[1] = (uint8_t)((x >> 8) & 0xFFu);
    p[2] = (uint8_t)((x >> 16) & 0xFFu);
    p[3] = (uint8_t)((x >> 24) & 0xFFu);
}
static uint32_t get_le_masked(const uint8_t *p, unsigned nbytes,
                              uint32_t mask)
{
    uint32_t x = 0;
    unsigned i;
    for (i = 0; i < nbytes; i++)
        x |= (uint32_t)p[i] << (8 * i);
    return x & mask;
}

/* ===================================================================== *
 *  ExpandSeeds (DS 0x00, xof256, single one-shot)                       *
 * ===================================================================== */
void expand_seeds(uint8_t T[EXPAND_SEEDS_BYTES],
                  const uint8_t xi[SECRETSEEDBYTES], uint32_t kappa)
{
    /* absorb 0x00 || xi || IntToBytes(EM,2) || IntToBytes(kappa,4) */
    uint8_t in[1 + SECRETSEEDBYTES + 2 + 4];
    xof_ctx ctx;
    in[0] = DS_EXPAND_SEEDS;
    memcpy(in + 1, xi, SECRETSEEDBYTES);
    put_le16(in + 1 + SECRETSEEDBYTES, (uint16_t)EM);
    put_le32(in + 1 + SECRETSEEDBYTES + 2, kappa);
    xof256_init(&ctx, in, sizeof(in));
    xof256_squeeze(&ctx, T, EXPAND_SEEDS_BYTES);
    shuttle_zeroize(in, sizeof(in));
    shuttle_zeroize(&ctx, sizeof(ctx));
}

/* ===================================================================== *
 *  ExpandSigningSeeds (DS 0x01, xof256, single one-shot, Sign-only)     *
 * ===================================================================== */
void expand_signing_seeds(uint8_t seedY[SECRETSEEDBYTES],
                          const uint8_t K[CHALLENGESEEDBYTES],
                          const uint8_t rnd[RNDBYTES],
                          const uint8_t mu[CHALLENGESEEDBYTES],
                          uint32_t kappa)
{
    /* absorb 0x01 || K || rnd || mu || IntToBytes(kappa,4) */
    uint8_t in[1 + CHALLENGESEEDBYTES + RNDBYTES + CHALLENGESEEDBYTES + 4];
    size_t off = 0;
    xof_ctx ctx;
    in[off++] = DS_EXPAND_SIGNING;
    memcpy(in + off, K, CHALLENGESEEDBYTES);
    off += CHALLENGESEEDBYTES;
    memcpy(in + off, rnd, RNDBYTES);
    off += RNDBYTES;
    memcpy(in + off, mu, CHALLENGESEEDBYTES);
    off += CHALLENGESEEDBYTES;
    put_le32(in + off, kappa);
    off += 4;
    xof256_init(&ctx, in, off);
    xof256_squeeze(&ctx, seedY, SECRETSEEDBYTES);
    shuttle_zeroize(in, sizeof(in));
    shuttle_zeroize(&ctx, sizeof(ctx));
}

/* ===================================================================== *
 *  16-lane uniform-reject stream (ExpandA)                              *
 *                                                                       *
 *  Each lane opens ONE XOF instance (nonce = tag||seedA||LE16(lane)) and *
 *  is advanced purely by repeated fixed-size UNIFORM_DRAW squeezes off   *
 *  that persisted ctx.  Under NGCC each squeeze is one SM3 DRBG Generate *
 *  (V advances one step); the fixed UNIFORM_DRAW block size is what keeps
 * * ref and this N-way fork byte-exact.  Only the unused tail is never *
 *  squeezed. */

/* UNIFORM_DRAW and SAMPLEC_DRAW are defined in polyvec.h (shared across
 * ref/avx2/avx512 and verified by tools/gen_draw_sizes.py).  Assert that
 * each slice holds at least one whole candidate and is candidate-aligned.
 */
_Static_assert(UNIFORM_DRAW >= (size_t)BQ &&
                   (UNIFORM_DRAW % (size_t)BQ) == 0,
               "UNIFORM_DRAW must be a positive multiple of BQ");
_Static_assert(SAMPLEC_DRAW >= (size_t)BN &&
                   (SAMPLEC_DRAW % (size_t)BN) == 0,
               "SAMPLEC_DRAW must be a positive multiple of BN");

typedef struct {
    uint8_t nonce[1 + SEEDBYTES + 2]; /* tag||seed||LE16(lane) */
    size_t nonce_len;
    uint16_t lane;
    size_t pos, avail; /* cursor / valid bytes within buf            */
    size_t drawn;      /* bytes squeezed from the persisted XOF chain  */
    int ctx_ready;     /* persisted ctx initialised                    */
    xof_ctx ctx;       /* live XOF instance: single init, then squeeze  */
    uint8_t buf[UNIFORM_DRAW];
} uniform_stream;

/* Squeeze the next UNIFORM_DRAW slice off the persisted XOF chain into
 * buf. If the persisted ctx is not yet live (the initial slice was filled
 * by the N-way batched path), init it from the nonce and fast-forward past
 * the `drawn` bytes already produced -- replaying the chain in
 * UNIFORM_DRAW units gives the identical V evolution, so the bytes match
 * either way. */
static void us_draw_slice(uniform_stream *us)
{
    if (!us->ctx_ready) {
        put_le16(us->nonce + 1 + SEEDBYTES, us->lane);
        xof128_init(&us->ctx, us->nonce, us->nonce_len);
        if (us->drawn) {
            uint8_t skip[UNIFORM_DRAW];
            size_t left = us->drawn;
            while (left) {
                size_t s = left < UNIFORM_DRAW ? left : UNIFORM_DRAW;
                xof128_squeeze(&us->ctx, skip, s);
                left -= s;
            }
        }
        us->ctx_ready = 1;
    }
    xof128_squeeze(&us->ctx, us->buf, UNIFORM_DRAW);
    us->pos = 0;
    us->avail = UNIFORM_DRAW;
    us->drawn += UNIFORM_DRAW;
}

static void us_fill(uniform_stream *us)
{
    us->ctx_ready = 0;
    us->drawn = 0;
    us_draw_slice(us);
}

/* us_setup: build the per-lane nonce + state WITHOUT drawing the first
 * slice (so the 16 lanes' initial fills can be batched N-way).  The
 * nonce's LE16(lane) field is written here so the batched N-way fill can
 * absorb us->nonce directly. */
static void us_setup(uniform_stream *us, const uint8_t *seedA,
                     unsigned lane)
{
    us->nonce[0] = DS_EXPAND_A;
    memcpy(us->nonce + 1, seedA, SEEDBYTES);
    us->nonce_len = 1 + SEEDBYTES + 2;
    us->lane = (uint16_t)lane;
    put_le16(us->nonce + 1 + SEEDBYTES, us->lane); /* LE16(lane) */
    us->pos = 0;
    us->avail = 0; /* not yet filled */
    us->drawn = 0;
    us->ctx_ready = 0;
}

static void us_init(uniform_stream *us, const uint8_t *seedA,
                    unsigned lane)
{
    us_setup(us, seedA, lane);
    us_fill(us); /* scalar single-stream fill */
}

/* Pull BQ bytes (a uniform-Z_q candidate).  When the current slice runs
 * out, squeeze the next UNIFORM_DRAW block off the SAME persisted ctx (the
 * V chain just advances one Generate -- no re-init, no refill counter). */
static uint16_t us_next_candidate(uniform_stream *us)
{
    uint32_t mask = (1u << DQ_BITS) - 1u;
    uint16_t a;
    if (us->pos + BQ > us->avail)
        us_draw_slice(us);
    a = (uint16_t)get_le_masked(us->buf + us->pos, BQ, mask);
    us->pos += BQ;
    return a;
}

#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
/* compact8 -- BMI2 pdep/pext compaction of accepted uint16 candidates.
 * `m` is the 8-bit accept mask (bit k = candidate k of this 128-bit half).
 * Compacts the surviving uint16 to the front of `o`, returns popcount(m).
 * Stores a full 8 u16
 * (trailing lanes garbage the caller overwrites -- the bulk loop
 * guarantees
 * >= 8 slots of headroom).  Byte-exact to the scalar accept order: pext
 * preserves ascending lane order. */
static inline int compact8(uint16_t *o, __m128i f, unsigned m)
{
    uint64_t e = _pdep_u64(m, 0x0101010101010101ULL); /* byte k <- bit k */
    e = (e << 8) - e;                                 /* 0x00/0xFF/byte  */
    uint64_t off = _pext_u64(0x0E0C0A0806040200ULL, e); /* accepted offs */
    __m128i lo = _mm_cvtsi64_si128((long long)off);
    __m128i hi = _mm_add_epi8(lo, _mm_set1_epi8(1)); /* high byte of u16 */
    __m128i ctrl = _mm_unpacklo_epi8(lo, hi);        /* off0,off0+1,...  */
    _mm_storeu_si128((__m128i *)o, _mm_shuffle_epi8(f, ctrl));
    return _mm_popcnt_u32(m);
}

/* uniform_reject_block_avx2 -- 16-wide AVX2 rejection over a contiguous
 * run of 2-byte candidates already resident in the stream buffer,
 * byte-identical to a run of scalar us_next_candidate() calls.
 *
 * Consumes whole 16-candidate (32-byte) chunks from `src` while >= 16
 * input candidates and >= 16 output slots remain, masking `& (2^DQ-1)` and
 * accepting iff `< q` via the unsigned-compare identity  (f < Q) ==
 * (min_epu16(f,Q-1)==f). Accepted coeffs are compacted into dst[*cnt..) in
 * ascending input order (pext preserves order).  Returns the number of
 * INPUT candidates consumed (always a multiple of 16); the caller advances
 * the byte cursor by 2x that and finishes the sub-16 remainder / refill on
 * the scalar path so EVERY byte matches the scalar schedule.  `incap` =
 * candidates available, `want` = total output count for the chunk. */
static size_t uniform_reject_block_avx2(uint16_t *dst, size_t *cnt,
                                        size_t want, const uint8_t *src,
                                        size_t incap)
{
    const uint32_t qmask = (1u << DQ_BITS) - 1u;
    const __m256i maskv = _mm256_set1_epi16((short)qmask);
    const __m256i qm1 = _mm256_set1_epi16((short)((uint16_t)Q - 1u));
    size_t in = 0;
    while (in + 16 <= incap && *cnt + 16 <= want) {
        __m256i f = _mm256_and_si256(
            _mm256_loadu_si256((const __m256i *)(src + 2 * in)), maskv);
        /* unsigned (f < Q) == (min_epu16(f, Q-1) == f) */
        __m256i acc = _mm256_cmpeq_epi16(_mm256_min_epu16(f, qm1), f);
        uint32_t good = _pext_u32((uint32_t)_mm256_movemask_epi8(acc),
                                  0x55555555u); /* 1 bit / coeff */
        *cnt += (size_t)compact8(dst + *cnt, _mm256_castsi256_si128(f),
                                 good & 0xFFu);
        *cnt +=
            (size_t)compact8(dst + *cnt, _mm256_extracti128_si256(f, 1),
                             (good >> 8) & 0xFFu);
        in += 16;
    }
    return in;
}

/* Left-pack shuffle table for eight uint16 lanes: entry m is the pshufb
 * control that moves the lanes selected by the 8-bit mask m, in ascending
 * order, to the front and zeroes the rest.  Built by the preprocessor from
 * its definition: byte b of entry m selects byte (b & 1) of lane p, where
 * p is the (b >> 1)-th set bit of m, i.e. the number of prefixes m[0..k]
 * that hold at most b >> 1 set bits; 0x80 (zero) once m has no such bit.
 */
#    define RJ_BIT(m, k) (((m) >> (k)) & 1)
#    define RJ_PC0(m) RJ_BIT(m, 0)
#    define RJ_PC1(m) (RJ_PC0(m) + RJ_BIT(m, 1))
#    define RJ_PC2(m) (RJ_PC1(m) + RJ_BIT(m, 2))
#    define RJ_PC3(m) (RJ_PC2(m) + RJ_BIT(m, 3))
#    define RJ_PC4(m) (RJ_PC3(m) + RJ_BIT(m, 4))
#    define RJ_PC5(m) (RJ_PC4(m) + RJ_BIT(m, 5))
#    define RJ_PC6(m) (RJ_PC5(m) + RJ_BIT(m, 6))
#    define RJ_PC7(m) (RJ_PC6(m) + RJ_BIT(m, 7))
#    define RJ_POS(m, i)                                                \
        ((RJ_PC0(m) <= (i)) + (RJ_PC1(m) <= (i)) + (RJ_PC2(m) <= (i)) + \
         (RJ_PC3(m) <= (i)) + (RJ_PC4(m) <= (i)) + (RJ_PC5(m) <= (i)) + \
         (RJ_PC6(m) <= (i)) + (RJ_PC7(m) <= (i)))
#    define RJ_BYTE(m, b)                                  \
        ((uint8_t)((RJ_PC7(m) > ((b) >> 1))                \
                       ? 2 * RJ_POS(m, (b) >> 1) + ((b)&1) \
                       : 0x80))
#    define RJ_ENTRY(m)                                                 \
        {                                                               \
            RJ_BYTE(m, 0), RJ_BYTE(m, 1), RJ_BYTE(m, 2), RJ_BYTE(m, 3), \
                RJ_BYTE(m, 4), RJ_BYTE(m, 5), RJ_BYTE(m, 6),            \
                RJ_BYTE(m, 7), RJ_BYTE(m, 8), RJ_BYTE(m, 9),            \
                RJ_BYTE(m, 10), RJ_BYTE(m, 11), RJ_BYTE(m, 12),         \
                RJ_BYTE(m, 13), RJ_BYTE(m, 14), RJ_BYTE(m, 15)          \
        }
#    define RJ_ENTRY4(m)                                   \
        RJ_ENTRY(m), RJ_ENTRY((m) + 1), RJ_ENTRY((m) + 2), \
            RJ_ENTRY((m) + 3)
#    define RJ_ENTRY16(m)                                     \
        RJ_ENTRY4(m), RJ_ENTRY4((m) + 4), RJ_ENTRY4((m) + 8), \
            RJ_ENTRY4((m) + 12)
#    define RJ_ENTRY64(m)                                          \
        RJ_ENTRY16(m), RJ_ENTRY16((m) + 16), RJ_ENTRY16((m) + 32), \
            RJ_ENTRY16((m) + 48)
static const uint8_t rej_pack_u16[256][16] __attribute__((aligned(16))) = {
    RJ_ENTRY64(0), RJ_ENTRY64(64), RJ_ENTRY64(128), RJ_ENTRY64(192)};

/* uniform_reject_lane_avx2 -- accept the first `want` uniform coeffs of
 * one ExpandA lane from its resident first slice `src` (`incap` whole
 * candidates), 16 candidates per step, into dst[0..).
 *
 * A lane's outputs are its a_gen chunk followed by its A-hat chunk, so the
 * lane is one run of `want` accepted candidates.  Only that prefix of the
 * accepted stream is used: a step that overshoots `want` writes at most 15
 * extra coeffs into the caller's slack (dst holds want + 16) and the
 * stream is not read again.  The scan stops at the first step that
 * reaches `want` or when fewer than 16 candidates remain; in the latter
 * case every accepted coeff so far is part of the prefix and *consumed
 * (a multiple of 16) is the exact cursor for the scalar continuation.
 * Returns the number of coeffs written (>= want unless the slice ran
 * short).  ExpandA output is public, so the accept masks may steer the
 * store offsets. */
static size_t uniform_reject_lane_avx2(uint16_t *dst, size_t want,
                                       const uint8_t *src, size_t incap,
                                       size_t *consumed)
{
    const uint32_t qmask = (1u << DQ_BITS) - 1u;
    const __m256i maskv = _mm256_set1_epi16((short)qmask);
    const __m256i qm1 = _mm256_set1_epi16((short)((uint16_t)Q - 1u));
    size_t in = 0, cnt = 0;
    while (cnt < want && in + 16 <= incap) {
        __m256i f = _mm256_and_si256(
            _mm256_loadu_si256((const __m256i *)(src + 2 * in)), maskv);
        __m256i acc = _mm256_cmpeq_epi16(_mm256_min_epu16(f, qm1), f);
        /* one accept bit per candidate: pack the 16-bit masks to bytes */
        uint32_t good = (uint32_t)_mm_movemask_epi8(
            _mm_packs_epi16(_mm256_castsi256_si128(acc),
                            _mm256_extracti128_si256(acc, 1)));
        uint32_t m0 = good & 0xFFu, m1 = good >> 8;
        _mm_storeu_si128(
            (__m128i *)(dst + cnt),
            _mm_shuffle_epi8(
                _mm256_castsi256_si128(f),
                _mm_load_si128((const __m128i *)rej_pack_u16[m0])));
        cnt += (size_t)_mm_popcnt_u32(m0);
        _mm_storeu_si128(
            (__m128i *)(dst + cnt),
            _mm_shuffle_epi8(
                _mm256_extracti128_si256(f, 1),
                _mm_load_si128((const __m128i *)rej_pack_u16[m1])));
        cnt += (size_t)_mm_popcnt_u32(m1);
        in += 16;
    }
    *consumed = in;
    return cnt;
}
#endif /* USE_AVX2_SAMPLER && __AVX2__ */

/* Sample `count` uniform coeffs in [0,q) (ascending index) into `dst`.
 *
 * Byte-exact to the scalar reference (a run of `count` accepted
 * us_next_candidate() draws).  Under AVX2 the bulk of the in-buffer
 * candidates is processed 16-at-a-time (uniform_reject_block_avx2); the
 * sub-16 remainder inside the current buffer and any refill boundary fall
 * back to the scalar us_next_candidate path -- so the consumed bytes, the
 * candidate order, the mask and the unsigned-q test are identical, and the
 * accepted stream matches the scalar oracle exactly (constant-time). */
static void uniform_reject_chunk(uniform_stream *us, uint16_t *dst,
                                 size_t count)
{
    size_t cnt = 0;
#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
    while (cnt < count) {
        /* whole candidates currently resident in the buffer */
        size_t incap = (us->avail - us->pos) / (size_t)BQ;
        if (incap >= 16 && cnt + 16 <= count) {
            /* SIMD bulk: consume whole 16-candidate chunks (>=16 in, >=16
             * out slots).  Returns 0 only when no full chunk fit, in which
             * case the scalar step below makes progress. */
            size_t consumed = uniform_reject_block_avx2(
                dst, &cnt, count, us->buf + us->pos, incap);
            us->pos += consumed * (size_t)BQ;
            if (consumed != 0)
                continue; /* re-evaluate buffer/output capacity */
        }
        /* scalar step: handles the sub-16 input remainder, the sub-16
         * output remainder, and the refill boundary -- all byte-identical
         * to ref. */
        {
            uint16_t a;
            do {
                a = us_next_candidate(us);
            } while (a >= (uint16_t)Q);
            dst[cnt++] = a;
        }
    }
#else
    size_t k;
    for (k = 0; k < count; k++) {
        uint16_t a;
        do {
            a = us_next_candidate(us); /* REPEAT { 2B; mask } UNTIL a<q */
        } while (a >= (uint16_t)Q);
        dst[k] = a;
    }
    cnt = count;
#endif
    (void)cnt;
}

/* ===================================================================== *
 *  ExpandA (DS 0x02, xof128, 16 lanes; A_gen direct in NTT domain)     *
 * ===================================================================== */
int expand_a(poly16 agen[EM], poly16 hAgen[EM * ELL],
             const uint8_t seedA[SEEDBYTES])
{
    /* Flat views over the two output arrays. */
    uint16_t *abar = (uint16_t *)agen;  /* EM*n coeffs   */
    uint16_t *hbar = (uint16_t *)hAgen; /* EM*ELL*n coeffs */
    const size_t na = (size_t)EM * N;
    const size_t nh = (size_t)EM * ELL * N;
    const size_t wa = na / XOF_STREAMS; /* agen chunk width  */
    const size_t wh = nh / XOF_STREAMS; /* hAgen chunk width */
    unsigned t;

    _Static_assert(((EM * N) % XOF_STREAMS) == 0,
                   "EM*n must split into 16 lanes");
    _Static_assert(((EM * ELL * N) % XOF_STREAMS) == 0,
                   "EM*ELL*n must split into 16 lanes");
    _Static_assert(sizeof(poly16) == 2 * N, "poly16 flat layout");

#if defined(USE_AVX2_XOF_NWAY) && defined(__AVX2__)
    /* N-WAY BATCHED INITIAL FILL: draw the refill==0 FIRST SLICE
     * (UNIFORM_DRAW bytes) of all XOF_STREAMS lanes N-at-a-time (8-way SM3
     * / 4-way SHAKE), byte-exact to 16 sequential scalar us_fill() slices
     * (lane-equivalence).  ExpandA is the headline lever: this replaces 16
     * sequential xof128 squeezes -- the dominant cost of Verify (~83%) and
     * a big chunk of Sign -- with XOF_STREAMS/XOF_LANES_AVX2 batched
     * squeezes, now right-sized so the wasted tail is never squeezed. Then
     * the (already vectorized) per-lane uniform_reject_chunk runs on each
     * pre-filled buffer, drawing any further slice on the scalar path.
     * UNIFORM_DRAW is a whole multiple of the per-MODE squeeze
     * granularity, so the N-way squeeze is rate-aligned and byte-exact. */
    {
        uniform_stream *us = (uniform_stream *)malloc(
            (size_t)XOF_STREAMS * sizeof(uniform_stream));
        const uint8_t *nonces[XOF_STREAMS];
        uint8_t *dst[XOF_STREAMS];
        if (us) {
            for (t = 0; t < XOF_STREAMS; t++) {
                us_setup(&us[t], seedA, t);
                nonces[t] = us[t].nonce;
                dst[t] = us[t].buf;
            }
            /* ExpandA uses xof128 (public material, tag 0x02). */
            if (xof_nway_fill16(dst, nonces, us[0].nonce_len,
                                EXPAND_A_FIRST_DRAW, /*use_xof128=*/1,
                                /*nfill=*/XOF_STREAMS) != 0) {
                shuttle_zeroize(
                    us, (size_t)XOF_STREAMS * sizeof(uniform_stream));
                free(us);
                shuttle_zeroize(agen, (size_t)EM * sizeof(poly16));
                shuttle_zeroize(hAgen, (size_t)EM * ELL * sizeof(poly16));
                return -1;
            }
            for (t = 0; t < XOF_STREAMS; t++) {
                /* First slice resident; ctx not yet live -- a continuation
                 * slice (rare) lazily inits the scalar ctx and skips
                 * drawn. */
                us[t].pos = 0;
                us[t].avail = EXPAND_A_FIRST_DRAW;
                us[t].drawn = EXPAND_A_FIRST_DRAW;
                us[t].ctx_ready = 0;
#    if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
                {
                    /* One accepted run per lane (a_gen chunk, then A-hat
                     * chunk), 16 slack slots for the last step. */
                    uint16_t lane[UNIFORM_LANE_COEFFS + 16];
                    size_t used, got;
                    _Static_assert(
                        (size_t)EM * N / XOF_STREAMS +
                                (size_t)EM * ELL * N / XOF_STREAMS ==
                            UNIFORM_LANE_COEFFS,
                        "lane run = a_gen chunk + A-hat chunk");
                    got = uniform_reject_lane_avx2(
                        lane, UNIFORM_LANE_COEFFS, us[t].buf,
                        EXPAND_A_FIRST_DRAW / (size_t)BQ, &used);
                    if (got < UNIFORM_LANE_COEFFS) {
                        us[t].pos = used * (size_t)BQ;
                        uniform_reject_chunk(&us[t], lane + got,
                                             UNIFORM_LANE_COEFFS - got);
                    }
                    memcpy(abar + (size_t)t * wa, lane,
                           wa * sizeof(uint16_t));
                    memcpy(hbar + (size_t)t * wh, lane + wa,
                           wh * sizeof(uint16_t));
                }
#    else
                uniform_reject_chunk(&us[t], abar + (size_t)t * wa, wa);
                uniform_reject_chunk(&us[t], hbar + (size_t)t * wh, wh);
#    endif
            }
            free(us);
            return 0;
        }
        /* malloc failure: fall through to the scalar per-lane path below.
         */
    }
#endif

    for (t = 0; t < XOF_STREAMS; t++) {
        uniform_stream us;
        us_init(&us, seedA, t);
        uniform_reject_chunk(&us, abar + (size_t)t * wa, wa);
        uniform_reject_chunk(&us, hbar + (size_t)t * wh, wh);
    }
    return 0;
}

/* ===================================================================== *
 *  16-lane noise/gauss stream (ExpandS, SampleY) -- one-squeeze-per-fill *
 * ===================================================================== */
/* Build the absorbed nonce (tag || seed || LE16(lane), no refill) into
 * `nonce`; returns the nonce length.  Shared by gauss_stream_init and the
 * gs_fill SHA3 fallback so the byte layout is defined in one place. */
static size_t gs_build_nonce(const gauss_stream *gs, uint8_t *nonce)
{
    size_t seedlen =
        (gs->tag == DS_SAMPLE_Y) ? SECRETSEEDBYTES : CHALLENGESEEDBYTES;
    nonce[0] = gs->tag;
    memcpy(nonce + 1, gs->seed, seedlen);
    put_le16(nonce + 1 + seedlen, gs->lane);
    return 1 + seedlen + 2;
}

void gauss_stream_init(gauss_stream *gs, uint8_t tag, const uint8_t *seed,
                       unsigned lane)
{
    uint8_t nonce[1 + CHALLENGESEEDBYTES + 2];
    size_t nlen;
    gs->tag = tag;
    gs->seed = seed;
    gs->lane = (uint16_t)lane;
    gs->pos = 0;
    gs->avail = 0;
    gs->bulk_ptr = NULL; /* scalar path: always XOF off gs->ctx */
    gs->bulk_left = 0;
    gs->ff_blocks = 0;
    gs->fill_count = 0;
    nlen = gs_build_nonce(gs, nonce);
    xof256_init(&gs->ctx, nonce, nlen);
    shuttle_zeroize(nonce, sizeof(nonce));
}

/* Draw one gauss_block_bytes block into gs->buf+gs->avail.  Source order:
 *  (1) if N-way pre-filled blocks remain, memcpy the next one (the AVX
 * bulk path);  (2) else squeeze off the persisted per-lane ctx -- which is
 *      already at V_K (the post-bulk state, copied out of the N-way ctx
 *      under NGCC) or, under SHA3, lazily re-derived by fast-forwarding
 *      ff_blocks blocks on the first fallback. */
static void gs_fill(gauss_stream *gs)
{
    size_t blk = gauss_block_bytes(gs->tag, gs->fill_count);
    if (gs->bulk_left) {
        memcpy(gs->buf + gs->avail, gs->bulk_ptr, blk);
        gs->bulk_ptr += blk;
        gs->bulk_left--;
        gs->avail += blk;
        gs->fill_count++;
        return;
    }
    if (gs->ff_blocks) {
        uint8_t nonce[1 + CHALLENGESEEDBYTES + 2];
        uint8_t skip[GAUSS_STREAM_BLOCK];
        size_t nlen = gs_build_nonce(gs, nonce);
        size_t f;
        xof256_init(&gs->ctx, nonce, nlen);
        shuttle_zeroize(nonce, sizeof(nonce));
        for (f = 0; f < gs->ff_blocks; f++) {
            size_t skip_len = gauss_block_bytes(gs->tag, f);
            xof256_squeeze(&gs->ctx, skip, skip_len);
        }
        shuttle_zeroize(skip, sizeof(skip));
        gs->ff_blocks = 0;
    }
    xof256_squeeze(&gs->ctx, gs->buf + gs->avail, blk);
    gs->avail += blk;
    gs->fill_count++;
}

void gs_ensure(gauss_stream *gs, size_t need)
{
    if (gs->avail - gs->pos >= need)
        return;
    {
        size_t left = gs->avail - gs->pos;
        if (left)
            memmove(gs->buf, gs->buf + gs->pos, left);
        gs->pos = 0;
        gs->avail = left;
        gs_fill(gs);
    }
}

#if defined(USE_AVX2_XOF_NWAY) && defined(__AVX2__)
/* gauss_bulk_setup: N-way pre-fill of the gauss lane buffers (xof256:
 * 8-way SM3 = 2 passes / 4-way SHAKE = 4 passes), preserving each lane's
 * single-init model.
 *
 * Kyber gen_matrix-style **bulk-preset K + scalar fallback**: one
 * persisted N-way XOF ctx per pass squeezes K fixed-size blocks for all
 * XOF_STREAMS lanes in lockstep (uniform, no skip problem since every lane
 * draws exactly K blocks), then each lane consumes scalar from its K*blk
 * private region. A lane that needs a (K+1)-th block hits gs_fill's
 * fallback: under NGCC the lane's evolved SM3-XOF state V_K is copied
 * straight out of the post-bulk N-way ctx (sm3xof_copy_lane, one SoA
 * memcpy), so the lane's gs->ctx is already at V_K and continuation
 * squeezes are byte-identical to ref; under SHA3 the lane re-inits and
 * fast-forwards K blocks (ff_blocks) on its first fallback.  K is tuned
 * (BULK_K_* in polyvec.h) so P(lane exceeds K) <= 1/16
 * -- the marginal N-way block pays for itself exactly when >=1/16 of the
 * 16 lanes still need it -- so almost every lane finishes inside the bulk
 * and the fallback waste is negligible (see the polyvec.h cost-model
 * comment). */

#    ifndef SHA3_MODE
/* Copy lane `lane`'s evolved SM3-XOF state out of a (post-bulk) N-way ctx
 * into a scalar ctx, so scalar squeezes continue the exact same V-chain.
 */
static void sm3xof_copy_lane(xof_ctx *dst, const xof_ctx_avx2 *src,
                             unsigned lane)
{
    memcpy(dst->V, src->V[lane], SM3XOF_SEEDLEN);
    memcpy(dst->C, src->C[lane], SM3XOF_SEEDLEN);
    memcpy(dst->ctr, src->ctr[lane], SM3XOF_SEEDLEN);
    dst->state = src->state;
}
#    endif

/* Bulk-preset K blocks for all XOF_STREAMS gauss lanes and arm each gss[t]
 * to consume from its private region (with the V_K fallback ctx prepared).
 * Returns the malloc'd bulk buffer (caller frees) or NULL on OOM. */
static uint8_t *gauss_bulk_setup(gauss_stream gss[XOF_STREAMS],
                                 uint8_t tag, const uint8_t *seed,
                                 size_t K, size_t *bulk_bytes_out,
                                 int *xof_err)
{
    const size_t lanes = (size_t)XOF_LANES_AVX2;
    const size_t passes = (size_t)XOF_STREAMS / lanes;
    const size_t first = gauss_block_bytes(tag, 0);
    const size_t refill = gauss_block_bytes(tag, 1);
    const size_t lane_bytes = first + (K > 1 ? (K - 1) * refill : 0);
    const size_t bulk_bytes = (size_t)XOF_STREAMS * lane_bytes;
    size_t seedlen =
        (tag == DS_SAMPLE_Y) ? SECRETSEEDBYTES : CHALLENGESEEDBYTES;
    size_t nlen = 1 + seedlen + 2;
    uint8_t nonces[XOF_STREAMS][1 + CHALLENGESEEDBYTES + 2];
    xof_ctx_avx2 nctx[XOF_STREAMS / XOF_LANES_AVX2];
    uint8_t *bulk;
    size_t i, p, k, t;

    *xof_err = 0;
    *bulk_bytes_out = bulk_bytes;
    bulk = (uint8_t *)malloc(bulk_bytes);
    if (!bulk)
        return NULL;

    for (t = 0; t < XOF_STREAMS; t++) {
        nonces[t][0] = tag;
        memcpy(nonces[t] + 1, seed, seedlen);
        put_le16(nonces[t] + 1 + seedlen, (uint16_t)t);
    }
    for (p = 0; p < passes; p++) {
        const uint8_t *seedp[XOF_LANES_AVX2];
        for (k = 0; k < lanes; k++)
            seedp[k] = nonces[p * lanes + k];
        xof256_avx2_init(&nctx[p], seedp, nlen);
    }
#    ifdef SHA3_MODE
    /* SHAKE is continuous across scalar squeezes; one lane-wide squeeze of
     * the concatenated initial and refill blocks preserves that stream. */
    for (p = 0; p < passes; p++) {
        uint8_t *outp[XOF_LANES_AVX2];
        for (k = 0; k < lanes; k++)
            outp[k] = bulk + (p * lanes + k) * lane_bytes;
        if (xof256_avx2_squeeze(&nctx[p], outp, lane_bytes) != 0) {
            shuttle_zeroize(bulk, bulk_bytes);
            free(bulk);
            shuttle_zeroize(nonces, sizeof(nonces));
            shuttle_zeroize(nctx, sizeof(nctx));
            *xof_err = -1;
            return NULL;
        }
    }
    (void)i;
#    else
    /* SM3 Hash-DRBG advances once per squeeze, so preserve the exact
     * initial-then-refill call boundaries lane by lane. */
    for (i = 0; i < K; i++) {
        size_t blk = gauss_block_bytes(tag, i);
        size_t off = (i == 0) ? 0 : first + (i - 1) * refill;
        for (p = 0; p < passes; p++) {
            uint8_t *outp[XOF_LANES_AVX2];
            for (k = 0; k < lanes; k++) {
                t = p * lanes + k;
                outp[k] = bulk + t * lane_bytes + off;
            }
            if (xof256_avx2_squeeze(&nctx[p], outp, blk) != 0) {
                shuttle_zeroize(bulk, bulk_bytes);
                free(bulk);
                shuttle_zeroize(nonces, sizeof(nonces));
                shuttle_zeroize(nctx, sizeof(nctx));
                *xof_err = -1;
                return NULL;
            }
        }
    }
#    endif
    for (t = 0; t < XOF_STREAMS; t++) {
        gss[t].tag = tag;
        gss[t].seed = seed;
        gss[t].lane = (uint16_t)t;
        gss[t].pos = 0;
        gss[t].avail = 0;
        gss[t].fill_count = 0;
        gss[t].bulk_ptr = bulk + t * lane_bytes;
        gss[t].bulk_left = K;
#    ifdef SHA3_MODE
        gss[t].ff_blocks = K;
#    else
        sm3xof_copy_lane(&gss[t].ctx, &nctx[t / lanes],
                         (unsigned)(t % lanes));
        gss[t].ff_blocks = 0;
#    endif
    }
    shuttle_zeroize(nonces, sizeof(nonces));
    shuttle_zeroize(nctx, sizeof(nctx));
    return bulk;
}
#endif /* USE_AVX2_XOF_NWAY && __AVX2__ */

/* ===================================================================== *
 *  ExpandS (DS 0x03, xof256, 16 lanes; BaseSampler + zero-fold + sign)  *
 * ===================================================================== */
/* One noise mini-batch: cdt_scan96 over `Z`/`entries` (NOISE_BATCH=32; the
 * AVX2 cdt_scan96 from the sampler.c fork, bit-identical to scalar), then
 * a 2-bit-per-candidate tail (bit0 sign, bit1 zero-fold), 4 cand/byte; the
 * WHOLE NOISE_MINIBATCH_RAND_BYTES (392) is consumed up front so the
 * cursor advances independently of the cnt==want early break.
 * Identical to ref. */
/* noise_consume_minibatch: process ONE NOISE_BATCH mini-batch from the
 * lane buffer, appending accepted coeffs to dst[*cnt..want).  PURE buffer
 * operation -- the caller MUST have ensured >= NOISE_MINIBATCH_RAND_BYTES
 * are resident at gs->buf+gs->pos.  The WHOLE NOISE_MINIBATCH_RAND_BYTES
 * is consumed up front (cursor advances independent of the *cnt==want
 * early break).  This is the EXACT scalar body shared by the scalar (A)
 * and N-way round-robin (B) ExpandS paths so they cannot drift. */
static void noise_consume_minibatch(gauss_stream *gs, int32_t *dst,
                                    size_t *cnt, size_t want,
                                    const uint32_t Z[][3], int entries)
{
    int32_t mag[NOISE_BATCH];
    const uint8_t *tailp;
    int j;
    noise_magnitude_batch(mag, gs->buf + gs->pos, Z, entries);
    tailp = gs->buf + gs->pos + NOISE_CDT_BYTES; /* 2-bit fields */
    for (j = 0; j < NOISE_BATCH; j++) {
        uint32_t f = (uint32_t)(tailp[j >> 2] >> (2 * (j & 3))) & 3u;
        uint32_t reject = ct_is_zero_u32((uint32_t)mag[j]) & (f >> 1);
        int32_t r = ct_sel_i32(f & 1u, -mag[j], mag[j]);
        if (*cnt < want &&
            !reject) /* placement only; cursor already advanced */
            dst[(*cnt)++] = r;
    }
    gs->pos += NOISE_MINIBATCH_RAND_BYTES; /* WHOLE tail consumed */
    shuttle_zeroize(mag, sizeof(mag));
}

/* noise_minibatch: scalar single-lane mini-batch (A) -- ensure one
 * mini-batch is resident (one scalar xof256 squeeze on refill) then
 * consume it.  Byte-identical to the shared pure-buffer body above; kept
 * for the non-USE_AVX2_XOF_NWAY build and the malloc-failure fallback. */
static void noise_minibatch(gauss_stream *gs, int32_t *dst, size_t *cnt,
                            size_t want, const uint32_t Z[][3],
                            int entries)
{
    gs_ensure(gs, NOISE_MINIBATCH_RAND_BYTES);
    noise_consume_minibatch(gs, dst, cnt, want, Z, entries);
}

int expand_s(poly s1s2[ELL + EM], const uint8_t seedsk[CHALLENGESEEDBYTES])
{
    int32_t *sbar = s1s2[0].coeffs;   /* ELL*n contiguous */
    int32_t *ebar = s1s2[ELL].coeffs; /* EM*n contiguous  */
    const size_t ns = (size_t)ELL * N;
    const size_t ne = (size_t)EM * N;
    const size_t ws = ns / XOF_STREAMS; /* s chunk width  */
    const size_t we = ne / XOF_STREAMS; /* e chunk width  */
    unsigned t;

    _Static_assert(((ELL * N) % XOF_STREAMS) == 0,
                   "ELL*n must split into 16 lanes");
    _Static_assert(((EM * N) % XOF_STREAMS) == 0,
                   "EM*n must split into 16 lanes");
    _Static_assert(sizeof(poly) == 4 * N, "poly flat layout");
    _Static_assert(ELL + EM >= 2,
                   "s1s2 holds ELL s-polys then EM e-polys");

#if defined(USE_AVX2_XOF_NWAY) && defined(__AVX2__)
    /* N-WAY BULK PRESET: keep ALL of ExpandS's gauss XOF on the N-way path
     * via gauss_bulk_setup -- pre-fill BULK_K_EXPAND_S blocks for all 16
     * lanes N-at-a-time, then consume each lane scalar from its private
     * region (the rare (K+1)-th block falls back to a scalar squeeze off
     * the lane's V_K ctx).  Byte-exact to ref. */
    {
        gauss_stream *gss = (gauss_stream *)malloc((size_t)XOF_STREAMS *
                                                   sizeof(gauss_stream));
        if (gss) {
            size_t bulk_bytes = 0;
            int xof_err = 0;
            uint8_t *bulk =
                gauss_bulk_setup(gss, DS_EXPAND_S, seedsk, BULK_K_EXPAND_S,
                                 &bulk_bytes, &xof_err);
            if (bulk) {
                for (t = 0; t < XOF_STREAMS; t++) {
                    size_t cnt = 0;
                    while (cnt < ws)
                        noise_minibatch(&gss[t], sbar + (size_t)t * ws,
                                        &cnt, ws, RCDT_NOISE_S,
                                        RCDT_NOISE_S_ENTRIES);
                    cnt = 0;
                    while (cnt < we)
                        noise_minibatch(&gss[t], ebar + (size_t)t * we,
                                        &cnt, we, RCDT_NOISE_E,
                                        RCDT_NOISE_E_ENTRIES);
                }
                shuttle_zeroize(bulk, bulk_bytes);
                free(bulk);
                shuttle_zeroize(
                    gss, (size_t)XOF_STREAMS * sizeof(gauss_stream));
                free(gss);
                return 0;
            }
            shuttle_zeroize(gss,
                            (size_t)XOF_STREAMS * sizeof(gauss_stream));
            free(gss);
            if (xof_err != 0) {
                shuttle_zeroize(s1s2, (size_t)(ELL + EM) * sizeof(poly));
                return -1;
            }
        }
        /* malloc failure: fall through to the scalar per-lane path. */
    }
#endif

    for (t = 0; t < XOF_STREAMS; t++) {
        gauss_stream gs;
        size_t cnt;
        gauss_stream_init(&gs, DS_EXPAND_S, seedsk, t);
        cnt = 0;
        while (cnt < ws)
            noise_minibatch(&gs, sbar + (size_t)t * ws, &cnt, ws,
                            RCDT_NOISE_S, RCDT_NOISE_S_ENTRIES);
        cnt = 0;
        while (cnt < we)
            noise_minibatch(&gs, ebar + (size_t)t * we, &cnt, we,
                            RCDT_NOISE_E, RCDT_NOISE_E_ENTRIES);
        shuttle_zeroize(&gs, sizeof(gs));
    }
    return 0;
}

/* ===================================================================== *
 *  SampleC (DS 0x07, xof256, single ctx; partial Fisher-Yates)          *
 * ===================================================================== */
void sample_c(poly *c, const uint8_t seedC[CHALLENGESEEDBYTES])
{
    /* Single-stream rejection sampler over the public seedC.  ONE XOF.Init
     * (tag||seedC||LE16(0)), then the stream is advanced purely by
     * repeated fixed-size SAMPLEC_DRAW squeezes off the SAME persisted ctx
     * (under NGCC each squeeze is one SM3 Generate advancing V one step;
     * the fixed block size is what keeps ref and this fork byte-exact).
     * Variable-time loop is fine here (seedC is public). */
    uint8_t nonce[1 + CHALLENGESEEDBYTES + 2];
    uint8_t block[SAMPLEC_DRAW];
    /* cursor / valid bytes within block */
    size_t pos = 0, avail = 0;
    uint32_t mask = (1u << DN_BITS) - 1u;
    int i;
    xof_ctx ctx;

    nonce[0] = DS_SAMPLE_C;
    memcpy(nonce + 1, seedC, CHALLENGESEEDBYTES);
    put_le16(nonce + 1 + CHALLENGESEEDBYTES, 0u); /* single stream idx 0 */
    xof256_init(&ctx, nonce, sizeof(nonce));      /* single init */

    for (i = 0; i < N; i++)
        c->coeffs[i] = 0;

    for (i = N - TAU; i < N; i++) {
        uint32_t j;
        do {
            if (pos + BN > avail) {
                xof256_squeeze(&ctx, block, SAMPLEC_DRAW); /* next block */
                pos = 0;
                avail = SAMPLEC_DRAW;
            }
            j = get_le_masked(block + pos, BN, mask);
            pos += BN;
        } while (j > (uint32_t)i);
        c->coeffs[i] = c->coeffs[j];
        c->coeffs[j] = 1;
    }
    shuttle_zeroize(nonce, sizeof(nonce));
    shuttle_zeroize(block, sizeof(block));
    shuttle_zeroize(&ctx, sizeof(ctx));
}

/* ===================================================================== *
 *  SampleY (DS 0x08, single combined lane-major stream)                 *
 * ===================================================================== *
 * Under SAMPLE_Y_AVX2_STREAM, the SAMPLE_Y_LANES sub-streams are split
 * across two N-way AVX2 contexts (in SHA3_MODE: 2 x 4-way SHAKE128 at
 * mode 128, 2 x 4-way SHAKE256 at modes 256/512; in NGCC default mode:
 * 2 x 8-way SM3 XOF).  In SHA3_MODE both 4-lane states are permuted
 * together via round-interleaved f1600x4x2 into whole SAMPLE_Y_UNIT_BYTES
 * units (8 x 168 = 1344 B at mode 128, 8 x 136 = 1088 B at modes 256/512);
 * in NGCC mode they are squeezed in alternating 8 x 128 = 1024 B
 * half-units, producing the identical lane-major byte sequence. */
#if defined(SAMPLE_Y_AVX2_STREAM) && defined(__AVX2__)
#    define SAMPLE_Y_HALF_LANES (SAMPLE_Y_LANES / 2)
#    define SAMPLE_Y_HALF_UNIT_BYTES \
        (SAMPLE_Y_HALF_LANES * SAMPLE_Y_LANE_UNIT_BYTES)
_Static_assert(SAMPLE_Y_HALF_LANES == XOF_LANES_AVX2,
               "SampleY half-unit lane count matches XOF_LANES_AVX2");
#    if defined(SHA3_MODE)
_Static_assert(
    2 * sizeof(keccakx4_state) <=
        sizeof(((sample_y_stream *)0)->nway_opaque),
    "sample_y_stream nway_opaque fits two keccakx4_state states");
#    else
_Static_assert(2 * sizeof(xof_ctx_avx2) <=
                   sizeof(((sample_y_stream *)0)->nway_opaque),
               "sample_y_stream nway_opaque fits two xof_ctx_avx2 states");
#    endif

#    if defined(SHA3_MODE)
static inline void shakex4_extract_sample_y_rate(uint8_t *dst,
                                                 const keccakx4_state *st)
{
    const int nwords = SAMPLE_Y_SHAKE_RATE / 8;
    int i;

    _Static_assert(SAMPLE_Y_LANE_UNIT_BYTES == SAMPLE_Y_SHAKE_RATE,
                   "SHA3 SampleY lane unit matches SAMPLE_Y_SHAKE_RATE");
    _Static_assert((SAMPLE_Y_SHAKE_RATE % 32) == 8,
                   "SHAKE128/256 rate is 32*k + 8 bytes");
    for (i = 0; i + 4 <= nwords; i += 4) {
        __m256i t0 = _mm256_unpacklo_epi64(st->s[i + 0], st->s[i + 1]);
        __m256i t1 = _mm256_unpackhi_epi64(st->s[i + 0], st->s[i + 1]);
        __m256i t2 = _mm256_unpacklo_epi64(st->s[i + 2], st->s[i + 3]);
        __m256i t3 = _mm256_unpackhi_epi64(st->s[i + 2], st->s[i + 3]);
        _mm256_storeu_si256(
            (__m256i *)(dst + 0 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * i),
            _mm256_permute2x128_si256(t0, t2, 0x20));
        _mm256_storeu_si256(
            (__m256i *)(dst + 1 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * i),
            _mm256_permute2x128_si256(t1, t3, 0x20));
        _mm256_storeu_si256(
            (__m256i *)(dst + 2 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * i),
            _mm256_permute2x128_si256(t0, t2, 0x31));
        _mm256_storeu_si256(
            (__m256i *)(dst + 3 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * i),
            _mm256_permute2x128_si256(t1, t3, 0x31));
    }
    {
        __m128i lo = _mm256_castsi256_si128(st->s[nwords - 1]);
        __m128i hi = _mm256_extracti128_si256(st->s[nwords - 1], 1);
        _mm_storeu_si64(
            dst + 0 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * (nwords - 1), lo);
        _mm_storeu_si64(
            dst + 1 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * (nwords - 1),
            _mm_unpackhi_epi64(lo, lo));
        _mm_storeu_si64(
            dst + 2 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * (nwords - 1), hi);
        _mm_storeu_si64(
            dst + 3 * SAMPLE_Y_LANE_UNIT_BYTES + 8 * (nwords - 1),
            _mm_unpackhi_epi64(hi, hi));
    }
}

/* Permute both 4-lane states together with round-interleaved f1600x4x2 and
 * write one full SAMPLE_Y_UNIT_BYTES (8 x SAMPLE_Y_LANE_UNIT_BYTES)
 * lane-major SampleY unit to `dst`. */
static inline void shakex4x2_squeeze_sample_y_unit(uint8_t *dst,
                                                   keccakx4_state st[2])
{
    f1600x4x2(st[0].s, st[1].s, KeccakF_RoundConstants);
    shakex4_extract_sample_y_rate(dst, &st[0]);
    shakex4_extract_sample_y_rate(dst + SAMPLE_Y_HALF_UNIT_BYTES, &st[1]);
}
#    endif
#endif

void sample_y_stream_init(sample_y_stream *ys,
                          const uint8_t seedY[SECRETSEEDBYTES])
{
#if defined(SAMPLE_Y_AVX2_STREAM) && defined(__AVX2__)
#    if defined(SHA3_MODE)
    /* Gather-free broadcast absorb of 0x08 || seedY || LE8(j) into two
     * 4-way Keccak states (st[0] for j = 0..3, st[1] for j = 4..7). */
    uint8_t hdr[SECRETSEEDBYTES + 8];
    keccakx4_state *st = (keccakx4_state *)(void *)ys->nway_opaque;
    const __m256i zero = _mm256_setzero_si256();
    const int hdr_words = (int)(SECRETSEEDBYTES / 8 + 1);
    const int rate_words = SAMPLE_Y_SHAKE_RATE / 8;
    int i;

    _Static_assert((SECRETSEEDBYTES % 8) == 0 &&
                       (2 + SECRETSEEDBYTES) < SAMPLE_Y_SHAKE_RATE,
                   "SampleY SHAKE input fits one block with aligned j");
    memset(hdr, 0, sizeof(hdr));
    hdr[0] = DS_SAMPLE_Y;
    memcpy(hdr + 1, seedY, SECRETSEEDBYTES);
    hdr[2 + SECRETSEEDBYTES] = 0x1Fu;
    if (hdr_words == rate_words)
        hdr[SAMPLE_Y_SHAKE_RATE - 1] |= 0x80u;
    for (i = 0; i < hdr_words; i++) {
        __m256i w = _mm256_set1_epi64x((long long)load_le64(hdr + 8 * i));
        st[0].s[i] = w;
        st[1].s[i] = w;
    }
    st[0].s[SECRETSEEDBYTES / 8] = _mm256_or_si256(
        st[0].s[SECRETSEEDBYTES / 8],
        _mm256_set_epi64x(3LL << 8, 2LL << 8, 1LL << 8, 0LL));
    st[1].s[SECRETSEEDBYTES / 8] = _mm256_or_si256(
        st[1].s[SECRETSEEDBYTES / 8],
        _mm256_set_epi64x(7LL << 8, 6LL << 8, 5LL << 8, 4LL << 8));
    for (i = hdr_words; i < rate_words - 1; i++) {
        st[0].s[i] = zero;
        st[1].s[i] = zero;
    }
    if (hdr_words < rate_words) {
        __m256i end_bit = _mm256_set1_epi64x((long long)(1ULL << 63));
        st[0].s[rate_words - 1] = end_bit;
        st[1].s[rate_words - 1] = end_bit;
    }
    for (i = rate_words; i < 25; i++) {
        st[0].s[i] = zero;
        st[1].s[i] = zero;
    }
    shuttle_zeroize(hdr, sizeof(hdr));
#    else
    uint8_t nonces[SAMPLE_Y_LANES][1 + SECRETSEEDBYTES + 1];
    xof_ctx_avx2 *st = (xof_ctx_avx2 *)(void *)ys->nway_opaque;
    unsigned h, k;

    for (h = 0; h < 2u; h++) {
        const uint8_t *ptrs[XOF_LANES_AVX2];
        for (k = 0; k < (unsigned)XOF_LANES_AVX2; k++) {
            unsigned j = h * (unsigned)XOF_LANES_AVX2 + k;
            nonces[j][0] = DS_SAMPLE_Y;
            memcpy(nonces[j] + 1, seedY, SECRETSEEDBYTES);
            nonces[j][1 + SECRETSEEDBYTES] = (uint8_t)j;
            ptrs[k] = nonces[j];
        }
        xof256_avx2_init(&st[h], ptrs, sizeof(nonces[0]));
    }
    shuttle_zeroize(nonces, sizeof(nonces));
#    endif
    ys->next_lane = 0;
    ys->pos = 0;
    ys->avail = 0;
    ys->err = 0;
#else
    uint8_t in[1 + SECRETSEEDBYTES + 1];
    unsigned j;
    in[0] = DS_SAMPLE_Y;
    memcpy(in + 1, seedY, SECRETSEEDBYTES);
    for (j = 0; j < SAMPLE_Y_LANES; j++) {
        in[1 + SECRETSEEDBYTES] = (uint8_t)j;
        sample_y_xof_init(&ys->lanes[j], in, sizeof(in));
    }
    shuttle_zeroize(in, sizeof(in));
    ys->next_lane = 0;
    ys->pos = 0;
    ys->avail = 0;
    ys->err = 0;
#endif
}

int sample_y_stream_ensure(sample_y_stream *ys, size_t need)
{
    if (ys->err != 0)
        return -1;
#if defined(SAMPLE_Y_AVX2_STREAM) && defined(__AVX2__)
#    if defined(SHA3_MODE)
    while (ys->avail < need) {
        uint8_t *dst;
        if (ys->pos + ys->avail + (size_t)SAMPLE_Y_UNIT_BYTES >
            sizeof(ys->buf)) {
            if (ys->avail)
                memmove(ys->buf, ys->buf + ys->pos, ys->avail);
            ys->pos = 0;
        }
        dst = ys->buf + ys->pos + ys->avail;
        {
            PROF_START(ts);
            shakex4x2_squeeze_sample_y_unit(
                dst, (keccakx4_state *)(void *)ys->nway_opaque);
            PROF_SQ(SAMPLE_Y_UNIT_BYTES);
            PROF_STOP(PT_G_SHAKE, ts);
        }
        ys->avail += SAMPLE_Y_UNIT_BYTES;
    }
#    else
    while (ys->avail < need) {
        uint8_t *dst;
        if (ys->pos + ys->avail + (size_t)SAMPLE_Y_HALF_UNIT_BYTES >
            sizeof(ys->buf)) {
            if (ys->avail)
                memmove(ys->buf, ys->buf + ys->pos, ys->avail);
            ys->pos = 0;
        }
        dst = ys->buf + ys->pos + ys->avail;
        {
            PROF_START(ts);
            xof_ctx_avx2 *st = (xof_ctx_avx2 *)(void *)ys->nway_opaque;
            uint8_t *outp[XOF_LANES_AVX2];
            unsigned k;
            for (k = 0; k < (unsigned)XOF_LANES_AVX2; k++) {
                outp[k] =
                    dst + (size_t)k * (size_t)SAMPLE_Y_LANE_UNIT_BYTES;
            }
            int rc = xof256_avx2_squeeze(&st[ys->next_lane], outp,
                                         SAMPLE_Y_LANE_UNIT_BYTES);
            PROF_SQ(SAMPLE_Y_HALF_UNIT_BYTES);
            PROF_STOP(PT_G_SHAKE, ts);
            if (rc != 0) {
                ys->err = -1;
                shuttle_zeroize(ys->buf, sizeof(ys->buf));
                return -1;
            }
        }
        ys->next_lane ^= 1u;
        ys->avail += SAMPLE_Y_HALF_UNIT_BYTES;
    }
#    endif
#else
    while (ys->avail < need) {
        if (ys->pos + ys->avail + (size_t)SAMPLE_Y_LANE_UNIT_BYTES >
            sizeof(ys->buf)) {
            if (ys->avail)
                memmove(ys->buf, ys->buf + ys->pos, ys->avail);
            ys->pos = 0;
        }
        {
            PROF_START(ts);
            sample_y_xof_squeeze(&ys->lanes[ys->next_lane],
                                 ys->buf + ys->pos + ys->avail,
                                 SAMPLE_Y_LANE_UNIT_BYTES);
            PROF_STOP(PT_G_SHAKE, ts);
        }
        ys->next_lane = (ys->next_lane + 1u) & (SAMPLE_Y_LANES - 1u);
        ys->avail += SAMPLE_Y_LANE_UNIT_BYTES;
    }
#endif
    return 0;
}

int sample_y_stream_vec(sample_y_stream *ys, int32_t *dst, size_t total,
                        size_t batch_cap)
{
    uint8_t signs[SAMPLE_Y_SIGN_BYTES + SAMPLE_Y_SIGN_PAD];
    const size_t sign_bytes = (total + 7u) / 8u;
    size_t coefcnt = 0;
    size_t batches = 0;
    gauss_pool pool;
    int exhausted;
#if defined(PROF_TIME) || defined(PROF_RAND) || \
    !(defined(USE_AVX2_SAMPLER) && defined(__AVX2__))
    int32_t x[GAUSS_BATCH];
    uint8_t yv[GAUSS_BATCH];
    uint64_t thr[GAUSS_BATCH];
#endif

    if (total > (size_t)KVEC * (size_t)N)
        return 1;

    if (sample_y_stream_ensure(ys, sign_bytes) != 0) {
        shuttle_zeroize(dst, total * sizeof(int32_t));
        return -1;
    }
    memcpy(signs, ys->buf + ys->pos, sign_bytes);
    memset(signs + sign_bytes, 0, sizeof(signs) - sign_bytes);
    PROF_USE(PU_SIGNS, sign_bytes);
    ys->pos += sign_bytes;
    ys->avail -= sign_bytes;

    if (sample_y_stream_ensure(ys, SAMPLE_Y_POOL_BYTES) != 0) {
        shuttle_zeroize(signs, sizeof(signs));
        shuttle_zeroize(dst, total * sizeof(int32_t));
        return -1;
    }
    gauss_pool_load(&pool, ys->buf + ys->pos);
    ys->pos += SAMPLE_Y_POOL_BYTES;
    ys->avail -= SAMPLE_Y_POOL_BYTES;

    while (coefcnt < total && batches < batch_cap) {
        const uint8_t *batch;
        int consumed;

        if (sample_y_stream_ensure(ys, SAMPLE_Y_BATCH_BYTES) != 0) {
            shuttle_zeroize(signs, sizeof(signs));
#if defined(PROF_TIME) || defined(PROF_RAND) || \
    !(defined(USE_AVX2_SAMPLER) && defined(__AVX2__))
            shuttle_zeroize(x, sizeof(x));
            shuttle_zeroize(yv, sizeof(yv));
            shuttle_zeroize(thr, sizeof(thr));
#endif
            shuttle_zeroize(&pool, sizeof(pool));
            shuttle_zeroize(dst, total * sizeof(int32_t));
            return -1;
        }
        batch = ys->buf + ys->pos;

#if !(defined(PROF_TIME) || defined(PROF_RAND)) && \
    defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
        consumed = gauss_minibatch_avx2(dst, &coefcnt, total, batch, signs,
                                        &pool);
        (void)consumed;
#else
        {
            PROF_START(tb);
            sampler_sigma2(x, batch, &pool);
            PROF_STOP(PT_G_BASESAMP, tb);
            PROF_USE(PU_SIGMA_S, SAMPLE_Y_CDT_RAND_BYTES);
        }

        memcpy(yv, batch + SAMPLE_Y_CDT_RAND_BYTES, SAMPLE_Y_Y_RAND_BYTES);
        PROF_USE(PU_Y, SAMPLE_Y_Y_RAND_BYTES);

        {
            PROF_START(te);
            sampler_thresh63_batch(thr, x, yv);
            PROF_STOP(PT_G_APPROXEXP, te);
        }

        {
            PROF_START(tf);
            consumed = gauss_finalize_batch(
                dst, &coefcnt, total, x, yv, thr,
                batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES,
                signs, &pool);
            PROF_USE(PU_GTAIL,
                     (size_t)consumed * (size_t)SAMPLE_Y_TAIL_FRESH_BYTES);
            (void)consumed;
            PROF_STOP(PT_G_FINAL, tf);
        }
#endif

        ys->pos += SAMPLE_Y_BATCH_BYTES;
        ys->avail -= SAMPLE_Y_BATCH_BYTES;
        batches++;
    }

    exhausted = (int)((pool.exhausted != 0u) | (coefcnt < total));
    shuttle_zeroize(signs, sizeof(signs));
#if defined(PROF_TIME) || defined(PROF_RAND) || \
    !(defined(USE_AVX2_SAMPLER) && defined(__AVX2__))
    shuttle_zeroize(x, sizeof(x));
    shuttle_zeroize(yv, sizeof(yv));
    shuttle_zeroize(thr, sizeof(thr));
#endif
    shuttle_zeroize(&pool, sizeof(pool));
    return exhausted;
}

int sample_y(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES])
{
    sample_y_stream ys;
    int exhausted;

    _Static_assert(sizeof(poly) == 4 * N, "poly flat layout");

    sample_y_stream_init(&ys, seedY);
    exhausted = sample_y_stream_vec(&ys, y[0].coeffs, (size_t)KVEC * N,
                                    SAMPLE_Y_BATCH_CAP);
    shuttle_zeroize(&ys, sizeof(ys));
    return exhausted;
}
