/*
 * polyvec.c -- vector-level XOF-driven sampling surface (AVX-512 FORK).
 *
 * =========================================================================
 *  What this is
 * =========================================================================
 * This is the AVX-512 fork of ref/polyvec.c.  It is BYTE-EXACT to the
 * scalar reference: every Expand / Sample routine consumes the IDENTICAL
 * PRNG stream (same nonces, same order, same amount) and produces the
 * IDENTICAL sampled coefficients, so make check-kat reproduces the EXACT
 * ref NGCC/SHA3 hashes.  Only the INSTRUCTION SELECTION of two hot inner
 * loops changes:
 *
 *   1. ExpandA uniform-[0,q) rejection scan (uniform_reject_chunk):
 *      vectorized to a 32-wide AVX-512 reject + vpcompressw compaction,
 *      consuming the SAME contiguous 2-byte candidates in the SAME
 * ascending order with the SAME mask + unsigned-q test as the scalar
 *      us_next_candidate -> dst stream.  (ExpandA is ~25% of Sign and
 *      ~83% of Verify -- the headline lever.)  This is the AVX-512 analog
 * of the avx2 BMI2 pdep/pext path: a native unsigned 16-bit compare
 * (_mm512_cmplt_epu16_mask) yields a 32-bit accept mask, and
 *      _mm512_mask_compressstoreu_epi16 (vpcompressw, requires VBMI2)
 * gathers the surviving uint16 to the front in ascending lane order.
 *
 *   2. ExpandS / SampleY BaseSampler magnitude scan goes through the
 * AVX-512 cdt_scan96 (the sampler.c fork), which is bit-identical to
 * the scalar borrow chain.  The wide-Gaussian finalize, the
 * zero-fold/sign logic and the ApproxExp Bernoulli
 * (approx_exp_accept_q64_x4) are kept scalar (cheap per candidate, already
 * bit-exact, low register pressure)
 *      -- they are called from this file gauss_stream_chunk /
 * noise_minibatch exactly as the scalar reference does.
 *
 * Everything else (ExpandSeeds/ExpandSigningSeeds/SampleC, the
 * gauss_stream orchestration, the per-attempt byte schedule, the
 * OUTPUT-indexed sign stream) is copied VERBATIM from ref/polyvec.c.  When
 * -DUSE_AVX512_SAMPLER is NOT defined the file is bit-for-bit the scalar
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

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
#    include <immintrin.h>
#endif

/* ===================================================================== *
 *  N-way batched XOF refill (USE_AVX512_XOF_NWAY)                        *
 * ===================================================================== *
 *
 *  This mirrors the avx2 fork's xof_nway_fill16 / gs_batch_first_fill
 *  design at the AVX-512 lane width.  ExpandA / ExpandS / SampleY each
 *  partition their work into the fixed XOF_STREAMS (=16) logical streams.
 *  The scalar reference fills the 16 lanes one at a time with 16
 *  SEQUENTIAL single-stream xof128/256 squeezes -- and profiling shows
 * that squeeze (the SM3/SHAKE XOF) is the dominant cost of ExpandA (~83%
 * of Verify, ~25% of Sign) and a large part of SampleY.
 *
 *  This fork keeps the *bytes* identical but computes the 16 streams'
 *  initial blocks N-AT-A-TIME with the already-built, lane-equivalent
 * N-way AVX-512 primitives (16-way SM3 under NGCC_MODE, 8-way SHAKE under
 *  SHA3_MODE), filling all 16 lane buffers in XOF_STREAMS/XOF_LANES_AVX512
 *  batched passes (a SINGLE pass of 16-way SM3, or 2 passes of 8-way
 * SHAKE) instead of 16 sequential single-stream squeezes.
 *
 *  WHY THIS IS BYTE-EXACT (lane-equivalence, test-verified):
 *  lane k of an N-way init+squeeze over the per-lane nonce
 *      tag || seed || LE16(stream_idx) || LE16(refill)
 *  produces the IDENTICAL byte stream as the scalar xof128/256 over the
 *  SAME absorbed nonce.  The 16-way SM3 / 8-way SHAKE kernels were proven
 *  byte-for-byte equal to the scalar reference (test_xof_nway, sm3-test,
 * the existing Keccak gate).  We do NOT change which bytes a stream gets,
 * only compute them N-at-a-time -- so the sampled coefficients and the KAT
 * are unchanged.  The SM3 DRBG has no sub-call rate cursor (each lane
 * draws its WHOLE block in one squeeze), which is exactly the
 * one-squeeze-per-fill / no-rate-cursor discipline the scalar streams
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
#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
#    define SHUTTLE_XOF_DECLARE_AVX512 1
#    include "symmetric.h" /* xof_ctx_avx512, xof128/256_avx512_* */

/* At most XOF_STREAMS/XOF_LANES_AVX512 N-way passes cover the 16 logical
 * streams (1 for 16-way SM3, 2 for 8-way SHAKE).  XOF_STREAMS is a
 * multiple of XOF_LANES_AVX512 for both MODEs (16 % 16 == 0, 16 % 8 == 0),
 * so the passes tile the streams exactly with no partial trailing pass; a
 * caller that needs only nfill streams drives ceil(nfill / lanes) of them.
 */
_Static_assert(
    (XOF_STREAMS % XOF_LANES_AVX512) == 0,
    "16 logical streams must tile the N-way lane count exactly");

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
 * all 16 streams in one pass (16-way SM3) this is always a single pass;
 * the win is in the 8-way SHAKE path, where a caller needing <= 8 lanes
 * skips the second pass entirely.
 *
 * Lane k of pass p serves logical stream (p*XOF_LANES_AVX512 + k),
 * matching shuttle_xof_stream_of() -- so dst[stream_idx] gets lane k's
 * bytes, which the N-way primitive guarantees equals the scalar xof over
 * nonces[stream]. */
#    if !defined(SHA3_MODE)
static int xof_nway_fill16(uint8_t *const dst[XOF_STREAMS],
                           const uint8_t *const nonces[XOF_STREAMS],
                           size_t nonce_len, size_t block_len,
                           int use_xof128, unsigned nfill)
{
    const unsigned passes = (nfill + (unsigned)XOF_LANES_AVX512 - 1) /
                            (unsigned)XOF_LANES_AVX512;
    unsigned pass, k;
    for (pass = 0; pass < passes; pass++) {
        const uint8_t *seedp[XOF_LANES_AVX512];
        uint8_t *outp[XOF_LANES_AVX512];
        xof_ctx_avx512 ctx;
        int rc;
        for (k = 0; k < (unsigned)XOF_LANES_AVX512; k++) {
            unsigned s = pass * (unsigned)XOF_LANES_AVX512 + k;
            seedp[k] = nonces[s];
            outp[k] = dst[s];
        }
        if (use_xof128) {
            xof128_avx512_init(&ctx, seedp, nonce_len);
            rc = xof128_avx512_squeeze(&ctx, outp, block_len);
        } else {
            xof256_avx512_init(&ctx, seedp, nonce_len);
            rc = xof256_avx512_squeeze(&ctx, outp, block_len);
        }
        shuttle_zeroize(&ctx, sizeof(ctx));
        if (rc != 0)
            return -1;
    }
    return 0;
}
#    endif /* !SHA3_MODE */
#endif     /* USE_AVX512_XOF_NWAY && __AVX512F__ */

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

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
/* uniform_reject_block_avx512 -- 32-wide AVX-512 rejection over a
 * contiguous run of 2-byte candidates already resident in the stream
 * buffer, byte-identical to a run of scalar us_next_candidate() calls.
 *
 * Consumes whole 32-candidate (64-byte) chunks from `src` while >= 32
 * input candidates and >= 32 output slots remain, masking `& (2^DQ-1)` and
 * accepting iff `< q` via the NATIVE unsigned 16-bit compare
 * _mm512_cmplt_epu16_mask (the AVX-512 analog of the avx2
 * min_epu16==self trick).  The 32-bit accept mask drives
 * _mm512_mask_compressstoreu_epi16 (vpcompressw, VBMI2): the surviving
 * uint16 are written to dst[*cnt..) in ascending input order (vpcompressw
 * preserves lane order), exactly like the scalar accept stream.  Returns
 * the number of INPUT candidates consumed (always a multiple of 32); the
 * caller advances the byte cursor by 2x that and finishes the sub-32
 * remainder / refill on the scalar path so EVERY byte matches the scalar
 * schedule.  `incap` = candidates available, `want` = total output count
 * for the chunk. */
static size_t uniform_reject_block_avx512(uint16_t *dst, size_t *cnt,
                                          size_t want, const uint8_t *src,
                                          size_t incap)
{
    const uint16_t qmask = (uint16_t)((1u << DQ_BITS) - 1u);
    const __m512i maskv = _mm512_set1_epi16((short)qmask);
    const __m512i qv = _mm512_set1_epi16((short)(uint16_t)Q);
    size_t in = 0;
    while (in + 32 <= incap && *cnt + 32 <= want) {
        __m512i f = _mm512_and_si512(
            _mm512_loadu_si512((const __m512i *)(src + 2 * in)), maskv);
        /* native unsigned (f < Q) -> 32-bit accept mask */
        __mmask32 acc = _mm512_cmplt_epu16_mask(f, qv);
        /* Compact the surviving uint16 to the front of a register and
         * store all 32 lanes: the loop condition keeps dst[*cnt, *cnt+32)
         * inside the request, and the lanes past the accepted ones are
         * overwritten by later accepted values before the request ends.
         * A register compress plus a plain store avoids the slow
         * memory-destination vpcompressw. */
        _mm512_storeu_si512((void *)(dst + *cnt),
                            _mm512_maskz_compress_epi16(acc, f));
        *cnt += (size_t)_mm_popcnt_u32((unsigned)acc);
        in += 32;
    }
    return in;
}
#endif /* USE_AVX512_SAMPLER && __AVX512F__ */

/* Sample `count` uniform coeffs in [0,q) (ascending index) into `dst`.
 *
 * Byte-exact to the scalar reference (a run of `count` accepted
 * us_next_candidate() draws).  Under AVX-512 the bulk of the in-buffer
 * candidates is processed 32-at-a-time (uniform_reject_block_avx512); the
 * sub-32 remainder inside the current buffer and any refill boundary fall
 * back to the scalar us_next_candidate path -- so the consumed bytes, the
 * candidate order, the mask and the unsigned-q test are identical, and the
 * accepted stream matches the scalar oracle exactly (constant-time). */
static void uniform_reject_chunk(uniform_stream *us, uint16_t *dst,
                                 size_t count)
{
    size_t cnt = 0;
#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
    while (cnt < count) {
        /* whole candidates currently resident in the buffer */
        size_t incap = (us->avail - us->pos) / (size_t)BQ;
        if (incap >= 32 && cnt + 32 <= count) {
            /* SIMD bulk: consume whole 32-candidate chunks (>=32 in, >=32
             * out slots).  Returns 0 only when no full chunk fit, in which
             * case the scalar step below makes progress. */
            size_t consumed = uniform_reject_block_avx512(
                dst, &cnt, count, us->buf + us->pos, incap);
            us->pos += consumed * (size_t)BQ;
            if (consumed != 0)
                continue; /* re-evaluate buffer/output capacity */
        }
        /* scalar step: handles the sub-32 input remainder, the sub-32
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

#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__) && \
    defined(SHA3_MODE)
/* SHA3_MODE ExpandA: tight initial SHAKE128 block count per lane (3 for
 * 128, 4 for 256, 7 for 512 -- capped by UNIFORM_DRAW/168 so
 * test_shortfall still forces continuation squeezes).  SHUTTLE-512 needs
 * 1130 B/lane on average (sd 15.3 B), so 7 blocks (1176 B) covers 99.87%
 * of lanes without wasting 2 extra blocks (4 8-way perms) per call.  A
 * lane that exhausts its initial buffer extracts its live Keccak state
 * directly from the 8-way state and squeezes 168-byte blocks scalar with
 * no re-absorb or fast-forward. */
#    define EXPAND_A_SHA3_DRAW_BLKS \
        ((size_t)UNIFORM_DRAW / (size_t)SHAKE128_RATE)
#    if SHUTTLE_MODE == 512
#        define EXPAND_A_SHA3_BLOCKS \
            (EXPAND_A_SHA3_DRAW_BLKS > 7u ? 7u : EXPAND_A_SHA3_DRAW_BLKS)
#    else
#        define EXPAND_A_SHA3_BLOCKS EXPAND_A_SHA3_DRAW_BLKS
#    endif

typedef struct {
    const uint8_t *src;
    size_t pos;
    size_t avail;
    const keccakx8_state *st8;
    unsigned lane;
    int ctx_ready;
    keccak_state ctx;
    uint8_t extra[SHAKE128_RATE];
} expand_a_sha3_lane;

#    if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#    endif
static void
expand_a_sha3_refill(expand_a_sha3_lane *ls)
{
    if (!ls->ctx_ready) {
        uint64_t tmp[8];
        unsigned w;
        for (w = 0; w < 25; w++) {
            _mm512_storeu_si512(tmp, ls->st8->s[w]);
            ls->ctx.s[w] = tmp[ls->lane];
        }
        ls->ctx.pos = SHAKE128_RATE;
        ls->ctx_ready = 1;
    }
    shake128_squeezeblocks(ls->extra, 1, &ls->ctx);
    ls->src = ls->extra;
    ls->pos = 0;
    ls->avail = SHAKE128_RATE;
}

#    if defined(USE_AVX512_SAMPLER) && defined(__BMI2__)
/* Bounded 32-candidate rejection step: reads the n <= 32 candidates at
 * src, accepts those below q, and stores at most `rem` of them (the first
 * ones in input order) at dst.  Returns the number of candidates consumed:
 * all n when fewer than rem were accepted, otherwise the index just past
 * the rem-th accepted candidate, exactly where a candidate-by-candidate
 * loop that stops at its rem-th acceptance would leave the stream.  *got
 * receives the number stored.  The lanes beyond n are masked out of both
 * the load and the accept mask.  ExpandA data is public. */
static inline size_t uniform_reject_bounded32(uint16_t *dst, size_t rem,
                                              const uint8_t *src,
                                              unsigned n, size_t *got)
{
    const __m512i maskv =
        _mm512_set1_epi16((short)(uint16_t)((1u << DQ_BITS) - 1u));
    const __m512i qv = _mm512_set1_epi16((short)(uint16_t)Q);
    const __mmask32 inm =
        (n >= 32) ? (__mmask32)0xFFFFFFFFu : (__mmask32)((1u << n) - 1u);
    __m512i f =
        _mm512_and_si512(_mm512_maskz_loadu_epi16(inm, src), maskv);
    uint32_t acc = (uint32_t)_mm512_mask_cmplt_epu16_mask(inm, f, qv);
    unsigned pc = (unsigned)_mm_popcnt_u32(acc);
    if (pc < rem) {
        _mm512_mask_compressstoreu_epi16(dst, (__mmask32)acc, f);
        *got = pc;
        return n;
    }
    /* keep only the lowest rem accepted lanes (rem <= pc <= 32) */
    acc = _pdep_u32((rem >= 32) ? 0xFFFFFFFFu : ((1u << rem) - 1u), acc);
    _mm512_mask_compressstoreu_epi16(dst, (__mmask32)acc, f);
    *got = rem;
    return (size_t)(32 - __builtin_clz(acc));
}
#    endif

static void uniform_reject_chunk_sha3(expand_a_sha3_lane *ls,
                                      uint16_t *dst, size_t count)
{
    size_t cnt = 0;
#    if defined(USE_AVX512_SAMPLER) && defined(__BMI2__)
    /* Every candidate, including the tail of the request and of each
     * buffer, goes through the bounded SIMD step; candidates never
     * straddle a buffer (both buffer sizes are even and BQ == 2). */
    _Static_assert(BQ == 2 && (SHAKE128_RATE % 2) == 0,
                   "ExpandA SHA3 candidates are whole 2-byte words");
    while (cnt < count) {
        size_t incap = (ls->avail - ls->pos) >> 1;
        size_t got;
        if (incap == 0) {
            expand_a_sha3_refill(ls);
            continue;
        }
        if (incap >= 32 && cnt + 32 <= count) {
            /* Bulk: whole 32-candidate words while 32 output slots
             * remain, so the consumed count is a constant 32 and the
             * loop carries no data-dependent address chain. */
            size_t consumed = uniform_reject_block_avx512(
                dst, &cnt, count, ls->src + ls->pos, incap);
            ls->pos += consumed << 1;
            continue;
        }
        ls->pos += uniform_reject_bounded32(
                       dst + cnt, count - cnt, ls->src + ls->pos,
                       (unsigned)(incap < 32 ? incap : 32), &got)
                   << 1;
        cnt += got;
    }
#    else
    const uint32_t mask = (1u << DQ_BITS) - 1u;
    while (cnt < count) {
        uint16_t a;
        do {
            if (ls->pos + (size_t)BQ > ls->avail)
                expand_a_sha3_refill(ls);
            a = (uint16_t)get_le_masked(ls->src + ls->pos, BQ, mask);
            ls->pos += BQ;
        } while (a >= (uint16_t)Q);
        dst[cnt++] = a;
    }
#    endif
}
#endif /* USE_AVX512_XOF_NWAY && __AVX512F__ && SHA3_MODE */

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

#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__) && \
    defined(SHA3_MODE)
    /* Gather-free, stack-local 8-way SHAKE128 ExpandA: 2 passes of 8
     * lanes, squeezing EXPAND_A_SHA3_BLOCKS blocks/lane directly into an
     * L1-resident stack buffer and consuming each pass immediately. */
    {
        uint8_t hdr[SEEDBYTES + 8];
        uint8_t buf[8][EXPAND_A_SHA3_BLOCKS * SHAKE128_RATE];
        keccakx8_state st;
        const __m512i zero = _mm512_setzero_si512();
        const __m512i rbit = _mm512_set1_epi64((long long)(1ULL << 63));
        const unsigned hdr_words = (unsigned)(SEEDBYTES / 8 + 1);
        unsigned pass, k, w;

        _Static_assert((SEEDBYTES % 8) == 0 &&
                           (SEEDBYTES / 8 + 1) < (SHAKE128_RATE / 8) &&
                           XOF_STREAMS == 16 && BQ == 2,
                       "ExpandA SHA3 broadcast absorb invariants");
        memset(hdr, 0, sizeof(hdr));
        hdr[0] = DS_EXPAND_A;
        memcpy(hdr + 1, seedA, SEEDBYTES);
        hdr[3 + SEEDBYTES] = 0x1Fu;

        for (pass = 0; pass < 2; pass++) {
            long long base = (long long)(pass * 8u);
            for (w = 0; w < hdr_words; w++) {
                st.s[w] =
                    _mm512_set1_epi64((long long)load_le64(hdr + 8 * w));
            }
            st.s[SEEDBYTES / 8] = _mm512_or_si512(
                st.s[SEEDBYTES / 8],
                _mm512_set_epi64((base + 7) << 8, (base + 6) << 8,
                                 (base + 5) << 8, (base + 4) << 8,
                                 (base + 3) << 8, (base + 2) << 8,
                                 (base + 1) << 8, (base + 0) << 8));
            for (w = hdr_words; w < SHAKE128_RATE / 8 - 1; w++)
                st.s[w] = zero;
            st.s[SHAKE128_RATE / 8 - 1] = rbit;
            for (w = SHAKE128_RATE / 8; w < 25; w++)
                st.s[w] = zero;

            shake128x8_squeezeblocks(buf[0], buf[1], buf[2], buf[3],
                                     buf[4], buf[5], buf[6], buf[7],
                                     EXPAND_A_SHA3_BLOCKS, &st);

            for (k = 0; k < 8; k++) {
                expand_a_sha3_lane ls;
                t = pass * 8u + k;
                ls.src = buf[k];
                ls.pos = 0;
                ls.avail = sizeof(buf[k]);
                ls.st8 = &st;
                ls.lane = k;
                ls.ctx_ready = 0;
                uniform_reject_chunk_sha3(&ls, abar + (size_t)t * wa, wa);
                uniform_reject_chunk_sha3(&ls, hbar + (size_t)t * wh, wh);
            }
        }
        return 0;
    }
#elif defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
    /* N-WAY BATCHED INITIAL FILL: draw the refill==0 FIRST SLICE
     * (UNIFORM_DRAW bytes) of all XOF_STREAMS lanes N-at-a-time (16-way
     * SM3 = 1 pass / 8-way SHAKE = 2 passes), byte-exact to 16 sequential
     * scalar us_fill() slices (lane-equivalence).  ExpandA is the headline
     * lever: this replaces 16 sequential xof128 squeezes -- the dominant
     * cost of Verify (~83%) and a big chunk of Sign -- with
     * XOF_STREAMS/XOF_LANES_AVX512 batched squeezes, now right-sized so
     * the wasted tail is never squeezed.  Then the (already vectorized)
     * per-lane uniform_reject_chunk runs on each pre-filled buffer,
     * drawing any further slice on the scalar path.  UNIFORM_DRAW is a
     * whole multiple of the per-MODE squeeze granularity, so the N-way
     * squeeze is rate-aligned and byte-exact. */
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
            if (xof_nway_fill16(dst, nonces, us[0].nonce_len, UNIFORM_DRAW,
                                /*use_xof128=*/1,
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
                us[t].avail = UNIFORM_DRAW;
                us[t].drawn = UNIFORM_DRAW;
                us[t].ctx_ready = 0;
                uniform_reject_chunk(&us[t], abar + (size_t)t * wa, wa);
                uniform_reject_chunk(&us[t], hbar + (size_t)t * wh, wh);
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

#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__) && \
    defined(SHA3_MODE)
static inline void xor_into_keccak_state(uint64_t g[25], size_t pos,
                                         const uint8_t *src, size_t len)
{
    uint8_t *gb = (uint8_t *)g;
    size_t i = 0;
    if (pos == 0) {
        size_t nw = len >> 3;
        for (i = 0; i < nw; ++i)
            g[i] ^= load_le64(src + 8 * i);
        i = nw << 3;
    }
    for (; i < len; ++i)
        gb[pos + i] ^= src[i];
}

/* Cold fallback for very long messages where HashMsg + ExpandSigningSeeds
 * exceed all 16-lane ExpandA SHAKE128 blocks. */
#    if defined(__GNUC__)
__attribute__((noinline))
#    endif
static void
expand_a_prehash_tail(uint64_t g[25], uint8_t *ess_in, size_t ess_pre_len,
                      unsigned phase, size_t pos, size_t ctx_off,
                      size_t m_off, size_t ess_off, uint8_t *mu,
                      uint8_t *seedY0, keccak_state *ess_base_out,
                      const uint8_t *ctx, size_t ctxlen, const uint8_t *m,
                      size_t mlen, const uint8_t *masterK,
                      const uint8_t *rnd)
{
    if (phase == 1) {
        keccak_state hm;
        memcpy(hm.s, g, sizeof(hm.s));
        hm.pos = (unsigned int)pos;
        if (ctxlen > ctx_off)
            shake256_absorb(&hm, ctx + ctx_off, ctxlen - ctx_off);
        if (mlen > m_off)
            shake256_absorb(&hm, m + m_off, mlen - m_off);
        shake256_finalize(&hm);
        shake256_squeeze(mu, CHALLENGESEEDBYTES, &hm);
        shuttle_zeroize(&hm, sizeof(hm));

        memset(g, 0, 25 * sizeof(uint64_t));
        ess_in[0] = DS_EXPAND_SIGNING;
        memcpy(ess_in + 1, masterK, CHALLENGESEEDBYTES);
        memcpy(ess_in + 1 + CHALLENGESEEDBYTES, rnd, RNDBYTES);
        memcpy(ess_in + 1 + CHALLENGESEEDBYTES + RNDBYTES, mu,
               CHALLENGESEEDBYTES);
        ess_off = 0;
        phase = 2;
    }
    if (phase == 2) {
        keccak_state ess;
        static const uint8_t z4[4] = {0, 0, 0, 0};
        memcpy(ess.s, g, sizeof(ess.s));
        ess.pos = 0;
        shake256_absorb(&ess, ess_in + ess_off, ess_pre_len - ess_off);
        if (ess_base_out != NULL)
            *ess_base_out = ess;
        shake256_absorb(&ess, z4, sizeof(z4));
        shake256_finalize(&ess);
        shake256_squeeze(seedY0, SECRETSEEDBYTES, &ess);
        shuttle_zeroize(&ess, sizeof(ess));
    }
}

/* Fused ExpandA + Sign pre-loop scalar hashes (HashMsg +
 * ExpandSigningSeeds(kappa=0)): interleaves the scalar GPR SHAKE256
 * permutations with ExpandA's 8-way ZMM SHAKE128 permutations so all
 * pre-loop scalar permutations are absorbed into ExpandA pass 0 (and
 * pass 1 for very long messages) with byte-identical output. */
void expand_a_and_prehash(uint16_t *abar, uint16_t *hbar,
                          const uint8_t *seedA, uint8_t *mu,
                          uint8_t *seedY0, keccak_state *ess_base_out,
                          const uint8_t *tr, const uint8_t *ctx,
                          size_t ctxlen, const uint8_t *m, size_t mlen,
                          const uint8_t *masterK, const uint8_t *rnd)
{
    enum {
        ESS_PRE_LEN =
            1 + CHALLENGESEEDBYTES + RNDBYTES + CHALLENGESEEDBYTES
    };
    const size_t na = (size_t)EM * N;
    const size_t nh = (size_t)EM * ELL * N;
    const size_t wa = na / XOF_STREAMS;
    const size_t wh = nh / XOF_STREAMS;
    uint8_t hdr[SEEDBYTES + 8];
    uint8_t buf[8][EXPAND_A_SHA3_BLOCKS * SHAKE128_RATE];
    keccakx8_state st;
    struct {
        union {
            __m512i align[4];
            uint64_t u[25];
        } g;
        union {
            __m512i align[4];
            uint64_t u[25];
        } g_tmp;
        uint8_t ess_in[ESS_PRE_LEN];
    } sec;
    const __m512i zero = _mm512_setzero_si512();
    const __m512i rbit = _mm512_set1_epi64((long long)(1ULL << 63));
    const unsigned hdr_words = (unsigned)(SEEDBYTES / 8 + 1);
    size_t pos, ctx_off = 0, m_off = 0, ess_off = 0;
    unsigned phase = 1; /* 1: HashMsg, 2: ExpandSigningSeeds(0), 3: done */
    unsigned pass, b, k, w, t;

    _Static_assert((SEEDBYTES % 8) == 0 &&
                       (SEEDBYTES / 8 + 1) < (SHAKE128_RATE / 8) &&
                       XOF_STREAMS == 16 && BQ == 2,
                   "ExpandA SHA3 broadcast absorb invariants");
    _Static_assert(3 + CHALLENGESEEDBYTES < SHAKE256_RATE,
                   "HashMsg prefix must fit inside block 0");
    _Static_assert((ESS_PRE_LEN % SHAKE256_RATE) + 4 < SHAKE256_RATE,
                   "ExpandSigningSeeds kappa must fit inside final block");

    shuttle_zeroize(seedY0, SECRETSEEDBYTES);

    /* Prepare ExpandA broadcast header. */
    memset(hdr, 0, sizeof(hdr));
    hdr[0] = DS_EXPAND_A;
    memcpy(hdr + 1, seedA, SEEDBYTES);
    hdr[3 + SEEDBYTES] = 0x1Fu;

    /* Prepare HashMsg block 0 prefix: DS_HASH_MSG || tr || 0x00 || |ctx|.
     */
    memset(sec.g.u, 0, sizeof(sec.g.u));
    ((uint8_t *)sec.g.u)[0] = DS_HASH_MSG;
    memcpy((uint8_t *)sec.g.u + 1, tr, CHALLENGESEEDBYTES);
    ((uint8_t *)sec.g.u)[1 + CHALLENGESEEDBYTES] = 0x00u;
    ((uint8_t *)sec.g.u)[2 + CHALLENGESEEDBYTES] = (uint8_t)ctxlen;
    pos = 3 + CHALLENGESEEDBYTES;

    for (pass = 0; pass < 2; pass++) {
        long long base = (long long)(pass * 8u);
        for (w = 0; w < hdr_words; w++) {
            st.s[w] = _mm512_set1_epi64((long long)load_le64(hdr + 8 * w));
        }
        st.s[SEEDBYTES / 8] = _mm512_or_si512(
            st.s[SEEDBYTES / 8],
            _mm512_set_epi64((base + 7) << 8, (base + 6) << 8,
                             (base + 5) << 8, (base + 4) << 8,
                             (base + 3) << 8, (base + 2) << 8,
                             (base + 1) << 8, (base + 0) << 8));
        for (w = hdr_words; w < SHAKE128_RATE / 8 - 1; w++)
            st.s[w] = zero;
        st.s[SHAKE128_RATE / 8 - 1] = rbit;
        for (w = SHAKE128_RATE / 8; w < 25; w++)
            st.s[w] = zero;

        b = 0;
        while (b < EXPAND_A_SHA3_BLOCKS && phase < 3) {
            uint8_t *dst_b = buf[0] + (size_t)b * SHAKE128_RATE;
            if (phase == 1) {
                size_t space = (size_t)SHAKE256_RATE - pos;
                size_t c_rem = ctxlen - ctx_off;
                size_t m_rem = mlen - m_off;
                size_t take_c = (c_rem < space) ? c_rem : space;
                size_t rem_space = space - take_c;
                if (m_rem >= rem_space) {
                    if (take_c > 0) {
                        xor_into_keccak_state(sec.g.u, pos, ctx + ctx_off,
                                              take_c);
                        ctx_off += take_c;
                        pos += take_c;
                    }
                    if (rem_space > 0) {
                        xor_into_keccak_state(sec.g.u, pos, m + m_off,
                                              rem_space);
                        m_off += rem_space;
                    }
                    pos = 0;
                    shake128x8_squeezeblock_strided_and_1x(
                        dst_b, sizeof(buf[0]), &st, sec.g.u, sec.g_tmp.u);
                } else {
                    if (c_rem > 0) {
                        xor_into_keccak_state(sec.g.u, pos, ctx + ctx_off,
                                              c_rem);
                        ctx_off = ctxlen;
                        pos += c_rem;
                    }
                    if (m_rem > 0) {
                        xor_into_keccak_state(sec.g.u, pos, m + m_off,
                                              m_rem);
                        m_off = mlen;
                        pos += m_rem;
                    }
                    ((uint8_t *)sec.g.u)[pos] ^= 0x1Fu;
                    ((uint8_t *)sec.g.u)[SHAKE256_RATE - 1] ^= 0x80u;
                    shake128x8_squeezeblock_strided_and_1x(
                        dst_b, sizeof(buf[0]), &st, sec.g.u, sec.g_tmp.u);
                    memcpy(mu, sec.g.u, CHALLENGESEEDBYTES);

                    /* Transition to ExpandSigningSeeds(kappa=0). */
                    memset(sec.g.u, 0, sizeof(sec.g.u));
                    sec.ess_in[0] = DS_EXPAND_SIGNING;
                    memcpy(sec.ess_in + 1, masterK, CHALLENGESEEDBYTES);
                    memcpy(sec.ess_in + 1 + CHALLENGESEEDBYTES, rnd,
                           RNDBYTES);
                    memcpy(sec.ess_in + 1 + CHALLENGESEEDBYTES + RNDBYTES,
                           mu, CHALLENGESEEDBYTES);
                    ess_off = 0;
                    phase = 2;
                }
            } else {
                /* phase == 2: ExpandSigningSeeds(kappa=0) */
                if (ess_off + SHAKE256_RATE <= ESS_PRE_LEN) {
                    xor_into_keccak_state(sec.g.u, 0, sec.ess_in + ess_off,
                                          SHAKE256_RATE);
                    ess_off += SHAKE256_RATE;
                    shake128x8_squeezeblock_strided_and_1x(
                        dst_b, sizeof(buf[0]), &st, sec.g.u, sec.g_tmp.u);
                } else {
                    size_t rem = (size_t)ESS_PRE_LEN - ess_off;
                    xor_into_keccak_state(sec.g.u, 0, sec.ess_in + ess_off,
                                          rem);
                    if (ess_base_out != NULL) {
                        memcpy(ess_base_out->s, sec.g.u, sizeof(sec.g.u));
                        ess_base_out->pos = (unsigned int)rem;
                    }
                    /* kappa == 0: 4 zero bytes leave state unchanged. */
                    ((uint8_t *)sec.g.u)[rem + 4] ^= 0x1Fu;
                    ((uint8_t *)sec.g.u)[SHAKE256_RATE - 1] ^= 0x80u;
                    shake128x8_squeezeblock_strided_and_1x(
                        dst_b, sizeof(buf[0]), &st, sec.g.u, sec.g_tmp.u);
                    memcpy(seedY0, sec.g.u, SECRETSEEDBYTES);
                    phase = 3;
                }
            }
            ++b;
        }

        if (b < EXPAND_A_SHA3_BLOCKS) {
            size_t off = (size_t)b * SHAKE128_RATE;
            shake128x8_squeezeblocks(
                buf[0] + off, buf[1] + off, buf[2] + off, buf[3] + off,
                buf[4] + off, buf[5] + off, buf[6] + off, buf[7] + off,
                (size_t)(EXPAND_A_SHA3_BLOCKS - b), &st);
        }

        for (k = 0; k < 8; k++) {
            expand_a_sha3_lane ls;
            t = pass * 8u + k;
            ls.src = buf[k];
            ls.pos = 0;
            ls.avail = sizeof(buf[k]);
            ls.st8 = &st;
            ls.lane = k;
            ls.ctx_ready = 0;
            uniform_reject_chunk_sha3(&ls, abar + (size_t)t * wa, wa);
            uniform_reject_chunk_sha3(&ls, hbar + (size_t)t * wh, wh);
        }
    }

    if (phase < 3) {
        expand_a_prehash_tail(sec.g.u, sec.ess_in, (size_t)ESS_PRE_LEN,
                              phase, pos, ctx_off, m_off, ess_off, mu,
                              seedY0, ess_base_out, ctx, ctxlen, m, mlen,
                              masterK, rnd);
    }

    shuttle_zeroize(&sec, sizeof(sec));
}
#endif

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

#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
/* gauss_bulk_setup: N-way pre-fill of the gauss lane buffers (xof256:
 * 16-way SM3 = 1 pass / 8-way SHAKE = 2 passes), preserving each lane's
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
static void sm3xof_copy_lane(xof_ctx *dst, const xof_ctx_avx512 *src,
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
    const size_t lanes = (size_t)XOF_LANES_AVX512;
    const size_t passes = (size_t)XOF_STREAMS / lanes;
    const size_t first = gauss_block_bytes(tag, 0);
    const size_t refill = gauss_block_bytes(tag, 1);
    const size_t lane_bytes = first + (K > 1 ? (K - 1) * refill : 0);
    const size_t bulk_bytes = (size_t)XOF_STREAMS * lane_bytes;
    size_t seedlen =
        (tag == DS_SAMPLE_Y) ? SECRETSEEDBYTES : CHALLENGESEEDBYTES;
    size_t nlen = 1 + seedlen + 2;
    uint8_t nonces[XOF_STREAMS][1 + CHALLENGESEEDBYTES + 2];
    xof_ctx_avx512 nctx[XOF_STREAMS / XOF_LANES_AVX512];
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
        const uint8_t *seedp[XOF_LANES_AVX512];
        for (k = 0; k < lanes; k++)
            seedp[k] = nonces[p * lanes + k];
        xof256_avx512_init(&nctx[p], seedp, nlen);
    }
#    ifdef SHA3_MODE
    /* SHAKE is continuous across scalar squeezes; one lane-wide squeeze of
     * the concatenated initial and refill blocks preserves that stream. */
    for (p = 0; p < passes; p++) {
        uint8_t *outp[XOF_LANES_AVX512];
        for (k = 0; k < lanes; k++)
            outp[k] = bulk + (p * lanes + k) * lane_bytes;
        if (xof256_avx512_squeeze(&nctx[p], outp, lane_bytes) != 0) {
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
            uint8_t *outp[XOF_LANES_AVX512];
            for (k = 0; k < lanes; k++) {
                t = p * lanes + k;
                outp[k] = bulk + t * lane_bytes + off;
            }
            if (xof256_avx512_squeeze(&nctx[p], outp, blk) != 0) {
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
#endif /* USE_AVX512_XOF_NWAY && __AVX512F__ */

/* ===================================================================== *
 *  ExpandS (DS 0x03, xof256, 16 lanes; BaseSampler + zero-fold + sign)  *
 * ===================================================================== */
/* noise_consume_minibatch: process ONE NOISE_BATCH mini-batch from the
 * lane buffer (cdt_scan96 over `Z`/`entries`, NOISE_BATCH=32; the AVX-512
 * cdt_scan96 from the sampler.c fork, bit-identical to scalar), then a
 * 2-bit-per-candidate tail (bit0 sign, bit1 zero-fold), 4 cand/byte.  PURE
 * buffer operation -- the caller MUST have ensured >=
 * NOISE_MINIBATCH_RAND_BYTES are resident at gs->buf+gs->pos.  The WHOLE
 * NOISE_MINIBATCH_RAND_BYTES (392) is consumed up front so the cursor
 * advances independently of the *cnt==want early break.  Shared by the
 * scalar (A) and N-way round-robin (B) ExpandS paths so they cannot drift.
 */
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
 * for the non-USE_AVX512_XOF_NWAY build and the malloc-failure fallback.
 */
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

#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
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
 * Under USE_AVX512_XOF_NWAY, all SAMPLE_Y_LANES sub-streams (8 SHAKE128
 * lanes at SHA3-128, 8 SHAKE256 lanes at SHA3-256/512, 16 SM3 XOF lanes
 * in NGCC default mode) are absorbed and squeezed together in whole
 * SAMPLE_Y_UNIT_BYTES lane-major units (8 x 168 = 1344 B at SHA3-128,
 * 8 x 136 = 1088 B at SHA3-256/512, 16 x 128 = 2048 B in NGCC mode). */
#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
_Static_assert(SAMPLE_Y_LANES == XOF_LANES_AVX512,
               "SampleY lane count matches XOF_LANES_AVX512");
#    if defined(SHA3_MODE)
_Static_assert(sizeof(keccakx8_state) <=
                   sizeof(((sample_y_stream *)0)->nway_opaque),
               "sample_y_stream nway_opaque fits keccakx8_state");
#    else
_Static_assert(sizeof(xof_ctx_avx512) <=
                   sizeof(((sample_y_stream *)0)->nway_opaque),
               "sample_y_stream nway_opaque fits xof_ctx_avx512");
#    endif
#endif

#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__) && \
    defined(__AVX512BW__) && defined(__BMI2__)
static inline void zeroize_sample_y_avx512(void *ptr, size_t len)
{
    uint8_t *p = (uint8_t *)ptr;
    const __m512i z = _mm512_setzero_si512();
    while (len >= 256u) {
        _mm512_storeu_si512((void *)(p + 0), z);
        _mm512_storeu_si512((void *)(p + 64), z);
        _mm512_storeu_si512((void *)(p + 128), z);
        _mm512_storeu_si512((void *)(p + 192), z);
        p += 256u;
        len -= 256u;
    }
    while (len >= 64u) {
        _mm512_storeu_si512((void *)p, z);
        p += 64u;
        len -= 64u;
    }
    if (len) {
        _mm512_mask_storeu_epi8(
            p, (__mmask64)_bzhi_u64(~UINT64_C(0), (unsigned)len), z);
    }
    __asm__ volatile("" : : "r"(ptr) : "memory");
}
#    define SAMPLE_Y_ZEROIZE(ptr, len) \
        zeroize_sample_y_avx512((ptr), (len))
#else
#    define SAMPLE_Y_ZEROIZE(ptr, len) shuttle_zeroize((ptr), (len))
#endif

void sample_y_stream_init(sample_y_stream *ys,
                          const uint8_t seedY[SECRETSEEDBYTES])
{
#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
#    if defined(SHA3_MODE)
    /* Gather-free broadcast absorb of 0x08 || seedY || LE8(j), j = 0..7,
     * directly into the 8-way Keccak state: only words
     * 0..SECRETSEEDBYTES/8 carry seed/tag/pad bytes; remaining rate words
     * are zero except the trailing 0x80 rate-end bit. */
    uint8_t hdr[SECRETSEEDBYTES + 8];
    keccakx8_state *st = (keccakx8_state *)(void *)ys->nway_opaque;
    const __m512i zero = _mm512_setzero_si512();
    const int hdr_words = (int)(SECRETSEEDBYTES / 8 + 1);
    int i;

    _Static_assert((SECRETSEEDBYTES % 8) == 0 &&
                       (2 + SECRETSEEDBYTES) < SAMPLE_Y_SHAKE_RATE,
                   "SampleY SHAKE input fits one block with aligned j");
    memset(hdr, 0, sizeof(hdr));
    hdr[0] = DS_SAMPLE_Y;
    memcpy(hdr + 1, seedY, SECRETSEEDBYTES);
    hdr[2 + SECRETSEEDBYTES] = 0x1Fu;
    if (hdr_words == SAMPLE_Y_SHAKE_RATE / 8)
        hdr[SAMPLE_Y_SHAKE_RATE - 1] |= 0x80u;
    for (i = 0; i < hdr_words; i++) {
        st->s[i] = _mm512_set1_epi64((long long)load_le64(hdr + 8 * i));
    }
    st->s[SECRETSEEDBYTES / 8] = _mm512_or_si512(
        st->s[SECRETSEEDBYTES / 8],
        _mm512_set_epi64(7LL << 8, 6LL << 8, 5LL << 8, 4LL << 8, 3LL << 8,
                         2LL << 8, 1LL << 8, 0LL));
    for (i = hdr_words; i < SAMPLE_Y_SHAKE_RATE / 8 - 1; i++)
        st->s[i] = zero;
    if (hdr_words < SAMPLE_Y_SHAKE_RATE / 8)
        st->s[SAMPLE_Y_SHAKE_RATE / 8 - 1] =
            _mm512_set1_epi64((long long)(1ULL << 63));
    for (i = SAMPLE_Y_SHAKE_RATE / 8; i < 25; i++)
        st->s[i] = zero;
    SAMPLE_Y_ZEROIZE(hdr, sizeof(hdr));
#    else
    uint8_t nonces[SAMPLE_Y_LANES][1 + SECRETSEEDBYTES + 1];
    const uint8_t *ptrs[SAMPLE_Y_LANES];
    unsigned j;

    for (j = 0; j < SAMPLE_Y_LANES; j++) {
        nonces[j][0] = DS_SAMPLE_Y;
        memcpy(nonces[j] + 1, seedY, SECRETSEEDBYTES);
        nonces[j][1 + SECRETSEEDBYTES] = (uint8_t)j;
        ptrs[j] = nonces[j];
    }
    xof256_avx512_init((xof_ctx_avx512 *)(void *)ys->nway_opaque, ptrs,
                       sizeof(nonces[0]));
    shuttle_zeroize(nonces, sizeof(nonces));
#    endif
    ys->pos = 0;
    ys->avail = 0;
    ys->err = 0;
    ys->hwm = 0;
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

static int sample_y_stream_ensure_hint(sample_y_stream *ys, size_t need,
                                       size_t min_future_bytes)
{
    if (ys->err != 0)
        return -1;
#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
    if (min_future_bytes < need)
        min_future_bytes = need;
    while (ys->avail < need) {
        uint8_t *dst;
#    if defined(SHA3_MODE)
        size_t nunits = 1;
        size_t covered;
        size_t used;
        if (ys->pos > 0 &&
            (ys->pos + ys->avail + (size_t)SAMPLE_Y_UNIT_BYTES >
                 sizeof(ys->buf) ||
             (ys->avail + (size_t)SAMPLE_Y_UNIT_BYTES < min_future_bytes &&
              ys->pos + ys->avail + 2u * (size_t)SAMPLE_Y_UNIT_BYTES >
                  sizeof(ys->buf)))) {
            if (ys->avail)
                memmove(ys->buf, ys->buf + ys->pos, ys->avail);
            ys->pos = 0;
        }
        covered = ys->avail + (size_t)SAMPLE_Y_UNIT_BYTES;
        used = ys->pos + covered;
        while (covered < min_future_bytes &&
               used + (size_t)SAMPLE_Y_UNIT_BYTES <= sizeof(ys->buf)) {
            nunits++;
            covered += (size_t)SAMPLE_Y_UNIT_BYTES;
            used += (size_t)SAMPLE_Y_UNIT_BYTES;
        }
        dst = ys->buf + ys->pos + ys->avail;
        {
            PROF_START(ts);
            if (nunits == 1u) {
#        if SHUTTLE_MODE == 128
                shake128x8_squeezeblock_contig(
                    dst, (keccakx8_state *)(void *)ys->nway_opaque);
#        else
                shake256x8_squeezeblock_contig(
                    dst, (keccakx8_state *)(void *)ys->nway_opaque);
#        endif
            } else {
#        if SHUTTLE_MODE == 128
                shake128x8_squeezeblocks_contig(
                    dst, nunits,
                    (keccakx8_state *)(void *)ys->nway_opaque);
#        else
                shake256x8_squeezeblocks_contig(
                    dst, nunits,
                    (keccakx8_state *)(void *)ys->nway_opaque);
#        endif
            }
            PROF_SQ(nunits * (size_t)SAMPLE_Y_UNIT_BYTES);
            PROF_STOP(PT_G_SHAKE, ts);
        }
        ys->avail += nunits * (size_t)SAMPLE_Y_UNIT_BYTES;
        if (ys->pos + ys->avail > ys->hwm)
            ys->hwm = ys->pos + ys->avail;
#    else
        if (ys->pos + ys->avail + (size_t)SAMPLE_Y_UNIT_BYTES >
            sizeof(ys->buf)) {
            if (ys->avail)
                memmove(ys->buf, ys->buf + ys->pos, ys->avail);
            ys->pos = 0;
        }
        dst = ys->buf + ys->pos + ys->avail;
        {
            PROF_START(ts);
            uint8_t *outp[SAMPLE_Y_LANES];
            unsigned j;
            for (j = 0; j < SAMPLE_Y_LANES; j++) {
                outp[j] =
                    dst + (size_t)j * (size_t)SAMPLE_Y_LANE_UNIT_BYTES;
            }
            int rc = xof256_avx512_squeeze(
                (xof_ctx_avx512 *)(void *)ys->nway_opaque, outp,
                SAMPLE_Y_LANE_UNIT_BYTES);
            PROF_SQ(SAMPLE_Y_UNIT_BYTES);
            PROF_STOP(PT_G_SHAKE, ts);
            if (rc != 0) {
                ys->err = -1;
                ys->hwm = sizeof(ys->buf);
                SAMPLE_Y_ZEROIZE(ys->buf, sizeof(ys->buf));
                return -1;
            }
        }
        ys->avail += SAMPLE_Y_UNIT_BYTES;
        if (ys->pos + ys->avail > ys->hwm)
            ys->hwm = ys->pos + ys->avail;
#    endif
    }
#else
    (void)min_future_bytes;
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

int sample_y_stream_ensure(sample_y_stream *ys, size_t need)
{
    return sample_y_stream_ensure_hint(ys, need, need);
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
#if defined(PROF_TIME) || defined(PROF_RAND) ||              \
    !(defined(USE_AVX512_SAMPLER) && defined(__AVX512F__) && \
      defined(__AVX512BW__) && defined(__AVX512VBMI2__) &&   \
      defined(__BMI2__) && defined(__POPCNT__))
    int32_t x[GAUSS_BATCH];
    uint8_t yv[GAUSS_BATCH];
    uint64_t thr[GAUSS_BATCH];
#endif

    if (total > (size_t)KVEC * (size_t)N)
        return 1;

    /* Each 128-byte mini-batch yields at most 32 coefficients, so at least
     * min(batch_cap, ceil(total / 32)) mini-batches are guaranteed to be
     * read before sample_y_stream_vec returns. */
    {
        size_t min_batches = (total + (size_t)(GAUSS_BATCH - 1)) >> 5;
        size_t init_min_bytes;
        if (min_batches > batch_cap)
            min_batches = batch_cap;
        init_min_bytes = sign_bytes + (size_t)SAMPLE_Y_POOL_BYTES +
                         min_batches * (size_t)SAMPLE_Y_BATCH_BYTES;
        if (sample_y_stream_ensure_hint(ys, sign_bytes, init_min_bytes) !=
            0) {
            SAMPLE_Y_ZEROIZE(dst, total * sizeof(int32_t));
            return -1;
        }
    }
    memcpy(signs, ys->buf + ys->pos, sign_bytes);
    memset(signs + sign_bytes, 0, sizeof(signs) - sign_bytes);
    PROF_USE(PU_SIGNS, sign_bytes);
    ys->pos += sign_bytes;
    ys->avail -= sign_bytes;

    if (sample_y_stream_ensure(ys, SAMPLE_Y_POOL_BYTES) != 0) {
        SAMPLE_Y_ZEROIZE(signs, sizeof(signs));
        SAMPLE_Y_ZEROIZE(dst, total * sizeof(int32_t));
        return -1;
    }
    gauss_pool_load(&pool, ys->buf + ys->pos);
    ys->pos += SAMPLE_Y_POOL_BYTES;
    ys->avail -= SAMPLE_Y_POOL_BYTES;

    while (coefcnt < total && batches < batch_cap) {
        size_t rem_batches =
            ((total - coefcnt) + (size_t)(GAUSS_BATCH - 1)) >> 5;
        if (rem_batches > batch_cap - batches)
            rem_batches = batch_cap - batches;
        if (sample_y_stream_ensure_hint(
                ys,
                (rem_batches >= 2u ? 2u : 1u) *
                    (size_t)SAMPLE_Y_BATCH_BYTES,
                rem_batches * (size_t)SAMPLE_Y_BATCH_BYTES) != 0) {
            SAMPLE_Y_ZEROIZE(signs, sizeof(signs));
#if defined(PROF_TIME) || defined(PROF_RAND) ||              \
    !(defined(USE_AVX512_SAMPLER) && defined(__AVX512F__) && \
      defined(__AVX512BW__) && defined(__AVX512VBMI2__) &&   \
      defined(__BMI2__) && defined(__POPCNT__))
            SAMPLE_Y_ZEROIZE(x, sizeof(x));
            SAMPLE_Y_ZEROIZE(yv, sizeof(yv));
            SAMPLE_Y_ZEROIZE(thr, sizeof(thr));
#endif
            SAMPLE_Y_ZEROIZE(&pool, sizeof(pool));
            SAMPLE_Y_ZEROIZE(dst, total * sizeof(int32_t));
            return -1;
        }

#if !(defined(PROF_TIME) || defined(PROF_RAND)) &&         \
    defined(USE_AVX512_SAMPLER) && defined(__AVX512F__) && \
    defined(__AVX512BW__) && defined(__AVX512VBMI2__) &&   \
    defined(__BMI2__) && defined(__POPCNT__)
        {
            size_t done = gauss_minibatch_run_avx512(
                dst, &coefcnt, total, ys->buf + ys->pos, ys->avail,
                batch_cap - batches, signs, &pool);
            ys->pos += done * (size_t)SAMPLE_Y_BATCH_BYTES;
            ys->avail -= done * (size_t)SAMPLE_Y_BATCH_BYTES;
            batches += done;
        }
#else
        {
            const uint8_t *batch = ys->buf + ys->pos;
            int consumed;
            {
                PROF_START(tb);
                sampler_sigma2(x, batch, &pool);
                PROF_STOP(PT_G_BASESAMP, tb);
                PROF_USE(PU_SIGMA_S, SAMPLE_Y_CDT_RAND_BYTES);
            }

            memcpy(yv, batch + SAMPLE_Y_CDT_RAND_BYTES,
                   SAMPLE_Y_Y_RAND_BYTES);
            PROF_USE(PU_Y, SAMPLE_Y_Y_RAND_BYTES);

            {
                PROF_START(te);
                sampler_thresh63_batch(thr, x, yv);
                PROF_STOP(PT_G_APPROXEXP, te);
            }

            {
                PROF_START(tf);
                consumed =
                    gauss_finalize_batch(dst, &coefcnt, total, x, yv, thr,
                                         batch + SAMPLE_Y_CDT_RAND_BYTES +
                                             SAMPLE_Y_Y_RAND_BYTES,
                                         signs, &pool);
                PROF_USE(PU_GTAIL, (size_t)consumed *
                                       (size_t)SAMPLE_Y_TAIL_FRESH_BYTES);
                (void)consumed;
                PROF_STOP(PT_G_FINAL, tf);
            }
            ys->pos += SAMPLE_Y_BATCH_BYTES;
            ys->avail -= SAMPLE_Y_BATCH_BYTES;
            batches++;
        }
#endif
    }

    exhausted = (int)((pool.exhausted != 0u) | (coefcnt < total));
    SAMPLE_Y_ZEROIZE(signs, sizeof(signs));
#if defined(PROF_TIME) || defined(PROF_RAND) ||              \
    !(defined(USE_AVX512_SAMPLER) && defined(__AVX512F__) && \
      defined(__AVX512BW__) && defined(__AVX512VBMI2__) &&   \
      defined(__BMI2__) && defined(__POPCNT__))
    SAMPLE_Y_ZEROIZE(x, sizeof(x));
    SAMPLE_Y_ZEROIZE(yv, sizeof(yv));
    SAMPLE_Y_ZEROIZE(thr, sizeof(thr));
#endif
    SAMPLE_Y_ZEROIZE(&pool, sizeof(pool));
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
#if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
    SAMPLE_Y_ZEROIZE(&ys, offsetof(sample_y_stream, buf) + ys.hwm);
#else
    SAMPLE_Y_ZEROIZE(&ys, sizeof(ys));
#endif
    return exhausted;
}
