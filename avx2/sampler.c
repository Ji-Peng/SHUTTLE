/*
 * sampler.c -- 96-bit reverse-CDT (RCDT) discrete-Gaussian base sampler
 *              (AVX2 FORK).
 *
 * =========================================================================
 *  What this is
 * =========================================================================
 * This is the AVX2 fork of ref/sampler.c.  It is BYTE-EXACT to the scalar
 * reference: the public `cdt_scan96` writes the IDENTICAL `batch` int32
 * magnitudes the scalar oracle writes for the same grouped PRNG buffer, so
 * `make check-kat` reproduces the EXACT ref NGCC/SHA3 hashes.  Only the
 * INSTRUCTION SELECTION inside the RCDT scan changes (an 8-way SIMD borrow
 * chain instead of a per-sample scalar loop); the consumed bytes, the
 * table, the borrow-fold arithmetic and the output values are all
 * unchanged.
 *
 * The scalar body below (`cdt_scan96_scalar`, `sampler_sigma2`,
 * `noise_magnitude_batch`, `gauss_finalize`) is copied VERBATIM from
 * ref/sampler.c (the KAT oracle).  Under -DUSE_AVX2_SAMPLER the public
 * entry point `cdt_scan96` dispatches the 16-sample-aligned bulk through
 * the AVX2 kernel `cdt_scan96_avx2` and finishes any `batch % 16`
 * remainder with the scalar loop (in practice GAUSS_BATCH == NOISE_BATCH
 * == 32, an exact 2x 16-sample tiling, so the scalar tail never runs for
 * the production mini-batches -- it exists only for
 * completeness/robustness).  When USE_AVX2_SAMPLER is NOT defined the file
 * is bit-for-bit the scalar ref.
 *
 * =========================================================================
 *  The AVX2 SIMD scan (cdt_scan96_avx2) -- why it is byte-exact
 * =========================================================================
 * The scan replaced is the per-sample scalar loop in cdt_scan96_scalar.
 * For each sample s the scalar code reads three 32-bit limbs at the
 * grouped byte offsets group*96 + lane*4 + {0,32,64} (group = s>>3, lane =
 * s&7) and counts z = #{ i : v <_u Z[i] } via the borrow-FOLD chain
 * b0=[v0<Z0], b1=[v1<Z1+b0], b2=[v2<Z2+b1].
 *
 * In the grouped layout the 8 lanes of one group hold their v0 limbs in
 * the contiguous 32 bytes at group*96+0, their v1 limbs at group*96+32 and
 * their v2 limbs at group*96+64.  So a single _mm256_loadu_si256 at
 * group*96+{0,32, 64} loads the 8 lanes' v0/v1/v2 in lane order 0..7 --
 * the SIMD lane l is exactly scalar sample group*8+l.  The kernel
 * processes TWO groups per call (stream a = group 2k, stream b = group
 * 2k+1 => 16 samples), running the two independent 8-lane borrow chains in
 * parallel to hide the per-entry latency.
 *
 * AVX2 has no unsigned 32-bit compare, so we flip to the signed domain
 * with K = CDT96_FLIP = 0x80000000 (x^K == x + 2^31 mod 2^32,
 * order-preserving): a <_u b  <=>  (a^K) <_s (b^K). To fold the incoming
 * borrow on a PRE-FLIPPED threshold we use the flip-commute lemma  (Z+b)^K
 * == (Z^K)+b (mod 2^32)  [both = Z+b+2^31], so the table is XOR-K'd once
 * (Zf below, on the stack per dispatch since cdt_scan96 takes an arbitrary
 * public table), v is XOR-K'd once on load, and the borrow folds into Zf
 * by _mm256_sub_epi32(Zf, b_vec) where b_vec is the {0,-1} vpcmpgtd mask.
 * This is byte-for-byte the validated kernel exercised by the
 * basesampler demo's avx2_count8 (4e6-case fuzz: 0 mismatches vs the
 * scalar eq|lt reference).
 * Under INV-NOMAX (mid/high limb != 0xFFFFFFFF) the threshold-side add
 * never wraps, so the fold is bit-exact to the textbook 96-bit compare and
 * hence to the scalar oracle (the table invariant).  The accumulate is
 * _mm256_sub_epi32(z, b_vec) (+= the {0,1} borrow), identical to the
 * scalar `z += b`.
 *
 * =========================================================================
 *  Constant-time
 * =========================================================================
 * The SIMD scan is data-oblivious by construction, exactly like the
 * scalar:
 *   - The outer loop count is batch/16 (public) and the inner loop count
 * is the PUBLIC table length `entries`; no early-out on v or z.
 *   - The body is pure SIMD arithmetic (vpxor / vpcmpgtd / vpsubd) on
 * whole registers -- no branch, no v-indexed memory access (the only loads
 * are the contiguous grouped rand buffer at a PUBLIC sequential offset and
 * the broadcast of the PUBLIC table limb), no v-dependent shift count, no
 *     gather/scatter, no division/modulo, no float.
 *   - The per-dispatch table flip writes a public table to a public stack
 *     buffer; INV-NOMAX is a public-table property checked offline.
 * The AVX2 path therefore has the SAME (data-independent) timing profile
 * as the scalar oracle; the only data-dependent timing that escapes is the
 * caller's BLISS/zero-fold accept COUNT (a public masking-sampler
 * property, whitelisted by the constant-time policy), which lives in
 * polyvec.c, not here.
 *
 * NB the scalar fallback path keeps the `volatile z` gather-barrier from
 * the reference (see the long comment below) so that even the `batch % 16`
 * tail (when present) is not auto-vectorized into a secret-index gather.
 */
#include "sampler.h"

#include "approx_exp.h"
#include "rcdt_tables.h" /* SHUTTLE_RCDT_Z, SHUTTLE_RCDT_NOISE_* (static const) */
#include "zeroize.h"

#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
#    include <immintrin.h>
#endif

/*
 * ===================== CT GATHER HARDENING (gather defense) =============
 *
 * (Verbatim from ref/sampler.c.)  The scalar scan below is a
 * data-independent linear sweep over the PUBLIC RCDT table length and the
 * SEQUENTIAL PRNG byte buffer.  It is source-level constant-time, but some
 * compilers AUTO-VECTORIZE the per-sample LE32 limb reads into a SIMD
 * GATHER over the (public, sequential) offsets.  The machine-code CT
 * scanner cannot prove the index is public and conservatively FLAGS any
 * gather/scatter in a secret-handling object.  We force the scalar scan to
 * stay scalar by carrying the per-sample accumulator in a `volatile`
 * int32_t (C99 6.7.3: each `z += b` is a real side-effecting memory op the
 * optimizer may not remove, reorder, or pack across lanes), so no compiler
 * emits a gather/scatter for it.  The arithmetic is unchanged, so the
 * result is bit-exact (KAT-neutral).  On the AVX2 path the explicit
 * intrinsics below already pin the instruction selection, so the volatile
 * barrier matters only for the (normally unused) scalar tail.
 */

/*
 * cdt_scan96_scalar -- scalar borrow-FOLD RCDT scan over a public table.
 * Reads the grouped 12-byte-per-sample layout (group*96 + lane*4 +
 * {0,32,64}; group = s>>3, lane = s&7) and writes `batch` int32 magnitudes
 * to `out` in sample order.  This is the BYTE-EXACT oracle the AVX2 kernel
 * reproduces. Only used on the non-AVX2 fallback build (the AVX2 dispatch
 * inlines its own scalar tail for the normally-absent batch % 16
 * remainder).
 */
#if !(defined(USE_AVX2_SAMPLER) && defined(__AVX2__))
static void cdt_scan96_scalar(int32_t *out, const uint8_t *rand,
                              const uint32_t Z[][3], int entries,
                              int batch)
{
    int s;
    for (s = 0; s < batch; s++) {
        int group = s >> 3;
        int lane = s & 7;
        int base = group * 96 + lane * 4;
        uint32_t v0 = load_le32(rand + base + 0);
        uint32_t v1 = load_le32(rand + base + 32);
        uint32_t v2 = load_le32(rand + base + 64);
        volatile int32_t z = 0; /* gather barrier */
        int i;
        for (i = 0; i < entries; i++) {
            uint32_t b = ct_lt_u32(v0, Z[i][0]); /* b0 = [v0 <_u Z0]     */
            b = ct_lt_u32(v1, Z[i][1] + b);      /* b1 = [v1 <_u Z1+b0]  */
            b = ct_lt_u32(v2, Z[i][2] + b);      /* b2 = [v2 <_u Z2+b1]  */
            z = z + (int32_t)b;                  /* unconditional += b   */
        }
        out[s] = z;
    }
}
#endif /* !(USE_AVX2_SAMPLER && __AVX2__) */

#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
/*
 * cdt_scan96_avx2 -- the 16-sample (two 8-lane streams a/b) AVX2
 * borrow-fold scan over a PRE-FLIPPED table Zf (Zf[i][j] = Z[i][j] ^
 * CDT96_FLIP).
 *
 * `rand` points at the start of two consecutive 96-byte groups (192
 * bytes): stream a limbs: rand+{0,32,64}      (group g,   8 lanes ->
 * out[0..7]) stream b limbs: rand+{96,128,160}   (group g+1, 8 lanes ->
 * out[8..15]) Byte-identical to two scalar groups; bit-identical to the
 * scalar borrow chain under INV-NOMAX (see the file header and
 * demo_basesampler.c).
 */
/* The borrow-fold core on PRE-FLIPPED limbs (v ^ CDT96_FLIP) of two 8-lane
 * streams a/b; writes 16 counts. */
static inline void cdt_core96_avx2(int32_t *out, __m256i v0a, __m256i v1a,
                                   __m256i v2a, __m256i v0b, __m256i v1b,
                                   __m256i v2b, const uint32_t (*Zf)[3],
                                   int entries)
{
    __m256i za = _mm256_setzero_si256();
    __m256i zb = _mm256_setzero_si256();
    int i;
    for (i = 0; i < entries; i++) {
        __m256i Z0 = _mm256_set1_epi32((int)Zf[i][0]);
        __m256i Z1 = _mm256_set1_epi32((int)Zf[i][1]);
        __m256i Z2 = _mm256_set1_epi32((int)Zf[i][2]);
        /* b = -borrow (the {0,-1} vpcmpgtd mask); fold by sub on Zf */
        __m256i ba = _mm256_cmpgt_epi32(Z0, v0a); /* -b0 */
        __m256i bb = _mm256_cmpgt_epi32(Z0, v0b);
        ba =
            _mm256_cmpgt_epi32(_mm256_sub_epi32(Z1, ba), v1a); /* Zf1+b0 */
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(Z1, bb), v1b);
        ba =
            _mm256_cmpgt_epi32(_mm256_sub_epi32(Z2, ba), v2a); /* Zf2+b1 */
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(Z2, bb), v2b);
        za = _mm256_sub_epi32(za, ba); /* += b2 */
        zb = _mm256_sub_epi32(zb, bb);
    }
    _mm256_storeu_si256((__m256i *)(out + 0), za);
    _mm256_storeu_si256((__m256i *)(out + 8), zb);
}

static void cdt_scan96_avx2(int32_t *out, const uint8_t *rand,
                            const uint32_t (*Zf)[3], int entries)
{
    const __m256i kflip = _mm256_set1_epi32((int)CDT96_FLIP);
    /* flip v once on load (the SAME grouped bytes the scalar reads) */
    __m256i v0a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 0)), kflip);
    __m256i v1a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 32)), kflip);
    __m256i v2a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 64)), kflip);
    __m256i v0b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 96)), kflip);
    __m256i v1b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 128)), kflip);
    __m256i v2b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 160)), kflip);
    cdt_core96_avx2(out, v0a, v1a, v2a, v0b, v1b, v2b, Zf, entries);
}

/* Max RCDT table length across the suite (RCDT_Z = 36 rows). */
#    define CDT96_MAX_ENTRIES 36
#endif /* USE_AVX2_SAMPLER && __AVX2__ */

/*
 * cdt_scan96 -- public dispatch.  Under -DUSE_AVX2_SAMPLER the 16-sample
 * aligned bulk runs the AVX2 kernel (with a per-dispatch pre-flipped copy
 * of the public table), and any `batch % 16` remainder finishes on the
 * scalar loop -- byte-exact to the scalar oracle for every byte consumed.
 * Without the macro this is the verbatim scalar reference.
 */
void cdt_scan96(int32_t *out, const uint8_t *rand, const uint32_t Z[][3],
                int entries, int batch)
{
#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
    uint32_t Zf[CDT96_MAX_ENTRIES][3];
    int bulk = batch & ~15; /* 16-sample-aligned bulk */
    int blk;
    int i;
    /* Pre-flip the public table once (Zf = Z ^ CDT96_FLIP per limb). */
    for (i = 0; i < entries; i++) {
        Zf[i][0] = Z[i][0] ^ CDT96_FLIP;
        Zf[i][1] = Z[i][1] ^ CDT96_FLIP;
        Zf[i][2] = Z[i][2] ^ CDT96_FLIP;
    }
    for (blk = 0; blk < bulk; blk += 16) {
        /* two 96-byte groups -> 16 samples; rand stride = 2*96 = 192. */
        cdt_scan96_avx2(out + blk, rand + (size_t)(blk >> 4) * 192,
                        (const uint32_t(*)[3])Zf, entries);
    }
    if (bulk < batch) {
        /* scalar tail for the (normally absent) batch % 16 remainder. */
        int s;
        for (s = bulk; s < batch; s++) {
            int group = s >> 3;
            int lane = s & 7;
            int base = group * 96 + lane * 4;
            uint32_t v0 = load_le32(rand + base + 0);
            uint32_t v1 = load_le32(rand + base + 32);
            uint32_t v2 = load_le32(rand + base + 64);
            volatile int32_t z = 0;
            for (i = 0; i < entries; i++) {
                uint32_t b = ct_lt_u32(v0, Z[i][0]);
                b = ct_lt_u32(v1, Z[i][1] + b);
                b = ct_lt_u32(v2, Z[i][2] + b);
                z = z + (int32_t)b;
            }
            out[s] = z;
        }
    }
#else
    cdt_scan96_scalar(out, rand, Z, entries, batch);
#endif
}

/* Keygen secret-noise magnitude scan (RCDT_NOISE_S / RCDT_NOISE_E),
 * NOISE_BATCH samples.  Returns RAW unsigned magnitudes; the caller
 * applies the sign and the 1/2 zero-fold rejection from the tail bytes. */
void noise_magnitude_batch(int32_t *m_out, const uint8_t *rand,
                           const uint32_t Z[][3], int entries)
{
    cdt_scan96(m_out, rand, Z, entries, NOISE_BATCH);
}

/* ===================================================================== *
 *  SampleY pool format (scalar fallback; matches ref/sampler.c)         *
 * ===================================================================== */
static int32_t cdt_count96(uint32_t v0, uint32_t v1, uint32_t v2,
                           const uint32_t Z[][3], int entries)
{
    volatile int32_t z = 0;
    int i;
    for (i = 0; i < entries; i++) {
        uint32_t b = ct_lt_u32(v0, Z[i][0]);
        b = ct_lt_u32(v1, Z[i][1] + b);
        b = ct_lt_u32(v2, Z[i][2] + b);
        z = z + (int32_t)b;
    }
    return z;
}

void gauss_pool_load(gauss_pool *p, const uint8_t *rand)
{
    const uint8_t *tp = rand + SAMPLE_Y_POOL_S_BYTES;
    int k;
    for (k = 0; k < SAMPLE_Y_POOL_S_WORDS; k++) {
        const uint8_t *sp = rand + SAMPLE_Y_POOL_S_WORD_BYTES * k;
        p->s_lo[k] = load_le32(sp);
        p->s_mid[k] = load_le32(sp + 4);
        p->s_hi[k] = (uint32_t)sp[8];
    }
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++) {
        const uint8_t *wp = tp + SAMPLE_Y_POOL_T_WORD_BYTES * k;
        p->t[k] =
            (uint64_t)load_le32(wp) | ((uint64_t)load_le16(wp + 4) << 32);
    }
    p->cnt_s = 0;
    p->cnt_t = 0;
    p->exhausted = 0;
    gauss_pool_prepare(p);
}

void sampler_sigma2(int32_t *x_out, const uint8_t *cdt_rand,
                    gauss_pool *pool)
{
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        uint32_t f = load_le24(cdt_rand + SAMPLE_Y_CDT_FRESH_BYTES * j);
        uint32_t amb =
            cdt_top24_ambiguous(f, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
        uint32_t idx = pool_take(&pool->cnt_s, &pool->exhausted, amb,
                                 SAMPLE_Y_POOL_S_WORDS);
        uint32_t v0 =
            pool_select_u32(pool->s_lo, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v1 =
            pool_select_u32(pool->s_mid, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v2 =
            pool_select_u32(pool->s_hi, SAMPLE_Y_POOL_S_WORDS, idx) |
            (f << 8);
        x_out[j] = cdt_count96(v0, v1, v2, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
    }
}

void sampler_thresh63_batch(uint64_t *thr, const int32_t *x,
                            const uint8_t *y)
{
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        thr[j] = shuttle_exp63_thr((uint32_t)x[j], (uint32_t)y[j]);
    }
}

int gauss_finalize(int32_t *out, uint32_t x, uint32_t y, uint64_t thr63,
                   uint32_t w16, uint64_t tail_lo, uint32_t sign_bit)
{
    const uint64_t tmask = (UINT64_C(1) << SAMPLE_Y_TAIL_POOL_BITS) - 1u;
    int32_t cand = (int32_t)((x << 8) | (y & 0xFFu));
    uint32_t fold = w16 & 1u;
    uint64_t u_h = (uint64_t)((w16 >> 1) & 0x7FFFu);
    uint64_t u = (u_h << SAMPLE_Y_TAIL_POOL_BITS) | (tail_lo & tmask);
    uint32_t accept = ct_lt_u64(u, thr63); /* ct: no branch */
    uint32_t z0 = ct_is_zero_u32((uint32_t)cand);
    uint32_t keep = accept & (1u ^ (z0 & fold));      /* ct: no branch */
    *out = ct_select_i32(sign_bit & 1u, -cand, cand); /* ct: no branch */
    return (int)keep;
}

int gauss_finalize_batch(int32_t *r, size_t *coefcnt, size_t len,
                         const int32_t *x, const uint8_t *y,
                         const uint64_t *thr, const uint8_t *rej,
                         const uint8_t *signs, gauss_pool *pool)
{
    int j;
    if (*coefcnt >= len) {
        return 0;
    }
    for (j = 0; j < GAUSS_BATCH && *coefcnt < len; j++) {
        uint32_t w16 =
            load_le16(rej + (size_t)SAMPLE_Y_TAIL_FRESH_BYTES * (size_t)j);
        uint32_t amb = tail_ambiguous(w16, thr[j]);
        uint32_t idx = pool_take(&pool->cnt_t, &pool->exhausted, amb,
                                 SAMPLE_Y_POOL_T_WORDS);
        uint64_t tail_lo =
            pool_select_u64(pool->t, SAMPLE_Y_POOL_T_WORDS, idx);
        uint32_t sgn =
            (uint32_t)(signs[*coefcnt >> 3] >> (*coefcnt & 7u)) & 1u;
        int32_t val;
        int keep = gauss_finalize(&val, (uint32_t)x[j], (uint32_t)y[j],
                                  thr[j], w16, tail_lo, sgn);
        if (keep) {
            r[(*coefcnt)++] = val;
        }
    }
    return j;
}
