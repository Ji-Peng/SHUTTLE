/*
 * sampler.c -- 96-bit reverse-CDT (RCDT) discrete-Gaussian base sampler
 *              (AVX-512 FORK).
 *
 * =========================================================================
 *  What this is
 * =========================================================================
 * This is the AVX-512 fork of ref/sampler.c.  It is BYTE-EXACT to the
 * scalar reference: the public `cdt_scan96` writes the IDENTICAL `batch`
 * int32 magnitudes the scalar oracle writes for the same grouped PRNG
 * buffer, so `make check-kat` reproduces the EXACT ref NGCC/SHA3 hashes.
 * Only the INSTRUCTION SELECTION inside the RCDT scan changes (a 16-way
 * SIMD borrow chain instead of a per-sample scalar loop); the consumed
 * bytes, the table, the borrow-fold arithmetic and the output values are
 * all unchanged.
 *
 * The scalar body below (`cdt_scan96_scalar`, `sampler_sigma2`,
 * `noise_magnitude_batch`, `gauss_finalize`) is copied VERBATIM from
 * ref/sampler.c (the KAT oracle).  Under -DUSE_AVX512_SAMPLER the public
 * entry point `cdt_scan96` dispatches the 16-sample-aligned bulk through
 * the AVX-512 kernel `cdt_scan96_avx512` and finishes any `batch % 16`
 * remainder with the scalar loop (in practice GAUSS_BATCH == NOISE_BATCH
 * == 32, an exact 2x 16-sample tiling, so the scalar tail never runs for
 * the production mini-batches -- it exists only for
 * completeness/robustness).  When USE_AVX512_SAMPLER is NOT defined the
 * file is bit-for-bit the scalar ref.
 *
 * =========================================================================
 *  The AVX-512 SIMD scan (cdt_scan96_avx512) -- why it is byte-exact
 * =========================================================================
 * The scan replaced is the per-sample scalar loop in cdt_scan96_scalar.
 * For each sample s the scalar code reads three 32-bit limbs at the
 * grouped byte offsets group*96 + lane*4 + {0,32,64} (group = s>>3, lane =
 * s&7) and counts z = #{ i : v <_u Z[i] } via the borrow-FOLD chain
 * b0=[v0<Z0], b1=[v1<Z1+b0], b2=[v2<Z2+b1].
 *
 * In the grouped layout the 8 lanes of one group hold their v0 limbs in
 * the contiguous 32 bytes at group*96+0, their v1 limbs at group*96+32 and
 * their v2 limbs at group*96+64.  TWO consecutive groups (192 bytes) thus
 * hold their 16 v0 limbs at bytes {0..31, 96..127}, etc.  The AVX-512
 * kernel processes those 16 lanes per call by loading the two 32-byte v0
 * halves into one 64-byte __m512i (the SIMD lane l = scalar sample
 * 2*group*8 + l for l<8, and (2*group+1)*8 + (l-8) for l>=8), running ONE
 * 16-lane borrow chain.  This is exactly the validated kernel
 * `avx512_count16` exercised by the basesampler demo (5e5-case
 * fuzz with eq/0xFFFFFFFF corners: 0 mismatches vs the scalar eq|lt
 * reference; the mask31-drop variant).
 *
 * Unlike AVX2 (which has no unsigned 32-bit compare and must flip to the
 * signed domain), AVX-512 has a NATIVE unsigned compare `vpcmpltud`
 * (_mm512_cmplt_epu32_mask).  So NO flip is needed: the table Z is loaded
 * UNFLIPPED, v is loaded UNFLIPPED, and the borrow is folded into the
 * threshold limb as a MASKED +1 via _mm512_mask_add_epi32(Zi, m, Zi, 1).
 * Under INV-NOMAX (mid/high limbs Z1,Z2 != 0xFFFFFFFF) the masked +1 never
 * wraps, so b1=[v1<_u Z1+b0], b2=[v2<_u Z2+b1] are bit-exact to the
 * textbook 96-bit unsigned compare and hence to the scalar oracle (the
 * table invariant).
 * The accumulate is _mm512_mask_add_epi32(z, m, z, 1) (+= the {0,1}
 * borrow), identical to the scalar `z += b`.
 *
 * =========================================================================
 *  Constant-time
 * =========================================================================
 * The SIMD scan is data-oblivious by construction, exactly like the
 * scalar:
 *   - The outer loop count is batch/16 (public) and the inner loop count
 * is the PUBLIC table length `entries`; no early-out on v or z.
 *   - The body is pure SIMD arithmetic (vpcmpltud / vpaddd under a mask)
 * on whole registers -- no branch, no v-indexed memory access (the only
 * loads are the contiguous grouped rand buffer at a PUBLIC sequential
 * offset and the broadcast of the PUBLIC table limb), no v-dependent shift
 * count, no gather/scatter, no division/modulo, no float.  The {0,1} mask
 * is the compare result, not a secret index. The AVX-512 path therefore
 * has the SAME (data-independent) timing profile as the scalar oracle; the
 * only data-dependent timing that escapes is the caller's BLISS/zero-fold
 * accept COUNT (a public masking-sampler property, whitelisted by the
 * constant-time policy), which lives in polyvec.c, not here.
 *
 * NB the scalar fallback path keeps the `volatile z` gather-barrier from
 * the reference (see the long comment below) so that even the `batch % 16`
 * tail (when present) is not auto-vectorized into a secret-index gather.
 */
#include "sampler.h"

#include "approx_exp.h"
#include "rcdt_tables.h" /* SHUTTLE_RCDT_Z, SHUTTLE_RCDT_NOISE_* (static const) */
#include "zeroize.h"

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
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
 * result is bit-exact (KAT-neutral).  On the AVX-512 path the explicit
 * intrinsics below already pin the instruction selection, so the volatile
 * barrier matters only for the (normally unused) scalar tail.
 */

/*
 * cdt_scan96_scalar -- scalar borrow-FOLD RCDT scan over a public table.
 * Reads the grouped 12-byte-per-sample layout (group*96 + lane*4 +
 * {0,32,64}; group = s>>3, lane = s&7) and writes `batch` int32 magnitudes
 * to `out` in sample order.  This is the BYTE-EXACT oracle the AVX-512
 * kernel reproduces. Only used on the non-AVX-512 fallback build (the
 * AVX-512 dispatch inlines its own scalar tail for the normally-absent
 * batch % 16 remainder).
 */
#if !(defined(USE_AVX512_SAMPLER) && defined(__AVX512F__))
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
#endif /* !(USE_AVX512_SAMPLER && __AVX512F__) */

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
/*
 * cdt_scan96_avx512 -- the 16-sample (two grouped 8-lane half-blocks)
 * AVX-512 borrow-fold scan over the UNFLIPPED public table Z (no flip;
 * AVX-512 has a native unsigned compare).
 *
 * `rand` points at the start of two consecutive 96-byte groups (192
 * bytes): group g   limbs: rand+{0,32,64}        8 lanes -> out[0..7]
 *   group g+1 limbs: rand+{96,128,160}     8 lanes -> out[8..15]
 * The two 32-byte v-limb halves of a given limb index are gathered into
 * one 64-byte __m512i with a 256-bit insert, so SIMD lane l (0..15) is
 * exactly scalar sample (group g, lane l) for l<8 and (group g+1, lane
 * l-8) for l>=8 -- byte-identical to two scalar groups.  Bit-identical to
 * the scalar borrow chain under INV-NOMAX (see the file header and
 * demo_basesampler.c
 * ::avx512_count16).
 */
/* The borrow-fold core on 16 lanes of limbs v0/v1/v2; writes 16 counts. */
static inline void cdt_core96_avx512(int32_t *out, __m512i v0, __m512i v1,
                                     __m512i v2, const uint32_t (*Z)[3],
                                     int entries)
{
    __m512i z = _mm512_setzero_si512();
    const __m512i one = _mm512_set1_epi32(1);
    int i;
    for (i = 0; i < entries; i++) {
        __m512i Z0 = _mm512_set1_epi32((int)Z[i][0]);
        __m512i Z1 = _mm512_set1_epi32((int)Z[i][1]);
        __m512i Z2 = _mm512_set1_epi32((int)Z[i][2]);
        /* native unsigned compare; fold borrow as a masked +1 on Z (exact
         * while mid/high limbs <= 0xFFFFFFFE, the INV-NOMAX table
         * invariant) */
        __mmask16 m =
            _mm512_cmplt_epu32_mask(v0, Z0); /* b0 = [v0 <_u Z0]   */
        m = _mm512_cmplt_epu32_mask(
            v1,
            _mm512_mask_add_epi32(Z1, m, Z1, one)); /* b1=[v1<_u Z1+b0]  */
        m = _mm512_cmplt_epu32_mask(
            v2,
            _mm512_mask_add_epi32(Z2, m, Z2, one)); /* b2=[v2<_u Z2+b1]  */
        z = _mm512_mask_add_epi32(z, m, z, one);    /* += b2             */
    }
    _mm512_storeu_si512((__m512i *)out, z);
}

static void cdt_scan96_avx512(int32_t *out, const uint8_t *rand,
                              const uint32_t (*Z)[3], int entries)
{
    /* Load the 16 lanes of each limb: low half from group g (32 bytes),
     * high half from group g+1 (32 bytes).  The two halves are the SAME
     * grouped bytes the scalar reads, just packed into one ZMM. */
    __m512i v0 = _mm512_inserti64x4(
        _mm512_castsi256_si512(
            _mm256_loadu_si256((const __m256i *)(rand + 0))),
        _mm256_loadu_si256((const __m256i *)(rand + 96)), 1);
    __m512i v1 = _mm512_inserti64x4(
        _mm512_castsi256_si512(
            _mm256_loadu_si256((const __m256i *)(rand + 32))),
        _mm256_loadu_si256((const __m256i *)(rand + 128)), 1);
    __m512i v2 = _mm512_inserti64x4(
        _mm512_castsi256_si512(
            _mm256_loadu_si256((const __m256i *)(rand + 64))),
        _mm256_loadu_si256((const __m256i *)(rand + 160)), 1);
    /* lanes 0..7 -> out[0..7] (group g), lanes 8..15 -> out[8..15] (g+1)
     */
    cdt_core96_avx512(out, v0, v1, v2, Z, entries);
}

/* Max RCDT table length across the suite (RCDT_Z = 36 rows). */
#    define CDT96_MAX_ENTRIES 36
#endif /* USE_AVX512_SAMPLER && __AVX512F__ */

/*
 * cdt_scan96 -- public dispatch.  Under -DUSE_AVX512_SAMPLER the 16-sample
 * aligned bulk runs the AVX-512 kernel, and any `batch % 16` remainder
 * finishes on the scalar loop -- byte-exact to the scalar oracle for every
 * byte consumed.  Without the macro this is the verbatim scalar reference.
 */
void cdt_scan96(int32_t *out, const uint8_t *rand, const uint32_t Z[][3],
                int entries, int batch)
{
#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
    int bulk = batch & ~15; /* 16-sample-aligned bulk */
    int blk;
    int i;
    for (blk = 0; blk < bulk; blk += 16) {
        /* two 96-byte groups -> 16 samples; rand stride = 2*96 = 192. */
        cdt_scan96_avx512(out + blk, rand + (size_t)(blk >> 4) * 192,
                          (const uint32_t(*)[3])Z, entries);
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
