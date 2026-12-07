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
/* GCC 13.3 (not 13.4, not 11) miscompiles this file at -O3 when its SLP
 * vectorizer rewrites the scalar glue around the SampleY intrinsics
 * kernels: the KAT diverges under -mtune=icelake-server.  The kernels are
 * written with intrinsics, so disabling SLP here costs nothing measurable.
 */
#if defined(__GNUC__) && !defined(__clang__)
#    pragma GCC optimize("no-tree-slp-vectorize")
#endif

#include "sampler.h"

#include "approx_exp.h"
#include "rcdt_tables.h" /* SHUTTLE_RCDT_Z, SHUTTLE_RCDT_NOISE_* (static const) */
#include "zeroize.h"

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
#    include <immintrin.h>
#endif

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__) && \
    defined(__AVX512BW__) && defined(__AVX512VBMI2__) &&   \
    defined(__BMI2__) && defined(__POPCNT__)
#    define SHUTTLE_SAMPLER_Y_AVX512 1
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
 *  SampleY pool format (AVX-512 prescan/resolve + scalar fallback)       *
 * ===================================================================== */
#if !defined(SHUTTLE_SAMPLER_Y_AVX512)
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
#else
/* Top 16 bits (Z[i][2] >> 16) of SHUTTLE_RCDT_Z[0..13]: rows 0..13 hold
 * the 14 strictly decreasing nonzero top16 values, and rows 14..35 all
 * have top16 == 0.  Padding slots 14..15 with 0 fits the entire 15-node
 * search tree in one ZMM for a 3-vpermd binary search + single vpermd
 * equality test. */
#    define RCDT_Z_NONZERO_TOP 14
#    define RCDT_Z_TOP7 0x046EU
#    define RCDT_Z_CB_OVF                                 \
        (((1u << RCDT_Z_NONZERO_TOP) - 1u) |              \
         ((uint32_t)(RCDT_Z_ENTRIES - RCDT_Z_NONZERO_TOP) \
          << RCDT_Z_NONZERO_TOP))
static const uint32_t RCDT_Z_TOP_LM[16] __attribute__((aligned(64))) = {
    0xC799U, 0x91D9U, 0x6354U, 0x3EC3U, 0x24A7U, 0x13BAU,
    0x09C3U, 0x046EU, 0x01D7U, 0x00B3U, 0x003EU, 0x0013U,
    0x0005U, 0x0001U, 0x0000U, 0x0000U};

/* Precompute per-pool-word CDT tie corrections across all
 * SAMPLE_Y_POOL_S_WORDS 80-bit pool words in 16-lane ZMM blocks, padding
 * slots SAMPLE_Y_POOL_S_WORDS..SAMPLE_Y_POOL_S_STRIDE-1 with
 * RCDT_Z_CB_OVF: bits 0..13 of cb[k] hold [pool_word_k <_u Z_low80[i]] for
 * rows 0..13, and bits 14..18 hold the borrow sum over the 22 zero-top16
 * rows 14..35 (shifted to match c == 14 when f == 0). */
static inline void gauss_pool_prepare_avx512(gauss_pool *p)
{
    const __m512i one = _mm512_set1_epi32(1);
    int blk, i, k;

    for (blk = 0; blk < SAMPLE_Y_POOL_S_STRIDE; blk += 16) {
        const __m512i slo =
            _mm512_loadu_si512((const void *)(p->s_lo + blk));
        const __m512i smid =
            _mm512_loadu_si512((const void *)(p->s_mid + blk));
        const __m512i shi =
            _mm512_loadu_si512((const void *)(p->s_hi + blk));
        __m512i cb = _mm512_setzero_si512();
        __m512i ctc = _mm512_setzero_si512();

        for (i = 0; i < RCDT_Z_NONZERO_TOP; i++) {
            __m512i z0 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][0]);
            __m512i z1 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][1]);
            __m512i z2 =
                _mm512_set1_epi32((int)(SHUTTLE_RCDT_Z[i][2] & 0xFFFFu));
            __mmask16 m = _mm512_cmplt_epu32_mask(slo, z0);
            m = _mm512_cmplt_epu32_mask(
                smid, _mm512_mask_add_epi32(z1, m, z1, one));
            m = _mm512_cmplt_epu32_mask(
                shi, _mm512_mask_add_epi32(z2, m, z2, one));
            cb = _mm512_mask_or_epi32(cb, m, cb,
                                      _mm512_set1_epi32((int)(1u << i)));
        }
        for (i = RCDT_Z_NONZERO_TOP; i < RCDT_Z_ENTRIES; i++) {
            __m512i z0 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][0]);
            __m512i z1 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][1]);
            __m512i z2 =
                _mm512_set1_epi32((int)(SHUTTLE_RCDT_Z[i][2] & 0xFFFFu));
            __mmask16 m = _mm512_cmplt_epu32_mask(slo, z0);
            m = _mm512_cmplt_epu32_mask(
                smid, _mm512_mask_add_epi32(z1, m, z1, one));
            m = _mm512_cmplt_epu32_mask(
                shi, _mm512_mask_add_epi32(z2, m, z2, one));
            ctc = _mm512_mask_add_epi32(ctc, m, ctc, one);
        }
        _mm512_storeu_si512(
            (void *)(p->cb + blk),
            _mm512_or_si512(cb,
                            _mm512_slli_epi32(ctc, RCDT_Z_NONZERO_TOP)));
    }
    for (k = SAMPLE_Y_POOL_S_WORDS; k < SAMPLE_Y_POOL_S_STRIDE; k++) {
        p->cb[k] = RCDT_Z_CB_OVF;
    }
}

static inline void unpack32_le16(const uint8_t *cdt_rand, __m512i *fa,
                                 __m512i *fb)
{
    *fa = _mm512_cvtepu16_epi32(
        _mm256_loadu_si256((const __m256i_u *)(cdt_rand + 0)));
    *fb = _mm512_cvtepu16_epi32(
        _mm256_loadu_si256((const __m256i_u *)(cdt_rand + 32)));
}

static inline __mmask16 prescan16_z(__m512i f, __m512i top, __m512i *cnt,
                                    __mmask16 *fz)
{
    const __m512i one = _mm512_set1_epi32(1);
    const __m512i t7 = _mm512_set1_epi32((int)RCDT_Z_TOP7);
    __m512i c = _mm512_maskz_mov_epi32(_mm512_cmplt_epu32_mask(f, t7),
                                       _mm512_set1_epi32(8));
    __m512i zt;

    zt = _mm512_permutexvar_epi32(
        _mm512_add_epi32(c, _mm512_set1_epi32(3)), top);
    c = _mm512_mask_add_epi32(c, _mm512_cmplt_epu32_mask(f, zt), c,
                              _mm512_set1_epi32(4));

    zt = _mm512_permutexvar_epi32(_mm512_add_epi32(c, one), top);
    c = _mm512_mask_add_epi32(c, _mm512_cmplt_epu32_mask(f, zt), c,
                              _mm512_set1_epi32(2));

    zt = _mm512_permutexvar_epi32(c, top);
    c = _mm512_mask_add_epi32(c, _mm512_cmplt_epu32_mask(f, zt), c, one);

    *fz = _mm512_testn_epi32_mask(f, f);
    *cnt = c;
    return _mm512_cmpeq_epi32_mask(f, _mm512_permutexvar_epi32(c, top));
}

static inline __m512i resolve16_z(__m512i c, __mmask16 amb, __mmask16 fz,
                                  __m512i idx, __m512i cb0, __m512i cb1,
                                  __m512i cb2)
{
    const __m512i one = _mm512_set1_epi32(1);
    __m512i idxc = _mm512_min_epu32(
        idx, _mm512_set1_epi32(SAMPLE_Y_POOL_S_STRIDE - 1));
    __m512i s01 = _mm512_permutex2var_epi32(cb0, idxc, cb1);
    __m512i sel = _mm512_mask_permutexvar_epi32(
        s01, _mm512_test_epi32_mask(idxc, _mm512_set1_epi32(32)), idxc,
        cb2);
    __m512i sh = _mm512_srlv_epi32(sel, c);
    __m512i corr = _mm512_mask_and_epi32(sh, (__mmask16)~fz, sh, one);
    return _mm512_mask_add_epi32(c, amb, c, corr);
}

static inline void sampler_sigma2_avx512(int32_t *x_out,
                                         const uint8_t *cdt_rand,
                                         gauss_pool *pool)
{
    const __m512i top = _mm512_load_si512((const void *)RCDT_Z_TOP_LM);
    const __m512i cb0 = _mm512_loadu_si512((const void *)(pool->cb + 0));
    const __m512i cb1 = _mm512_loadu_si512((const void *)(pool->cb + 16));
    const __m512i cb2 = _mm512_loadu_si512((const void *)(pool->cb + 32));
    const __m512i iota16 = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9,
                                             10, 11, 12, 13, 14, 15);
    const __m512i vws = _mm512_set1_epi32(SAMPLE_Y_POOL_S_WORDS);
    __m512i fa, fb, ca, cb, ida, idb;
    __mmask16 fza, fzb, amba, ambb, exa, exb;
    uint32_t cnt_a = pool->cnt_s, cnt_b;

    unpack32_le16(cdt_rand, &fa, &fb);
    amba = prescan16_z(fa, top, &ca, &fza);
    ambb = prescan16_z(fb, top, &cb, &fzb);
    cnt_b = cnt_a + (uint32_t)_mm_popcnt_u32((uint32_t)amba);
    ida = _mm512_maskz_expand_epi32(
        amba, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_a), iota16));
    idb = _mm512_maskz_expand_epi32(
        ambb, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_b), iota16));
    exa = _mm512_mask_cmpge_epu32_mask(amba, ida, vws);
    exb = _mm512_mask_cmpge_epu32_mask(ambb, idb, vws);
    _mm512_storeu_si512((void *)(x_out + 0),
                        resolve16_z(ca, amba, fza, ida, cb0, cb1, cb2));
    _mm512_storeu_si512((void *)(x_out + 16),
                        resolve16_z(cb, ambb, fzb, idb, cb0, cb1, cb2));
    pool->cnt_s = cnt_b + (uint32_t)_mm_popcnt_u32((uint32_t)ambb);
    pool->exhausted |=
        1u ^ ct_is_zero_u32((uint32_t)exa |
                            ((uint32_t)exb << 16)); /* ct: no branch */
}
#endif

void gauss_pool_load(gauss_pool *p, const uint8_t *rand)
{
    const uint8_t *tp = rand + SAMPLE_Y_POOL_S_BYTES;
    const uint8_t *fp = tp + SAMPLE_Y_POOL_T_BYTES;
    int k;
    for (k = 0; k < SAMPLE_Y_POOL_S_WORDS; k++) {
        const uint8_t *sp = rand + SAMPLE_Y_POOL_S_WORD_BYTES * k;
        p->s_lo[k] = load_le32(sp);
        p->s_mid[k] = load_le32(sp + 4);
        p->s_hi[k] = load_le16(sp + 8);
    }
    for (; k < SAMPLE_Y_POOL_S_STRIDE; k++) {
        p->s_lo[k] = 0;
        p->s_mid[k] = 0;
        p->s_hi[k] = 0;
    }
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++) {
        const uint8_t *wp = tp + SAMPLE_Y_POOL_T_WORD_BYTES * k;
        uint32_t lo = load_le32(wp);
        uint32_t hi = load_le24(wp + 4) & 0x7FFFFFu;
        p->t[k] = (uint64_t)lo | ((uint64_t)hi << 32);
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
        p->t_lo[k] = lo;
        p->t_hi[k] = hi;
#endif
    }
    for (; k < SAMPLE_Y_POOL_T_ALLOC; k++) {
        p->t[k] = 0;
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
        p->t_lo[k] = 0;
        p->t_hi[k] = 0;
#endif
    }
    for (k = 0; k < SAMPLE_Y_POOL_F_WORDS; k++) {
        p->f[k] = load_le64(fp + SAMPLE_Y_POOL_F_WORD_BYTES * k);
    }
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
    for (k = 0; k < 2 * SAMPLE_Y_POOL_F_WORDS; k++) {
        p->fw32[k] = load_le32(fp + 4 * k);
    }
    for (; k < 8; k++) {
        p->fw32[k] = 0;
    }
#endif
    p->cnt_s = 0;
    p->cnt_t = 0;
    p->cnt_f = 0;
    p->exhausted = 0;
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
    gauss_pool_prepare_avx512(p);
#else
    gauss_pool_prepare(p);
#endif
}

void gauss_pool_prepare(gauss_pool *p)
{
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
    int k;
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++) {
        uint64_t tw = p->t[k] & ((UINT64_C(1) << 55) - 1u);
        p->t_lo[k] = (uint32_t)tw;
        p->t_hi[k] = (uint32_t)(tw >> 32);
    }
    for (; k < SAMPLE_Y_POOL_T_ALLOC; k++) {
        p->t_lo[k] = 0;
        p->t_hi[k] = 0;
    }
    for (k = 0; k < SAMPLE_Y_POOL_F_WORDS; k++) {
        p->fw32[2 * k] = (uint32_t)p->f[k];
        p->fw32[2 * k + 1] = (uint32_t)(p->f[k] >> 32);
    }
    for (k = 2 * SAMPLE_Y_POOL_F_WORDS; k < 8; k++)
        p->fw32[k] = 0;
    gauss_pool_prepare_avx512(p);
#else
    (void)p;
#endif
}

void sampler_sigma2(int32_t *x_out, const uint8_t *cdt_rand,
                    gauss_pool *pool)
{
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
    sampler_sigma2_avx512(x_out, cdt_rand, pool);
#else
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        uint32_t f = load_le16(cdt_rand + SAMPLE_Y_CDT_FRESH_BYTES * j);
        uint32_t amb =
            cdt_top16_ambiguous(f, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
        uint32_t idx = pool_take(&pool->cnt_s, &pool->exhausted, amb,
                                 SAMPLE_Y_POOL_S_WORDS);
        uint32_t v0 =
            pool_select_u32(pool->s_lo, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v1 =
            pool_select_u32(pool->s_mid, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v2 =
            pool_select_u32(pool->s_hi, SAMPLE_Y_POOL_S_WORDS, idx) |
            (f << 16);
        x_out[j] = cdt_count96(v0, v1, v2, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
    }
#endif
}

#if defined(SHUTTLE_SAMPLER_Y_AVX512)
/* ===================================================================== *
 *  AVX-512 Q63 exp63 threshold + 32-wide Bernoulli finalize             *
 * ===================================================================== *
 * Bit-identical to shuttle_exp63_thr and the scalar gauss_finalize_batch
 * loop.  Secret-derived indices feed only register permutes (vpermt2q) and
 * variable shifts (vpsrlvq); the lone branch in finalize tests naccept <
 * need (the public rejection progress count). */

#    define EXP63_VEC_NV 4
/* Direct cell-index multiplier: over all 37 x 256 = 9472 reachable (x, y)
 * pairs (0 <= x <= 36, 0 <= y <= 255, num = y*(y + 512*x) < 2^23),
 * ((num * EXP63_M_MUL + EXP63_M_BIAS) >> 40) + 15 equals the reference
 * (((a60 >> 32) * (RCP >> 32) + 2^53 - 1) >> 53) + 15 with 0 mismatches,
 * decoupling m from a60 on the critical path. */
#    define EXP63_M_MUL UINT64_C(0x11C7ECD)
#    define EXP63_M_BIAS ((UINT64_C(1) << 40) - 1u)

static inline __m512i exp63_srl32_x8(__m512i v)
{
    return _mm512_maskz_shuffle_epi32(0x5555, v, _MM_PERM_DDBB);
}

static inline __m512i exp63_hi32_x8(__m512i v)
{
    return _mm512_shuffle_epi32(v, _MM_PERM_DDBB);
}

static inline __m512i exp63_add_u64_bcst(__m512i a, const uint64_t *cp)
{
    __asm__("vpaddq %1%{1to8%}, %0, %0" : "+v"(a) : "m"(*cp));
    return a;
}

static inline __m512i exp63_mul_u32_bcst(__m512i a, const uint64_t *cp)
{
    __asm__("vpmuludq %1%{1to8%}, %0, %0" : "+v"(a) : "m"(*cp));
    return a;
}

static inline __m512i exp63_and_u64_bcst(__m512i a, const uint64_t *cp)
{
    __asm__("vpandq %1%{1to8%}, %0, %0" : "+v"(a) : "m"(*cp));
    return a;
}

enum {
    EXP63_K_ILO = 0,
    EXP63_K_IHI = 1,
    EXP63_K_MMUL = 2,
    EXP63_K_MBIAS = 3,
    EXP63_K_C15 = 4,
    EXP63_K_LBL = 5,
    EXP63_K_LBH = 6,
    EXP63_K_NOT15 = 7,
    EXP63_K_C6LO = 8,
    EXP63_K_C6HI = 9
};

static const uint64_t EXP63_K64[10] = {
    SHUTTLE_EXP63_I80 & UINT64_C(0xFFFFFFFF),
    SHUTTLE_EXP63_I80 >> 32,
    EXP63_M_MUL,
    EXP63_M_BIAS,
    (uint64_t)(SHUTTLE_EXP63_B - 1),
    SHUTTLE_EXP63_LB &UINT64_C(0xFFFFFFFF),
    SHUTTLE_EXP63_LB >> 32,
    UINT64_C(0xFFFFFFFFFFFFFFF0),
    UINT64_C(0x22672701),
    UINT64_C(0x0059120C),
};

static inline __m512i exp63_init_p_x8(__m512i xr, __m512i xrh)
{
    __m512i hh = exp63_mul_u32_bcst(xrh, &EXP63_K64[EXP63_K_C6HI]);
    __m512i hl = exp63_mul_u32_bcst(xr, &EXP63_K64[EXP63_K_C6HI]);
    __m512i lh = exp63_mul_u32_bcst(xrh, &EXP63_K64[EXP63_K_C6LO]);
    __m512i s0 = _mm512_add_epi64(hh, exp63_srl32_x8(lh));
    __m512i s1 =
        exp63_add_u64_bcst(_mm512_srli_epi64(hl, 32),
                           &SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE - 1]);
    return _mm512_add_epi64(s0, s1);
}

static inline __m512i exp63_horner_step_x8(__m512i p, __m512i xr,
                                           __m512i xrh,
                                           const uint64_t *ckp)
{
    __m512i ph = exp63_hi32_x8(p);
    __m512i lh = _mm512_mul_epu32(p, xrh);
    __m512i hh = _mm512_mul_epu32(ph, xrh);
    __m512i hl = _mm512_mul_epu32(ph, xr);
    __m512i s0 = _mm512_add_epi64(hh, exp63_srl32_x8(lh));
    __m512i s1 = exp63_add_u64_bcst(_mm512_srli_epi64(hl, 32), ckp);
    return _mm512_add_epi64(s0, s1);
}

static inline __m512i exp63_mulh3_x8(__m512i a, __m512i ah, __m512i b,
                                     __m512i bh)
{
    /* Split the two >>32 shifts across shift (p0 / Zen 5 FP2-3) and
     * shuffle (p5 / Zen 5 FP1-2) pipes; put 1-cycle vpsrlq on hl (which
     * waits on ah = hi32(a)) and vpshufd{z} on lh (which starts
     * immediately). */
    __m512i hh = _mm512_mul_epu32(ah, bh);
    __m512i hl = _mm512_mul_epu32(ah, b);
    __m512i lh = _mm512_mul_epu32(a, bh);
    return _mm512_add_epi64(
        _mm512_add_epi64(hh, _mm512_srli_epi64(hl, 32)),
        exp63_srl32_x8(lh));
}

static inline void exp63_eval4_avx512(__m512i tv[EXP63_VEC_NV],
                                      const __m256i x9_h[EXP63_VEC_NV],
                                      const uint8_t *yp)
{
    __m512i mv[EXP63_VEC_NV], xr[EXP63_VEC_NV], xrh[EXP63_VEC_NV];
    __m512i p[EXP63_VEC_NV];
    int s, k;

    {
        const __m512i i_lo = _mm512_set1_epi64(
            (long long)(SHUTTLE_EXP63_I80 & 0xFFFFFFFFu));
        const __m512i i_hi =
            _mm512_set1_epi64((long long)(SHUTTLE_EXP63_I80 >> 32));
        const __m512i m_mul = _mm512_set1_epi64((long long)EXP63_M_MUL);
        const __m512i m_bias = _mm512_set1_epi64((long long)EXP63_M_BIAS);
        const __m512i c15 = _mm512_set1_epi64(SHUTTLE_EXP63_B - 1);
        const __m512i lb_l =
            _mm512_set1_epi64((long long)(SHUTTLE_EXP63_LB & 0xFFFFFFFFu));
        const __m512i lb_h =
            _mm512_set1_epi64((long long)(SHUTTLE_EXP63_LB >> 32));
        const __m512i not15 = _mm512_set1_epi64(-16LL);

        for (s = 0; s < EXP63_VEC_NV; s++) {
            __m512i x9 = _mm512_cvtepi32_epi64(x9_h[s]);
            __m512i yv = _mm512_cvtepu8_epi64(
                _mm_loadl_epi64((const __m128i *)(yp + 8 * s)));
            __m512i num = _mm512_mul_epu32(yv, _mm512_add_epi64(yv, x9));
            __m512i av4 = _mm512_add_epi64(
                _mm512_slli_epi64(_mm512_mul_epu32(num, i_hi), 16),
                _mm512_and_si512(
                    _mm512_srli_epi64(_mm512_mul_epu32(num, i_lo), 16),
                    not15));
            mv[s] = _mm512_add_epi64(
                _mm512_srli_epi64(
                    _mm512_add_epi64(_mm512_mul_epu32(num, m_mul), m_bias),
                    40),
                c15);
            xr[s] = _mm512_add_epi64(
                _mm512_sub_epi64(
                    _mm512_slli_epi64(_mm512_mul_epu32(mv[s], lb_h),
                                      32 - SHUTTLE_EXP63_BETA),
                    av4),
                _mm512_srli_epi64(_mm512_mul_epu32(mv[s], lb_l),
                                  SHUTTLE_EXP63_BETA));
            xrh[s] = exp63_hi32_x8(xr[s]);
        }
    }

    {
        const __m512i c6_lo = _mm512_set1_epi64(
            (long long)(SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE] &
                        0xFFFFFFFFu));
        const __m512i c6_hi = _mm512_set1_epi64(
            (long long)(SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE] >> 32));
        const __m512i c5 = _mm512_set1_epi64(
            (long long)SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE - 1]);
        for (s = 0; s < EXP63_VEC_NV; s++) {
            p[s] = _mm512_add_epi64(
                exp63_mulh3_x8(c6_lo, c6_hi, xr[s], xrh[s]), c5);
        }
    }

    for (k = SHUTTLE_EXP63_DEGREE - 2; k >= 0; k--) {
        const __m512i ck =
            _mm512_set1_epi64((long long)SHUTTLE_EXP63_C[k]);
        for (s = 0; s < EXP63_VEC_NV; s++) {
            p[s] = _mm512_add_epi64(
                exp63_mulh3_x8(p[s], exp63_hi32_x8(p[s]), xr[s], xrh[s]),
                ck);
        }
    }

    {
        const __m512i tab_lo =
            _mm512_loadu_si512((const void *)SHUTTLE_EXP63_T);
        const __m512i tab_hi =
            _mm512_loadu_si512((const void *)(SHUTTLE_EXP63_T + 8));
        for (s = 0; s < EXP63_VEC_NV; s++) {
            /* vpermt2q uses only bits 3:0 of each qword index lane. */
            __m512i ttab =
                _mm512_permutex2var_epi64(tab_lo, mv[s], tab_hi);
            __m512i wv = exp63_mulh3_x8(p[s], exp63_hi32_x8(p[s]), ttab,
                                        exp63_hi32_x8(ttab));
            tv[s] = _mm512_srlv_epi64(
                _mm512_add_epi64(wv, wv),
                _mm512_srli_epi64(mv[s], SHUTTLE_EXP63_BETA));
        }
    }
}

static inline void exp63_thresh_vec32(uint64_t *thr, const int32_t *x,
                                      const uint8_t *y)
{
    __m512i xa9 =
        _mm512_slli_epi32(_mm512_loadu_si512((const void *)(x + 0)), 9);
    __m512i xb9 =
        _mm512_slli_epi32(_mm512_loadu_si512((const void *)(x + 16)), 9);
    __m256i x9_h[EXP63_VEC_NV];
    __m512i tv[EXP63_VEC_NV];
    int s;

    x9_h[0] = _mm512_castsi512_si256(xa9);
    x9_h[1] = _mm512_extracti64x4_epi64(xa9, 1);
    x9_h[2] = _mm512_castsi512_si256(xb9);
    x9_h[3] = _mm512_extracti64x4_epi64(xb9, 1);
    exp63_eval4_avx512(tv, x9_h, y);
    for (s = 0; s < EXP63_VEC_NV; s++) {
        _mm512_storeu_si512((void *)(thr + 8 * s), tv[s]);
    }
}

/* Eight-chain (64-candidate, two mini-batches) Q63 threshold evaluation
 * with zero ZMM stack spills: over all reachable (x, y) in [0..36] x
 * [0..255], cell index m lies in [15, 96] (< 256, m >> 4 <= 6), so all
 * eight mv[0..7] vectors pack into a single ZMM `mpk` (one byte per chain
 * per qword), and EVEX {1to8} memory broadcasts keep peak live ZMMs at
 * 26 + 3 = 29 <= 32. */
static inline void exp63_eval8_avx512(__m512i tv[2 * EXP63_VEC_NV],
                                      __m512i xa0_9, __m512i xb0_9,
                                      const uint8_t *yp0, __m512i xa1_9,
                                      __m512i xb1_9, const uint8_t *yp1,
                                      __m512i *keep_live)
{
    __m512i xr[8], xrh[8], p[8];
    __m512i mpk;
    int k;

#    define EXP63_HEADER_ONE(xr_dst, mv_dst, x9_256, yp_ptr)              \
        do {                                                              \
            __m512i yv_ = _mm512_cvtepu8_epi64(                           \
                _mm_loadl_epi64((const __m128i_u *)(yp_ptr)));            \
            __m512i num_ = _mm512_mul_epu32(                              \
                yv_,                                                      \
                _mm512_add_epi64(yv_, _mm512_cvtepi32_epi64(x9_256)));    \
            __m512i av4_ = _mm512_add_epi64(                              \
                _mm512_slli_epi64(                                        \
                    exp63_mul_u32_bcst(num_, &EXP63_K64[EXP63_K_IHI]),    \
                    16),                                                  \
                exp63_and_u64_bcst(                                       \
                    _mm512_srli_epi64(exp63_mul_u32_bcst(                 \
                                          num_, &EXP63_K64[EXP63_K_ILO]), \
                                      16),                                \
                    &EXP63_K64[EXP63_K_NOT15]));                          \
            (mv_dst) = exp63_add_u64_bcst(                                \
                _mm512_srli_epi64(                                        \
                    exp63_add_u64_bcst(                                   \
                        exp63_mul_u32_bcst(num_,                          \
                                           &EXP63_K64[EXP63_K_MMUL]),     \
                        &EXP63_K64[EXP63_K_MBIAS]),                       \
                    40),                                                  \
                &EXP63_K64[EXP63_K_C15]);                                 \
            (xr_dst) = _mm512_add_epi64(                                  \
                _mm512_sub_epi64(                                         \
                    _mm512_slli_epi64(                                    \
                        exp63_mul_u32_bcst((mv_dst),                      \
                                           &EXP63_K64[EXP63_K_LBH]),      \
                        32 - SHUTTLE_EXP63_BETA),                         \
                    av4_),                                                \
                _mm512_srli_epi64(exp63_mul_u32_bcst(                     \
                                      (mv_dst), &EXP63_K64[EXP63_K_LBL]), \
                                  SHUTTLE_EXP63_BETA));                   \
        } while (0)

    {
        __m512i m0, m1, m2, m3;
        EXP63_HEADER_ONE(xr[0], m0, _mm512_castsi512_si256(xa0_9),
                         yp0 + 0);
        EXP63_HEADER_ONE(xr[1], m1, _mm512_extracti64x4_epi64(xa0_9, 1),
                         yp0 + 8);
        EXP63_HEADER_ONE(xr[2], m2, _mm512_castsi512_si256(xb0_9),
                         yp0 + 16);
        EXP63_HEADER_ONE(xr[3], m3, _mm512_extracti64x4_epi64(xb0_9, 1),
                         yp0 + 24);
        mpk =
            _mm512_or_si512(_mm512_or_si512(m0, _mm512_slli_epi64(m1, 8)),
                            _mm512_or_si512(_mm512_slli_epi64(m2, 16),
                                            _mm512_slli_epi64(m3, 24)));

        EXP63_HEADER_ONE(xr[4], m0, _mm512_castsi512_si256(xa1_9),
                         yp1 + 0);
        EXP63_HEADER_ONE(xr[5], m1, _mm512_extracti64x4_epi64(xa1_9, 1),
                         yp1 + 8);
        EXP63_HEADER_ONE(xr[6], m2, _mm512_castsi512_si256(xb1_9),
                         yp1 + 16);
        EXP63_HEADER_ONE(xr[7], m3, _mm512_extracti64x4_epi64(xb1_9, 1),
                         yp1 + 24);
        mpk = _mm512_or_si512(
            mpk,
            _mm512_or_si512(_mm512_or_si512(_mm512_slli_epi64(m0, 32),
                                            _mm512_slli_epi64(m1, 40)),
                            _mm512_or_si512(_mm512_slli_epi64(m2, 48),
                                            _mm512_slli_epi64(m3, 56))));
    }
#    undef EXP63_HEADER_ONE

    xrh[0] = exp63_hi32_x8(xr[0]);
    xrh[1] = exp63_hi32_x8(xr[1]);
    xrh[2] = exp63_hi32_x8(xr[2]);
    xrh[3] = exp63_hi32_x8(xr[3]);
    xrh[4] = exp63_hi32_x8(xr[4]);
    xrh[5] = exp63_hi32_x8(xr[5]);
    xrh[6] = exp63_hi32_x8(xr[6]);
    xrh[7] = exp63_hi32_x8(xr[7]);

    p[0] = exp63_init_p_x8(xr[0], xrh[0]);
    p[1] = exp63_init_p_x8(xr[1], xrh[1]);
    p[2] = exp63_init_p_x8(xr[2], xrh[2]);
    p[3] = exp63_init_p_x8(xr[3], xrh[3]);
    p[4] = exp63_init_p_x8(xr[4], xrh[4]);
    p[5] = exp63_init_p_x8(xr[5], xrh[5]);
    p[6] = exp63_init_p_x8(xr[6], xrh[6]);
    p[7] = exp63_init_p_x8(xr[7], xrh[7]);

    for (k = SHUTTLE_EXP63_DEGREE - 2; k >= 0; k--) {
        const uint64_t *ckp = &SHUTTLE_EXP63_C[k];
        __asm__("" : "+v"(*keep_live), "+v"(mpk));
        p[0] = exp63_horner_step_x8(p[0], xr[0], xrh[0], ckp);
        p[1] = exp63_horner_step_x8(p[1], xr[1], xrh[1], ckp);
        p[2] = exp63_horner_step_x8(p[2], xr[2], xrh[2], ckp);
        p[3] = exp63_horner_step_x8(p[3], xr[3], xrh[3], ckp);
        p[4] = exp63_horner_step_x8(p[4], xr[4], xrh[4], ckp);
        p[5] = exp63_horner_step_x8(p[5], xr[5], xrh[5], ckp);
        p[6] = exp63_horner_step_x8(p[6], xr[6], xrh[6], ckp);
        p[7] = exp63_horner_step_x8(p[7], xr[7], xrh[7], ckp);
    }

    {
        const __m512i tab_lo =
            _mm512_loadu_si512((const void *)SHUTTLE_EXP63_T);
        const __m512i tab_hi =
            _mm512_loadu_si512((const void *)(SHUTTLE_EXP63_T + 8));
        const __m512i mask4 = _mm512_set1_epi64(0xF);

#    define EXP63_FINAL_ONE(tv_dst, p_v, sh_bits)                        \
        do {                                                             \
            __m512i ms_ = ((sh_bits) == 0)                               \
                              ? mpk                                      \
                              : _mm512_srli_epi64(mpk, (sh_bits));       \
            __m512i ttab_ =                                              \
                _mm512_permutex2var_epi64(tab_lo, ms_, tab_hi);          \
            __m512i wv_ = exp63_mulh3_x8((p_v), exp63_hi32_x8((p_v)),    \
                                         ttab_, exp63_hi32_x8(ttab_));   \
            __m512i es_ =                                                \
                ((sh_bits) == 56)                                        \
                    ? _mm512_srli_epi64(mpk, 60)                         \
                    : _mm512_and_si512(                                  \
                          _mm512_srli_epi64(mpk, (sh_bits) + 4), mask4); \
            (tv_dst) =                                                   \
                _mm512_srlv_epi64(_mm512_add_epi64(wv_, wv_), es_);      \
        } while (0)

        EXP63_FINAL_ONE(tv[0], p[0], 0);
        EXP63_FINAL_ONE(tv[1], p[1], 8);
        EXP63_FINAL_ONE(tv[2], p[2], 16);
        EXP63_FINAL_ONE(tv[3], p[3], 24);
        EXP63_FINAL_ONE(tv[4], p[4], 32);
        EXP63_FINAL_ONE(tv[5], p[5], 40);
        EXP63_FINAL_ONE(tv[6], p[6], 48);
        EXP63_FINAL_ONE(tv[7], p[7], 56);
#    undef EXP63_FINAL_ONE
    }
}

static inline void perm_pool_t_avx512(const gauss_pool *pool, __m512i idx,
                                      __mmask16 valid, __m512i *plo_out,
                                      __m512i *phi_out)
{
    __m512i idx_p = _mm512_srli_epi32(idx, 5);
    __m512i plo = _mm512_setzero_si512();
    __m512i phi = _mm512_setzero_si512();
    int pair;

    for (pair = 0; pair < SAMPLE_Y_POOL_T_ALLOC / 32; pair++) {
        __mmask16 m = _mm512_mask_cmpeq_epi32_mask(
            valid, idx_p, _mm512_set1_epi32(pair));
        __m512i lo0 =
            _mm512_loadu_si512((const void *)(pool->t_lo + 32 * pair + 0));
        __m512i lo1 = _mm512_loadu_si512(
            (const void *)(pool->t_lo + 32 * pair + 16));
        __m512i hi0 =
            _mm512_loadu_si512((const void *)(pool->t_hi + 32 * pair + 0));
        __m512i hi1 = _mm512_loadu_si512(
            (const void *)(pool->t_hi + 32 * pair + 16));
        plo = _mm512_or_si512(
            plo, _mm512_maskz_permutex2var_epi32(m, lo0, idx, lo1));
        phi = _mm512_or_si512(
            phi, _mm512_maskz_permutex2var_epi32(m, hi0, idx, hi1));
    }
    *plo_out = plo;
    *phi_out = phi;
}

static inline uint32_t fold32_eval_avx512(uint32_t zero_m,
                                          uint32_t cnt_f_base,
                                          const uint32_t fw32[8],
                                          __m512i iota16,
                                          uint32_t *exf_out)
{
    const __m512i one = _mm512_set1_epi32(1);
    const __m512i vwf = _mm512_set1_epi32(SAMPLE_Y_POOL_F_BITS);
    const __m512i v255 = _mm512_set1_epi32(255);
    const __m512i v31 = _mm512_set1_epi32(31);
    const __m512i vfw = _mm512_setr_epi32((int)fw32[0], (int)fw32[1],
                                          (int)fw32[2], (int)fw32[3], 0, 0,
                                          0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    __mmask16 zm0 = (__mmask16)zero_m;
    __mmask16 zm1 = (__mmask16)(zero_m >> 16);
    uint32_t cnt_mid =
        cnt_f_base + (uint32_t)_mm_popcnt_u32((uint32_t)zm0);
    __m512i idf0 = _mm512_maskz_expand_epi32(
        zm0, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_f_base), iota16));
    __m512i idf1 = _mm512_maskz_expand_epi32(
        zm1, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_mid), iota16));
    __mmask16 exf0 = _mm512_mask_cmpge_epu32_mask(zm0, idf0, vwf);
    __mmask16 exf1 = _mm512_mask_cmpge_epu32_mask(zm1, idf1, vwf);
    __m512i w0 = _mm512_permutexvar_epi32(
        _mm512_srli_epi32(_mm512_min_epu32(idf0, v255), 5), vfw);
    __m512i w1 = _mm512_permutexvar_epi32(
        _mm512_srli_epi32(_mm512_min_epu32(idf1, v255), 5), vfw);
    __mmask16 f0 = _mm512_mask_test_epi32_mask(
        (__mmask16)(zm0 & ~exf0),
        _mm512_srlv_epi32(w0, _mm512_and_si512(idf0, v31)), one);
    __mmask16 f1 = _mm512_mask_test_epi32_mask(
        (__mmask16)(zm1 & ~exf1),
        _mm512_srlv_epi32(w1, _mm512_and_si512(idf1, v31)), one);
    *exf_out = (uint32_t)exf0 | ((uint32_t)exf1 << 16);
    return (uint32_t)f0 | ((uint32_t)f1 << 16);
}

static inline __mmask16 bernoulli16_eval_avx512(
    __m512i tl_lo, __m512i t_odd, __m512i uh, __mmask16 eq,
    const gauss_pool *pool, __m512i iota16, uint32_t cnt_base,
    __mmask16 *ex_out)
{
    const __m512i one = _mm512_set1_epi32(1);
    const __m512i vwt = _mm512_set1_epi32(SAMPLE_Y_POOL_T_WORDS);
    __m512i idx = _mm512_maskz_expand_epi32(
        eq, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_base), iota16));
    __mmask16 ex = _mm512_mask_cmpge_epu32_mask(eq, idx, vwt);
    __m512i plo, phi;
    perm_pool_t_avx512(pool, idx, (__mmask16)(eq & ~ex), &plo, &phi);
    /* Two-limb borrow fold over (((uh << 23) | phi) : plo) <_u (t_odd :
     * tl_lo): over all reachable thresholds t_odd <= 0x80000000 never
     * wraps uint32_t on +1, and when uh != (t_odd >> 23) strict inequality
     * holds iff uh < (t_odd >> 23) for every phi in 0..0x7FFFFF and b0 in
     * {0, 1}. */
    __m512i u_top = _mm512_or_si512(_mm512_slli_epi32(uh, 23), phi);
    __mmask16 b0 = _mm512_cmplt_epu32_mask(plo, tl_lo);
    *ex_out = ex;
    return _mm512_cmplt_epu32_mask(
        u_top, _mm512_mask_add_epi32(t_odd, b0, t_odd, one));
}

static inline __mmask16 bernoulli16_avx512(
    __m512i tv_a, __m512i tv_b, __m128i uh8, const gauss_pool *pool,
    __m512i perm_even, __m512i perm_odd, __m512i iota16, uint32_t *cnt_t,
    __mmask16 *eq_out, __mmask16 *ex_out)
{
    __m512i tl_lo = _mm512_permutex2var_epi32(tv_a, perm_even, tv_b);
    __m512i t_odd = _mm512_permutex2var_epi32(tv_a, perm_odd, tv_b);
    __m512i uh = _mm512_cvtepu8_epi32(uh8);
    __mmask16 eq =
        _mm512_cmpeq_epi32_mask(uh, _mm512_srli_epi32(t_odd, 23));
    uint32_t base = *cnt_t;
    *cnt_t = base + (uint32_t)_mm_popcnt_u32((uint32_t)eq);
    *eq_out = eq;
    return bernoulli16_eval_avx512(tl_lo, t_odd, uh, eq, pool, iota16,
                                   base, ex_out);
}

static inline int finalize_compact_avx512(
    int32_t *r, size_t *coefcnt, size_t len, __m512i cand, uint32_t zero_m,
    uint32_t acc, uint32_t foldb, uint32_t exfb, uint32_t eqb,
    uint32_t exb, const uint8_t *signs, gauss_pool *pool)
{
    uint32_t accept = acc & ~(zero_m & foldb);
    size_t need = len - *coefcnt;
    int naccept = _mm_popcnt_u32(accept);
    uint32_t eff, cmask;
    int consumed, nwritten;
    unsigned nlo, nhi;
    uint64_t sbits;
    __m512i comp, res, res_lo, res_hi;

    if (__builtin_expect((size_t)naccept < need, 1)) {
        eff = accept;
        consumed = GAUSS_BATCH;
        nwritten = naccept;
    } else {
        eff = _pdep_u32(_bzhi_u32(0xFFFFFFFFu, (unsigned)need), accept);
        consumed = (int)__builtin_ctz(
                       _pdep_u32(1u << ((unsigned)need - 1u), accept)) +
                   1;
        nwritten = (int)need;
    }

    cmask = _bzhi_u32(0xFFFFFFFFu, (unsigned)consumed);
    pool->cnt_f += (uint32_t)_mm_popcnt_u32(zero_m & cmask);
    pool->cnt_t += (uint32_t)_mm_popcnt_u32(eqb & cmask);
    pool->exhausted |= 1u ^ ct_is_zero_u32((exfb | exb) & cmask);

    comp = _mm512_maskz_compress_epi16((__mmask32)eff, cand);
    sbits = load_le64(signs + (*coefcnt >> 3)) >> (*coefcnt & 7u);
    res = _mm512_mask_sub_epi16(comp, (__mmask32)(uint32_t)sbits,
                                _mm512_setzero_si512(), comp);
    nlo = (unsigned)nwritten < 16u ? (unsigned)nwritten : 16u;
    nhi = (unsigned)nwritten > 16u ? (unsigned)nwritten - 16u : 0u;
    res_lo = _mm512_cvtepi16_epi32(_mm512_castsi512_si256(res));
    res_hi = _mm512_cvtepi16_epi32(_mm512_extracti64x4_epi64(res, 1));
    _mm512_mask_storeu_epi32(r + *coefcnt,
                             (__mmask16)_bzhi_u32(0xFFFFu, nlo), res_lo);
    {
        size_t hi_off = (*coefcnt + 16u <= len) ? (*coefcnt + 16u) : len;
        _mm512_mask_storeu_epi32(
            r + hi_off, (__mmask16)_bzhi_u32(0xFFFFu, nhi), res_hi);
    }
    *coefcnt += (size_t)nwritten;
    return consumed;
}

static inline int gauss_finalize_batch_avx512(
    int32_t *r, size_t *coefcnt, size_t len, const int32_t *x,
    const uint8_t *y, const uint64_t *thr, const uint8_t *rej,
    const uint8_t *signs, gauss_pool *pool)
{
    __m512i xa32 = _mm512_loadu_si512((const void *)(x + 0));
    __m512i xb32 = _mm512_loadu_si512((const void *)(x + 16));
    __m512i xv16 = _mm512_inserti64x4(
        _mm512_castsi256_si512(_mm512_cvtepi32_epi16(xa32)),
        _mm512_cvtepi32_epi16(xb32), 1);
    __m512i yv16 =
        _mm512_cvtepu8_epi16(_mm256_loadu_si256((const __m256i *)y));
    __m512i cand = _mm512_or_si512(_mm512_slli_epi16(xv16, 8), yv16);
    uint32_t zero_m =
        (uint32_t)_mm512_cmpeq_epi16_mask(cand, _mm512_setzero_si512());

    const __m512i perm_even = _mm512_setr_epi32(
        0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30);
    const __m512i perm_odd = _mm512_setr_epi32(
        1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
    const __m512i iota16 = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9,
                                             10, 11, 12, 13, 14, 15);
    uint32_t exfb = 0;
    uint32_t foldb =
        fold32_eval_avx512(zero_m, pool->cnt_f, pool->fw32, iota16, &exfb);
    uint32_t cnt_cur = pool->cnt_t;
    __mmask16 eq0, ex0, am0, eq1, ex1, am1;

    am0 = bernoulli16_avx512(_mm512_loadu_si512((const void *)(thr + 0)),
                             _mm512_loadu_si512((const void *)(thr + 8)),
                             _mm_loadu_si128((const __m128i_u *)(rej + 0)),
                             pool, perm_even, perm_odd, iota16, &cnt_cur,
                             &eq0, &ex0);
    am1 = bernoulli16_avx512(
        _mm512_loadu_si512((const void *)(thr + 16)),
        _mm512_loadu_si512((const void *)(thr + 24)),
        _mm_loadu_si128((const __m128i_u *)(rej + 16)), pool, perm_even,
        perm_odd, iota16, &cnt_cur, &eq1, &ex1);

    return finalize_compact_avx512(
        r, coefcnt, len, cand, zero_m,
        (uint32_t)am0 | ((uint32_t)am1 << 16), foldb, exfb,
        (uint32_t)eq0 | ((uint32_t)eq1 << 16),
        (uint32_t)ex0 | ((uint32_t)ex1 << 16), signs, pool);
}

/* Fused 32-candidate mini-batch kernel for non-profiling builds: keeps CDT
 * magnitudes xa32/xb32, uniform y, and Q63 thresholds tv[0..3] in ZMM
 * registers from prescan through vpcompressw store, avoiding stack copies.
 */
static inline int gauss_minibatch_fused_avx512(int32_t *r, size_t *coefcnt,
                                               size_t len,
                                               const uint8_t *batch,
                                               const uint8_t *signs,
                                               gauss_pool *pool)
{
    const __m512i top = _mm512_load_si512((const void *)RCDT_Z_TOP_LM);
    const __m512i cb0 = _mm512_loadu_si512((const void *)(pool->cb + 0));
    const __m512i cb1 = _mm512_loadu_si512((const void *)(pool->cb + 16));
    const __m512i cb2 = _mm512_loadu_si512((const void *)(pool->cb + 32));
    const __m512i iota16 = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9,
                                             10, 11, 12, 13, 14, 15);
    const __m512i vws = _mm512_set1_epi32(SAMPLE_Y_POOL_S_WORDS);
    __m512i fa, fb, ca, cb, ida, idb, xa32, xb32;
    __mmask16 fza, fzb, amba, ambb, exa, exb;
    uint32_t cnt_a = pool->cnt_s, cnt_b;

    unpack32_le16(batch, &fa, &fb);
    amba = prescan16_z(fa, top, &ca, &fza);
    ambb = prescan16_z(fb, top, &cb, &fzb);
    cnt_b = cnt_a + (uint32_t)_mm_popcnt_u32((uint32_t)amba);
    ida = _mm512_maskz_expand_epi32(
        amba, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_a), iota16));
    idb = _mm512_maskz_expand_epi32(
        ambb, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_b), iota16));
    exa = _mm512_mask_cmpge_epu32_mask(amba, ida, vws);
    exb = _mm512_mask_cmpge_epu32_mask(ambb, idb, vws);
    xa32 = resolve16_z(ca, amba, fza, ida, cb0, cb1, cb2);
    xb32 = resolve16_z(cb, ambb, fzb, idb, cb0, cb1, cb2);
    pool->cnt_s = cnt_b + (uint32_t)_mm_popcnt_u32((uint32_t)ambb);
    pool->exhausted |=
        1u ^ ct_is_zero_u32((uint32_t)exa | ((uint32_t)exb << 16));

    {
        const uint8_t *yp = batch + SAMPLE_Y_CDT_RAND_BYTES;
        const uint8_t *rej =
            batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES;
        const __m256i yv256 = _mm256_loadu_si256((const __m256i *)yp);
        const __m512i xv16 = _mm512_inserti64x4(
            _mm512_castsi256_si512(_mm512_cvtepi32_epi16(xa32)),
            _mm512_cvtepi32_epi16(xb32), 1);
        const __m512i cand = _mm512_or_si512(_mm512_slli_epi16(xv16, 8),
                                             _mm512_cvtepu8_epi16(yv256));
        const uint32_t zero_m = (uint32_t)_mm512_cmpeq_epi16_mask(
            cand, _mm512_setzero_si512());

        const __m512i xa9 = _mm512_slli_epi32(xa32, 9);
        const __m512i xb9 = _mm512_slli_epi32(xb32, 9);
        __m256i x9_h[EXP63_VEC_NV];
        __m512i tv[EXP63_VEC_NV];

        x9_h[0] = _mm512_castsi512_si256(xa9);
        x9_h[1] = _mm512_extracti64x4_epi64(xa9, 1);
        x9_h[2] = _mm512_castsi512_si256(xb9);
        x9_h[3] = _mm512_extracti64x4_epi64(xb9, 1);
        exp63_eval4_avx512(tv, x9_h, yp);

        {
            const __m512i perm_even = _mm512_setr_epi32(
                0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30);
            const __m512i perm_odd = _mm512_setr_epi32(
                1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
            uint32_t exfb = 0;
            uint32_t foldb = fold32_eval_avx512(zero_m, pool->cnt_f,
                                                pool->fw32, iota16, &exfb);
            uint32_t cnt_cur = pool->cnt_t;
            __mmask16 eq0, ex0, am0, eq1, ex1, am1;

            am0 = bernoulli16_avx512(
                tv[0], tv[1],
                _mm_loadu_si128((const __m128i_u *)(rej + 0)), pool,
                perm_even, perm_odd, iota16, &cnt_cur, &eq0, &ex0);
            am1 = bernoulli16_avx512(
                tv[2], tv[3],
                _mm_loadu_si128((const __m128i_u *)(rej + 16)), pool,
                perm_even, perm_odd, iota16, &cnt_cur, &eq1, &ex1);

            return finalize_compact_avx512(
                r, coefcnt, len, cand, zero_m,
                (uint32_t)am0 | ((uint32_t)am1 << 16), foldb, exfb,
                (uint32_t)eq0 | ((uint32_t)eq1 << 16),
                (uint32_t)ex0 | ((uint32_t)ex1 << 16), signs, pool);
        }
    }
}

/* Fused two-minibatch (64-candidate) kernel for *coefcnt + 2 * GAUSS_BATCH
 * <= len: runs CDT prescan/resolve on batch0 and batch1, evaluates all 8
 * Q63 threshold vectors in a single interleaved zero-spill
 * exp63_eval8_avx512 pass, then finalizes batch0 and batch1 with unmasked
 * 512-bit stores in exact stream order (both batches are guaranteed to
 * consume all 32 candidates without truncating at len). */
#    if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#    endif
static void
gauss_minibatch2_fused_avx512(int32_t *r, size_t *coefcnt,
                              const uint8_t *batches, const uint8_t *signs,
                              gauss_pool *pool)
{
    const uint8_t *b0 = batches;
    const uint8_t *b1 = batches + SAMPLE_Y_BATCH_BYTES;
    const uint8_t *yp0 = b0 + SAMPLE_Y_CDT_RAND_BYTES;
    const uint8_t *yp1 = b1 + SAMPLE_Y_CDT_RAND_BYTES;
    __m512i xpk16, xa0_9, xb0_9, xa1_9, xb1_9;
    __m512i tv[2 * EXP63_VEC_NV];

    {
        const __m512i top = _mm512_load_si512((const void *)RCDT_Z_TOP_LM);
        const __m512i cb0 =
            _mm512_loadu_si512((const void *)(pool->cb + 0));
        const __m512i cb1 =
            _mm512_loadu_si512((const void *)(pool->cb + 16));
        const __m512i cb2 =
            _mm512_loadu_si512((const void *)(pool->cb + 32));
        const __m512i iota16 = _mm512_setr_epi32(
            0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        const __m512i vws = _mm512_set1_epi32(SAMPLE_Y_POOL_S_WORDS);
        __m512i fa, fb, ca, cb, ida, idb, xa, xb, xv16_0, xv16_1;
        __mmask16 fza, fzb, amba, ambb, exa0, exb0, exa1, exb1;
        uint32_t cnt_a = pool->cnt_s, cnt_b;

        unpack32_le16(b0, &fa, &fb);
        amba = prescan16_z(fa, top, &ca, &fza);
        ambb = prescan16_z(fb, top, &cb, &fzb);
        cnt_b = cnt_a + (uint32_t)_mm_popcnt_u32((uint32_t)amba);
        ida = _mm512_maskz_expand_epi32(
            amba, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_a), iota16));
        idb = _mm512_maskz_expand_epi32(
            ambb, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_b), iota16));
        exa0 = _mm512_mask_cmpge_epu32_mask(amba, ida, vws);
        exb0 = _mm512_mask_cmpge_epu32_mask(ambb, idb, vws);
        xa = resolve16_z(ca, amba, fza, ida, cb0, cb1, cb2);
        xb = resolve16_z(cb, ambb, fzb, idb, cb0, cb1, cb2);
        cnt_a = cnt_b + (uint32_t)_mm_popcnt_u32((uint32_t)ambb);
        xv16_0 = _mm512_inserti64x4(
            _mm512_castsi256_si512(_mm512_cvtepi32_epi16(xa)),
            _mm512_cvtepi32_epi16(xb), 1);
        xa0_9 = _mm512_slli_epi32(xa, 9);
        xb0_9 = _mm512_slli_epi32(xb, 9);

        unpack32_le16(b1, &fa, &fb);
        amba = prescan16_z(fa, top, &ca, &fza);
        ambb = prescan16_z(fb, top, &cb, &fzb);
        cnt_b = cnt_a + (uint32_t)_mm_popcnt_u32((uint32_t)amba);
        ida = _mm512_maskz_expand_epi32(
            amba, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_a), iota16));
        idb = _mm512_maskz_expand_epi32(
            ambb, _mm512_add_epi32(_mm512_set1_epi32((int)cnt_b), iota16));
        exa1 = _mm512_mask_cmpge_epu32_mask(amba, ida, vws);
        exb1 = _mm512_mask_cmpge_epu32_mask(ambb, idb, vws);
        xa = resolve16_z(ca, amba, fza, ida, cb0, cb1, cb2);
        xb = resolve16_z(cb, ambb, fzb, idb, cb0, cb1, cb2);
        pool->cnt_s = cnt_b + (uint32_t)_mm_popcnt_u32((uint32_t)ambb);
        pool->exhausted |=
            1u ^ ct_is_zero_u32((uint32_t)(exa0 | exb0 | exa1 | exb1));
        xv16_1 = _mm512_inserti64x4(
            _mm512_castsi256_si512(_mm512_cvtepi32_epi16(xa)),
            _mm512_cvtepi32_epi16(xb), 1);
        xpk16 = _mm512_or_si512(xv16_0, _mm512_slli_epi16(xv16_1, 8));
        xa1_9 = _mm512_slli_epi32(xa, 9);
        xb1_9 = _mm512_slli_epi32(xb, 9);
    }

    exp63_eval8_avx512(tv, xa0_9, xb0_9, yp0, xa1_9, xb1_9, yp1, &xpk16);

    {
        const uint8_t *rej0 =
            b0 + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES;
        const uint8_t *rej1 =
            b1 + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES;
        const __m512i perm_even = _mm512_setr_epi32(
            0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30);
        const __m512i perm_odd = _mm512_setr_epi32(
            1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
        const __m512i iota16 = _mm512_setr_epi32(
            0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
        const __m512i zero = _mm512_setzero_si512();
        uint32_t c0 = pool->cnt_t, c1, c2, c3;
        uint32_t cf0 = pool->cnt_f, cf1, exf0 = 0, exf1 = 0;
        __mmask16 ex01;
        size_t cnt0 = *coefcnt, cnt1;

        {
            const __m512i t_odd0 =
                _mm512_permutex2var_epi32(tv[0], perm_odd, tv[1]);
            const __m512i t_odd1 =
                _mm512_permutex2var_epi32(tv[2], perm_odd, tv[3]);
            const __m512i tl_lo0 =
                _mm512_permutex2var_epi32(tv[0], perm_even, tv[1]);
            const __m512i tl_lo1 =
                _mm512_permutex2var_epi32(tv[2], perm_even, tv[3]);
            const __m512i uh0 = _mm512_cvtepu8_epi32(
                _mm_loadu_si128((const __m128i_u *)(rej0 + 0)));
            const __m512i uh1 = _mm512_cvtepu8_epi32(
                _mm_loadu_si128((const __m128i_u *)(rej0 + 16)));
            const __mmask16 eq0 = _mm512_cmpeq_epi32_mask(
                uh0, _mm512_srli_epi32(t_odd0, 23));
            const __mmask16 eq1 = _mm512_cmpeq_epi32_mask(
                uh1, _mm512_srli_epi32(t_odd1, 23));
            __mmask16 ex0, ex1, am0, am1;
            __m512i cand0, comp0, res0;
            uint32_t zm0, fold0;
            __mmask32 acc0;
            uint64_t sb0;

            c1 = c0 + (uint32_t)_mm_popcnt_u32((uint32_t)eq0);
            c2 = c1 + (uint32_t)_mm_popcnt_u32((uint32_t)eq1);
            am0 = bernoulli16_eval_avx512(tl_lo0, t_odd0, uh0, eq0, pool,
                                          iota16, c0, &ex0);
            am1 = bernoulli16_eval_avx512(tl_lo1, t_odd1, uh1, eq1, pool,
                                          iota16, c1, &ex1);
            cand0 = _mm512_or_si512(
                _mm512_slli_epi16(xpk16, 8),
                _mm512_cvtepu8_epi16(
                    _mm256_loadu_si256((const __m256i_u *)yp0)));
            zm0 = (uint32_t)_mm512_cmpeq_epi16_mask(cand0, zero);
            fold0 =
                fold32_eval_avx512(zm0, cf0, pool->fw32, iota16, &exf0);
            cf1 = cf0 + (uint32_t)_mm_popcnt_u32(zm0);
            acc0 = _kandn_mask32((__mmask32)(zm0 & fold0),
                                 _mm512_kunpackw(am1, am0));
            ex01 = ex0 | ex1;
            cnt1 = cnt0 + (size_t)_mm_popcnt_u32((uint32_t)acc0);
            sb0 = load_le64(signs + (cnt0 >> 3)) >> (cnt0 & 7u);
            comp0 = _mm512_maskz_compress_epi16(acc0, cand0);
            res0 = _mm512_mask_sub_epi16(comp0, (__mmask32)(uint32_t)sb0,
                                         zero, comp0);
            _mm512_storeu_si512(
                (void *)(r + cnt0),
                _mm512_cvtepi16_epi32(_mm512_castsi512_si256(res0)));
            _mm512_storeu_si512(
                (void *)(r + cnt0 + 16),
                _mm512_cvtepi16_epi32(_mm512_extracti64x4_epi64(res0, 1)));
        }

        {
            const __m512i t_odd2 =
                _mm512_permutex2var_epi32(tv[4], perm_odd, tv[5]);
            const __m512i t_odd3 =
                _mm512_permutex2var_epi32(tv[6], perm_odd, tv[7]);
            const __m512i tl_lo2 =
                _mm512_permutex2var_epi32(tv[4], perm_even, tv[5]);
            const __m512i tl_lo3 =
                _mm512_permutex2var_epi32(tv[6], perm_even, tv[7]);
            const __m512i uh2 = _mm512_cvtepu8_epi32(
                _mm_loadu_si128((const __m128i_u *)(rej1 + 0)));
            const __m512i uh3 = _mm512_cvtepu8_epi32(
                _mm_loadu_si128((const __m128i_u *)(rej1 + 16)));
            const __mmask16 eq2 = _mm512_cmpeq_epi32_mask(
                uh2, _mm512_srli_epi32(t_odd2, 23));
            const __mmask16 eq3 = _mm512_cmpeq_epi32_mask(
                uh3, _mm512_srli_epi32(t_odd3, 23));
            __mmask16 ex2, ex3, am2, am3;
            __m512i cand1, comp1, res1;
            uint32_t zm1, fold1;
            __mmask32 acc1;
            uint64_t sb1;

            c3 = c2 + (uint32_t)_mm_popcnt_u32((uint32_t)eq2);
            pool->cnt_t = c3 + (uint32_t)_mm_popcnt_u32((uint32_t)eq3);
            am2 = bernoulli16_eval_avx512(tl_lo2, t_odd2, uh2, eq2, pool,
                                          iota16, c2, &ex2);
            am3 = bernoulli16_eval_avx512(tl_lo3, t_odd3, uh3, eq3, pool,
                                          iota16, c3, &ex3);
            cand1 = _mm512_or_si512(
                _mm512_and_si512(xpk16, _mm512_set1_epi16((short)0xFF00u)),
                _mm512_cvtepu8_epi16(
                    _mm256_loadu_si256((const __m256i_u *)yp1)));
            zm1 = (uint32_t)_mm512_cmpeq_epi16_mask(cand1, zero);
            fold1 =
                fold32_eval_avx512(zm1, cf1, pool->fw32, iota16, &exf1);
            pool->cnt_f = cf1 + (uint32_t)_mm_popcnt_u32(zm1);
            acc1 = _kandn_mask32((__mmask32)(zm1 & fold1),
                                 _mm512_kunpackw(am3, am2));
            sb1 = load_le64(signs + (cnt1 >> 3)) >> (cnt1 & 7u);
            comp1 = _mm512_maskz_compress_epi16(acc1, cand1);
            res1 = _mm512_mask_sub_epi16(comp1, (__mmask32)(uint32_t)sb1,
                                         zero, comp1);
            _mm512_storeu_si512(
                (void *)(r + cnt1),
                _mm512_cvtepi16_epi32(_mm512_castsi512_si256(res1)));
            _mm512_storeu_si512(
                (void *)(r + cnt1 + 16),
                _mm512_cvtepi16_epi32(_mm512_extracti64x4_epi64(res1, 1)));
            *coefcnt = cnt1 + (size_t)_mm_popcnt_u32((uint32_t)acc1);
            pool->exhausted |=
                1u ^
                ct_is_zero_u32((uint32_t)(ex01 | ex2 | ex3) | exf0 | exf1);
        }
    }
}
#endif /* SHUTTLE_SAMPLER_Y_AVX512 */

void sampler_thresh63_batch(uint64_t *thr, const int32_t *x,
                            const uint8_t *y)
{
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
    exp63_thresh_vec32(thr, x, y);
#else
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        thr[j] = shuttle_exp63_thr((uint32_t)x[j], (uint32_t)y[j]);
    }
#endif
}

int gauss_finalize(int32_t *out, uint32_t x, uint32_t y, uint64_t thr63,
                   uint32_t u_h, uint64_t tail_lo, uint32_t fold_bit,
                   uint32_t sign_bit)
{
    const uint64_t tmask = (UINT64_C(1) << SAMPLE_Y_TAIL_POOL_BITS) - 1u;
    int32_t cand = (int32_t)((x << 8) | (y & 0xFFu));
    uint64_t u = ((uint64_t)(u_h & 0xFFu) << SAMPLE_Y_TAIL_POOL_BITS) |
                 (tail_lo & tmask);
    uint32_t accept = ct_lt_u64(u, thr63); /* ct: no branch */
    uint32_t z0 = ct_is_zero_u32((uint32_t)cand);
    uint32_t keep =
        accept & (1u ^ (z0 & (fold_bit & 1u)));       /* ct: no branch */
    *out = ct_select_i32(sign_bit & 1u, -cand, cand); /* ct: no branch */
    return (int)keep;
}

int gauss_finalize_batch(int32_t *r, size_t *coefcnt, size_t len,
                         const int32_t *x, const uint8_t *y,
                         const uint64_t *thr, const uint8_t *rej,
                         const uint8_t *signs, gauss_pool *pool)
{
    if (*coefcnt >= len) {
        return 0;
    }
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
    return gauss_finalize_batch_avx512(r, coefcnt, len, x, y, thr, rej,
                                       signs, pool);
#else
    {
        int j;
        for (j = 0; j < GAUSS_BATCH && *coefcnt < len; j++) {
            uint32_t uh = (uint32_t)rej[j];
            uint32_t z0 = ct_is_zero_u32((uint32_t)x[j] | (uint32_t)y[j]);
            uint32_t fidx = pool_take(&pool->cnt_f, &pool->exhausted, z0,
                                      SAMPLE_Y_POOL_F_BITS);
            uint32_t fold =
                pool_select_bit(pool->f, SAMPLE_Y_POOL_F_WORDS, fidx);
            uint32_t amb = tail_ambiguous(uh, thr[j]);
            uint32_t idx = pool_take(&pool->cnt_t, &pool->exhausted, amb,
                                     SAMPLE_Y_POOL_T_WORDS);
            uint64_t tail_lo =
                pool_select_u64(pool->t, SAMPLE_Y_POOL_T_WORDS, idx);
            uint32_t sgn =
                (uint32_t)(signs[*coefcnt >> 3] >> (*coefcnt & 7u)) & 1u;
            int32_t val;
            int keep = gauss_finalize(&val, (uint32_t)x[j], (uint32_t)y[j],
                                      thr[j], uh, tail_lo, fold, sgn);
            if (keep) {
                r[(*coefcnt)++] = val;
            }
        }
        return j;
    }
#endif
}

#if defined(USE_AVX512_SAMPLER)
int gauss_minibatch_avx512(int32_t *r, size_t *coefcnt, size_t len,
                           const uint8_t *batch, const uint8_t *signs,
                           gauss_pool *pool)
{
    if (*coefcnt >= len) {
        return 0;
    }
#    if defined(SHUTTLE_SAMPLER_Y_AVX512)
    return gauss_minibatch_fused_avx512(r, coefcnt, len, batch, signs,
                                        pool);
#    else
    {
        int32_t x[GAUSS_BATCH];
        uint64_t thr[GAUSS_BATCH];
        int consumed;
        sampler_sigma2(x, batch, pool);
        sampler_thresh63_batch(thr, x, batch + SAMPLE_Y_CDT_RAND_BYTES);
        consumed = gauss_finalize_batch(
            r, coefcnt, len, x, batch + SAMPLE_Y_CDT_RAND_BYTES, thr,
            batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES, signs,
            pool);
        shuttle_zeroize(x, sizeof(x));
        shuttle_zeroize(thr, sizeof(thr));
        return consumed;
    }
#    endif
}

size_t gauss_minibatch_run_avx512(int32_t *r, size_t *coefcnt, size_t len,
                                  const uint8_t *batches,
                                  size_t avail_bytes, size_t max_batches,
                                  const uint8_t *signs, gauss_pool *pool)
{
    size_t done = 0;
#    if defined(SHUTTLE_SAMPLER_Y_AVX512)
    while (*coefcnt + 2u * (size_t)GAUSS_BATCH <= len &&
           done + 2u <= max_batches &&
           avail_bytes >= 2u * (size_t)SAMPLE_Y_BATCH_BYTES) {
        gauss_minibatch2_fused_avx512(r, coefcnt, batches, signs, pool);
        batches += 2u * (size_t)SAMPLE_Y_BATCH_BYTES;
        avail_bytes -= 2u * (size_t)SAMPLE_Y_BATCH_BYTES;
        done += 2u;
    }
#    endif
    while (*coefcnt < len && done < max_batches &&
           avail_bytes >= (size_t)SAMPLE_Y_BATCH_BYTES) {
        (void)gauss_minibatch_avx512(r, coefcnt, len, batches, signs,
                                     pool);
        batches += SAMPLE_Y_BATCH_BYTES;
        avail_bytes -= SAMPLE_Y_BATCH_BYTES;
        done++;
    }
    return done;
}
#endif
