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
 * vectorizer rewrites the scalar glue around the SampleY intrinsics kernels:
 * the KAT diverges under -mtune=icelake-server.  The kernels are written with
 * intrinsics, so disabling SLP here costs nothing measurable. */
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
/* Top 24 bits (Z[i][2] >> 8) of SHUTTLE_RCDT_Z[0..35] zero-padded to 32
 * entries for the 5-step register-permute binary search: rows 0..16 hold
 * the 17 strictly decreasing nonzero top24 values, and rows 17..35 all
 * have top24 == 0 (asserted in tools/gen_rcdt.py). */
#    define RCDT_Z_NONZERO_TOP 17
#    define RCDT_Z_TOP_PAD 32
static const uint32_t RCDT_Z_TOP_LM[RCDT_Z_TOP_PAD]
    __attribute__((aligned(64))) = {
        0x00C79994U, 0x0091D9D0U, 0x0063548CU, 0x003EC320U, 0x0024A7FBU,
        0x0013BAD6U, 0x0009C344U, 0x00046EB3U, 0x0001D7EDU, 0x0000B391U,
        0x00003E71U, 0x000013D3U, 0x000005BEU, 0x00000184U, 0x0000005DU,
        0x00000014U, 0x00000004U, 0x00000000U, 0x00000000U, 0x00000000U,
        0x00000000U, 0x00000000U, 0x00000000U, 0x00000000U, 0x00000000U,
        0x00000000U, 0x00000000U, 0x00000000U, 0x00000000U, 0x00000000U,
        0x00000000U, 0x00000000U};

/* Precompute per-pool-word CDT tie corrections across all 16 pool words in
 * parallel: bit i of cb[k] (0 <= i < 17) is 1 iff pool word k is below the
 * low 72 bits of row i; ctc[k] sums those borrows over the 19 zero-top24
 * rows i = 17..35. */
static inline void gauss_pool_prepare_avx512(gauss_pool *p)
{
    const __m512i slo = _mm512_loadu_si512((const void *)p->s_lo);
    const __m512i smid = _mm512_loadu_si512((const void *)p->s_mid);
    const __m512i shi = _mm512_loadu_si512((const void *)p->s_hi);
    const __m512i one = _mm512_set1_epi32(1);
    __m512i cb = _mm512_setzero_si512();
    __m512i ctc = _mm512_setzero_si512();
    int i;

    for (i = 0; i < RCDT_Z_NONZERO_TOP; i++) {
        __m512i z0 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][0]);
        __m512i z1 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][1]);
        __m512i z2 =
            _mm512_set1_epi32((int)(SHUTTLE_RCDT_Z[i][2] & 0xFFu));
        __mmask16 m = _mm512_cmplt_epu32_mask(slo, z0);
        m = _mm512_cmplt_epu32_mask(smid,
                                    _mm512_mask_add_epi32(z1, m, z1, one));
        m = _mm512_cmplt_epu32_mask(shi,
                                    _mm512_mask_add_epi32(z2, m, z2, one));
        cb = _mm512_mask_or_epi32(cb, m, cb,
                                  _mm512_set1_epi32((int)(1u << i)));
    }
    for (i = RCDT_Z_NONZERO_TOP; i < RCDT_Z_ENTRIES; i++) {
        __m512i z0 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][0]);
        __m512i z1 = _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][1]);
        __m512i z2 =
            _mm512_set1_epi32((int)(SHUTTLE_RCDT_Z[i][2] & 0xFFu));
        __mmask16 m = _mm512_cmplt_epu32_mask(slo, z0);
        m = _mm512_cmplt_epu32_mask(smid,
                                    _mm512_mask_add_epi32(z1, m, z1, one));
        m = _mm512_cmplt_epu32_mask(shi,
                                    _mm512_mask_add_epi32(z2, m, z2, one));
        ctc = _mm512_mask_add_epi32(ctc, m, ctc, one);
    }
    _mm512_storeu_si512((void *)p->cb, cb);
    _mm512_storeu_si512((void *)p->ctc, ctc);
}

static inline void unpack32_le24(const uint8_t *cdt_rand, __m512i *fa,
                                 __m512i *fb)
{
    const __m512i shuf = _mm512_broadcast_i32x4(_mm_setr_epi8(
        0, 1, 2, -1, 3, 4, 5, -1, 6, 7, 8, -1, 9, 10, 11, -1));
    const __m512i p0 = _mm512_setr_epi32(0, 1, 2, 2, 3, 4, 5, 5, 6, 7, 8,
                                         8, 9, 10, 11, 11);
    const __m512i p1 = _mm512_setr_epi32(4, 5, 6, 6, 7, 8, 9, 9, 10, 11,
                                         12, 12, 13, 14, 15, 15);
    __m512i r0 = _mm512_loadu_si512((const void *)(cdt_rand + 0));
    __m512i r1 = _mm512_loadu_si512((const void *)(cdt_rand + 32));
    *fa = _mm512_shuffle_epi8(_mm512_permutexvar_epi32(p0, r0), shuf);
    *fb = _mm512_shuffle_epi8(_mm512_permutexvar_epi32(p1, r1), shuf);
}

static inline __m512i prefix16_inclusive_epi32(__m512i a)
{
    const __m512i zero = _mm512_setzero_si512();
    a = _mm512_add_epi32(a, _mm512_alignr_epi32(a, zero, 15));
    a = _mm512_add_epi32(a, _mm512_alignr_epi32(a, zero, 14));
    a = _mm512_add_epi32(a, _mm512_alignr_epi32(a, zero, 12));
    return _mm512_add_epi32(a, _mm512_alignr_epi32(a, zero, 8));
}

static inline __m512i pool_indices16_epi32(__mmask16 amb, __m512i *cnt,
                                           __mmask16 *exh, int words)
{
    const __m512i last = _mm512_set1_epi32(words - 1);
    __m512i a = _mm512_maskz_mov_epi32(amb, _mm512_set1_epi32(1));
    __m512i incl = prefix16_inclusive_epi32(a);
    __m512i idx = _mm512_add_epi32(_mm512_sub_epi32(incl, a), *cnt);
    *exh = amb & _mm512_cmpgt_epu32_mask(idx, last);
    *cnt = _mm512_add_epi32(
        *cnt, _mm512_permutexvar_epi32(_mm512_set1_epi32(15), incl));
    return idx;
}

static inline __mmask16 prescan16_z(__m512i f, __m512i top_lo,
                                    __m512i top_hi, __m512i *cnt,
                                    __mmask16 *fz)
{
    __m512i c = _mm512_setzero_si512();
    __mmask16 amb;
    int s;
    *fz = _mm512_cmpeq_epi32_mask(f, _mm512_setzero_si512());
    amb = *fz;
    for (s = RCDT_Z_TOP_PAD / 2; s > 0; s >>= 1) {
        __m512i probe = _mm512_add_epi32(c, _mm512_set1_epi32(s - 1));
        __m512i zt = _mm512_permutex2var_epi32(top_lo, probe, top_hi);
        amb |= _mm512_cmpeq_epi32_mask(f, zt);
        c = _mm512_mask_add_epi32(c, _mm512_cmplt_epu32_mask(f, zt), c,
                                  _mm512_set1_epi32(s));
    }
    *cnt = c;
    return amb;
}

static inline __m512i resolve16_z(__m512i c, __mmask16 amb, __mmask16 fz,
                                  __mmask16 ex, __m512i idx,
                                  __m512i cb_vec, __m512i ctc_vec)
{
    const __m512i one = _mm512_set1_epi32(1);
    __m512i cb_sel = _mm512_mask_permutexvar_epi32(
        _mm512_set1_epi32((1 << RCDT_Z_NONZERO_TOP) - 1), (__mmask16)~ex,
        idx, cb_vec);
    __m512i ctc_sel = _mm512_mask_permutexvar_epi32(
        _mm512_set1_epi32(RCDT_Z_ENTRIES - RCDT_Z_NONZERO_TOP),
        (__mmask16)~ex, idx, ctc_vec);
    __m512i bit = _mm512_and_si512(_mm512_srlv_epi32(cb_sel, c), one);
    __m512i corr = _mm512_mask_blend_epi32(fz, bit, ctc_sel);
    return _mm512_add_epi32(c, _mm512_maskz_mov_epi32(amb, corr));
}

static inline void sampler_sigma2_avx512(int32_t *x_out,
                                         const uint8_t *cdt_rand,
                                         gauss_pool *pool)
{
    const __m512i top_lo = _mm512_load_si512((const void *)RCDT_Z_TOP_LM);
    const __m512i top_hi =
        _mm512_load_si512((const void *)(RCDT_Z_TOP_LM + 16));
    const __m512i cb_vec = _mm512_loadu_si512((const void *)pool->cb);
    const __m512i ctc_vec = _mm512_loadu_si512((const void *)pool->ctc);
    __m512i fa, fb, ca, cb, ida, idb;
    __mmask16 fza, fzb, amba, ambb, exa = 0, exb = 0;
    __m512i cnt = _mm512_set1_epi32((int)pool->cnt_s);

    unpack32_le24(cdt_rand, &fa, &fb);
    amba = prescan16_z(fa, top_lo, top_hi, &ca, &fza);
    ambb = prescan16_z(fb, top_lo, top_hi, &cb, &fzb);
    ida = pool_indices16_epi32(amba, &cnt, &exa, SAMPLE_Y_POOL_S_WORDS);
    idb = pool_indices16_epi32(ambb, &cnt, &exb, SAMPLE_Y_POOL_S_WORDS);
    _mm512_storeu_si512(
        (void *)(x_out + 0),
        resolve16_z(ca, amba, fza, exa, ida, cb_vec, ctc_vec));
    _mm512_storeu_si512(
        (void *)(x_out + 16),
        resolve16_z(cb, ambb, fzb, exb, idb, cb_vec, ctc_vec));
    pool->cnt_s = (uint32_t)_mm512_cvtsi512_si32(cnt);
    pool->exhausted |=
        1u ^ ct_is_zero_u32((uint32_t)exa |
                            ((uint32_t)exb << 16)); /* ct: no branch */
}
#endif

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
#if defined(SHUTTLE_SAMPLER_Y_AVX512)
    gauss_pool_prepare_avx512(p);
#else
    gauss_pool_prepare(p);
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

static inline __m512i exp63_srl32_x8(__m512i v)
{
    return _mm512_maskz_shuffle_epi32(0x5555, v, _MM_PERM_DDBB);
}

static inline __m512i exp63_hi32_x8(__m512i v)
{
    return _mm512_shuffle_epi32(v, _MM_PERM_DDBB);
}

static inline __m512i exp63_mulh3_x8(__m512i a, __m512i ah, __m512i b,
                                     __m512i bh)
{
    __m512i hh = _mm512_mul_epu32(ah, bh);
    __m512i hl = _mm512_mul_epu32(ah, b);
    __m512i lh = _mm512_mul_epu32(a, bh);
    return _mm512_add_epi64(_mm512_add_epi64(hh, exp63_srl32_x8(hl)),
                            exp63_srl32_x8(lh));
}

static inline void exp63_thresh_vec32(uint64_t *thr, const int32_t *x,
                                      const uint8_t *y)
{
    const __m512i i_lo =
        _mm512_set1_epi64((long long)(SHUTTLE_EXP63_I80 & 0xFFFFFFFFu));
    const __m512i i_hi =
        _mm512_set1_epi64((long long)(SHUTTLE_EXP63_I80 >> 32));
    const __m512i rcp_h =
        _mm512_set1_epi64((long long)(SHUTTLE_EXP63_RCP >> 32));
    const __m512i lb_l =
        _mm512_set1_epi64((long long)(SHUTTLE_EXP63_LB & 0xFFFFFFFFu));
    const __m512i lb_h =
        _mm512_set1_epi64((long long)(SHUTTLE_EXP63_LB >> 32));
    const __m512i ceil53 =
        _mm512_set1_epi64((long long)((UINT64_C(1) << 53) - 1u));
    const __m512i jmask = _mm512_set1_epi64(SHUTTLE_EXP63_B - 1);
    const __m512i tab_lo =
        _mm512_loadu_si512((const void *)SHUTTLE_EXP63_T);
    const __m512i tab_hi =
        _mm512_loadu_si512((const void *)(SHUTTLE_EXP63_T + 8));
    __m512i xr[EXP63_VEC_NV], xrh[EXP63_VEC_NV], p[EXP63_VEC_NV];
    __m512i nv[EXP63_VEC_NV], jv[EXP63_VEC_NV];
    int s, k;

    for (s = 0; s < EXP63_VEC_NV; s++) {
        __m512i xv = _mm512_cvtepi32_epi64(
            _mm256_loadu_si256((const __m256i *)(x + 8 * s)));
        __m512i yv = _mm512_cvtepu8_epi64(
            _mm_loadl_epi64((const __m128i *)(y + 8 * s)));
        __m512i num = _mm512_mul_epu32(
            yv, _mm512_add_epi64(yv, _mm512_slli_epi64(xv, 9)));
        __m512i av = _mm512_add_epi64(
            _mm512_slli_epi64(_mm512_mul_epu32(num, i_hi), 12),
            _mm512_srli_epi64(_mm512_mul_epu32(num, i_lo), 20));
        __m512i vv = _mm512_mul_epu32(exp63_hi32_x8(av), rcp_h);
        __m512i mv = _mm512_add_epi64(
            _mm512_srli_epi64(_mm512_add_epi64(vv, ceil53), 53), jmask);
        nv[s] = _mm512_srli_epi64(mv, SHUTTLE_EXP63_BETA);
        jv[s] = _mm512_and_si512(mv, jmask);
        xr[s] = _mm512_add_epi64(
            _mm512_sub_epi64(_mm512_slli_epi64(_mm512_mul_epu32(mv, lb_h),
                                               32 - SHUTTLE_EXP63_BETA),
                             _mm512_slli_epi64(av, 4)),
            _mm512_srli_epi64(_mm512_mul_epu32(mv, lb_l),
                              SHUTTLE_EXP63_BETA));
        xrh[s] = exp63_hi32_x8(xr[s]);
        p[s] = _mm512_set1_epi64(
            (long long)SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE]);
    }

    for (k = SHUTTLE_EXP63_DEGREE - 1; k >= 0; k--) {
        const __m512i ck =
            _mm512_set1_epi64((long long)SHUTTLE_EXP63_C[k]);
        for (s = 0; s < EXP63_VEC_NV; s++) {
            p[s] = _mm512_add_epi64(
                exp63_mulh3_x8(p[s], exp63_hi32_x8(p[s]), xr[s], xrh[s]),
                ck);
        }
    }

    for (s = 0; s < EXP63_VEC_NV; s++) {
        __m512i tv = _mm512_permutex2var_epi64(tab_lo, jv[s], tab_hi);
        __m512i wv = exp63_mulh3_x8(p[s], exp63_hi32_x8(p[s]), tv,
                                    exp63_hi32_x8(tv));
        _mm512_storeu_si512(
            (void *)(thr + 8 * s),
            _mm512_srlv_epi64(_mm512_add_epi64(wv, wv), nv[s]));
    }
}

static inline __m512i prefix8_inclusive_epi64(__m512i a)
{
    const __m512i zero = _mm512_setzero_si512();
    a = _mm512_add_epi64(a, _mm512_alignr_epi64(a, zero, 7));
    a = _mm512_add_epi64(a, _mm512_alignr_epi64(a, zero, 6));
    return _mm512_add_epi64(a, _mm512_alignr_epi64(a, zero, 4));
}

static inline __m512i pool_indices8_epi64(__mmask8 amb, __m512i *cnt,
                                          __mmask8 *exh, int words)
{
    const __m512i last = _mm512_set1_epi64(words - 1);
    __m512i a = _mm512_maskz_mov_epi64(amb, _mm512_set1_epi64(1));
    __m512i incl = prefix8_inclusive_epi64(a);
    __m512i idx = _mm512_add_epi64(_mm512_sub_epi64(incl, a), *cnt);
    *exh = amb & _mm512_cmpgt_epu64_mask(idx, last);
    *cnt = _mm512_add_epi64(
        *cnt, _mm512_permutexvar_epi64(_mm512_set1_epi64(7), incl));
    return idx;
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

    const __m512i pt0 = _mm512_loadu_si512((const void *)(pool->t + 0));
    const __m512i pt1 = _mm512_loadu_si512((const void *)(pool->t + 8));
    const __m512i pt2 = _mm512_loadu_si512((const void *)(pool->t + 16));
    const __m512i pt3 = _mm512_loadu_si512((const void *)(pool->t + 24));
    const __m512i tmask64 = _mm512_set1_epi64(
        (long long)((UINT64_C(1) << SAMPLE_Y_TAIL_POOL_BITS) - 1u));
    const __m512i one64 = _mm512_set1_epi64(1);
    const __m512i bit16 = _mm512_set1_epi64(16);
    __m512i cnt = _mm512_set1_epi64((long long)pool->cnt_t);
    uint32_t acc = 0, foldb = 0, eqb = 0, exb = 0;
    int s;

    for (s = 0; s < EXP63_VEC_NV; s++) {
        __m512i w = _mm512_cvtepu16_epi64(
            _mm_loadu_si128((const __m128i *)(rej + 16 * s)));
        __m512i uh = _mm512_srli_epi64(w, 1);
        __m512i tv = _mm512_loadu_si512((const void *)(thr + 8 * s));
        __m512i th = _mm512_srli_epi64(tv, SAMPLE_Y_TAIL_POOL_BITS);
        __m512i tl = _mm512_and_si512(tv, tmask64);
        __mmask8 eq = _mm512_cmpeq_epi64_mask(uh, th);
        __mmask8 ex = 0;
        __m512i idx =
            pool_indices8_epi64(eq, &cnt, &ex, SAMPLE_Y_POOL_T_WORDS);
        __m512i plo = _mm512_permutex2var_epi64(pt0, idx, pt1);
        __m512i phi = _mm512_permutex2var_epi64(pt2, idx, pt3);
        __m512i pword = _mm512_mask_blend_epi64(
            _mm512_test_epi64_mask(idx, bit16), plo, phi);
        pword = _mm512_maskz_mov_epi64((__mmask8)~ex, pword);
        {
            __mmask8 am = _mm512_cmplt_epu64_mask(uh, th) |
                          (eq & _mm512_cmplt_epu64_mask(pword, tl));
            __mmask8 fm = _mm512_test_epi64_mask(w, one64);
            acc |= (uint32_t)am << (8 * s);
            foldb |= (uint32_t)fm << (8 * s);
            eqb |= (uint32_t)eq << (8 * s);
            exb |= (uint32_t)ex << (8 * s);
        }
    }

    {
        uint32_t accept = acc & ~(zero_m & foldb);
        size_t need = len - *coefcnt;
        int naccept = _mm_popcnt_u32(accept);
        uint32_t eff, cmask;
        int consumed, nwritten;
        unsigned nlo, nhi;
        uint64_t sbits;
        __m512i comp, res, res_lo, res_hi;

        if ((size_t)naccept < need) {
            eff = accept;
            consumed = GAUSS_BATCH;
            nwritten = naccept;
        } else {
            eff =
                _pdep_u32(_bzhi_u32(0xFFFFFFFFu, (unsigned)need), accept);
            consumed = (int)__builtin_ctz(_pdep_u32(
                           1u << ((unsigned)need - 1u), accept)) +
                       1;
            nwritten = (int)need;
        }

        cmask = _bzhi_u32(0xFFFFFFFFu, (unsigned)consumed);
        pool->cnt_t += (uint32_t)_mm_popcnt_u32(eqb & cmask);
        pool->exhausted |= 1u ^ ct_is_zero_u32(exb & cmask);

        comp = _mm512_maskz_compress_epi16((__mmask32)eff, cand);
        sbits = load_le64(signs + (*coefcnt >> 3)) >> (*coefcnt & 7u);
        res = _mm512_mask_sub_epi16(comp, (__mmask32)(uint32_t)sbits,
                                    _mm512_setzero_si512(), comp);
        nlo = (unsigned)nwritten < 16u ? (unsigned)nwritten : 16u;
        nhi = (unsigned)nwritten > 16u ? (unsigned)nwritten - 16u : 0u;
        res_lo = _mm512_cvtepi16_epi32(_mm512_castsi512_si256(res));
        res_hi = _mm512_cvtepi16_epi32(_mm512_extracti64x4_epi64(res, 1));
        _mm512_mask_storeu_epi32(
            r + *coefcnt, (__mmask16)_bzhi_u32(0xFFFFu, nlo), res_lo);
        _mm512_mask_storeu_epi32(
            r + *coefcnt + 16, (__mmask16)_bzhi_u32(0xFFFFu, nhi), res_hi);
        *coefcnt += (size_t)nwritten;
        return consumed;
    }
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
    const __m512i top_lo = _mm512_load_si512((const void *)RCDT_Z_TOP_LM);
    const __m512i top_hi =
        _mm512_load_si512((const void *)(RCDT_Z_TOP_LM + 16));
    const __m512i cb_vec = _mm512_loadu_si512((const void *)pool->cb);
    const __m512i ctc_vec = _mm512_loadu_si512((const void *)pool->ctc);
    __m512i fa, fb, ca, cb, ida, idb, xa32, xb32;
    __mmask16 fza, fzb, amba, ambb, exa = 0, exb = 0;
    __m512i cnt_s = _mm512_set1_epi32((int)pool->cnt_s);

    unpack32_le24(batch, &fa, &fb);
    amba = prescan16_z(fa, top_lo, top_hi, &ca, &fza);
    ambb = prescan16_z(fb, top_lo, top_hi, &cb, &fzb);
    ida = pool_indices16_epi32(amba, &cnt_s, &exa, SAMPLE_Y_POOL_S_WORDS);
    idb = pool_indices16_epi32(ambb, &cnt_s, &exb, SAMPLE_Y_POOL_S_WORDS);
    xa32 = resolve16_z(ca, amba, fza, exa, ida, cb_vec, ctc_vec);
    xb32 = resolve16_z(cb, ambb, fzb, exb, idb, cb_vec, ctc_vec);
    pool->cnt_s = (uint32_t)_mm512_cvtsi512_si32(cnt_s);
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

        const __m512i i_lo = _mm512_set1_epi64(
            (long long)(SHUTTLE_EXP63_I80 & 0xFFFFFFFFu));
        const __m512i i_hi =
            _mm512_set1_epi64((long long)(SHUTTLE_EXP63_I80 >> 32));
        const __m512i rcp_h =
            _mm512_set1_epi64((long long)(SHUTTLE_EXP63_RCP >> 32));
        const __m512i lb_l =
            _mm512_set1_epi64((long long)(SHUTTLE_EXP63_LB & 0xFFFFFFFFu));
        const __m512i lb_h =
            _mm512_set1_epi64((long long)(SHUTTLE_EXP63_LB >> 32));
        const __m512i ceil53 =
            _mm512_set1_epi64((long long)((UINT64_C(1) << 53) - 1u));
        const __m512i jmask = _mm512_set1_epi64(SHUTTLE_EXP63_B - 1);
        const __m512i tab_lo =
            _mm512_loadu_si512((const void *)SHUTTLE_EXP63_T);
        const __m512i tab_hi =
            _mm512_loadu_si512((const void *)(SHUTTLE_EXP63_T + 8));

        __m256i xh[EXP63_VEC_NV];
        __m512i xr[EXP63_VEC_NV], xrh[EXP63_VEC_NV], p[EXP63_VEC_NV];
        __m512i nv[EXP63_VEC_NV], jv[EXP63_VEC_NV];
        int s, k;

        xh[0] = _mm512_castsi512_si256(xa32);
        xh[1] = _mm512_extracti64x4_epi64(xa32, 1);
        xh[2] = _mm512_castsi512_si256(xb32);
        xh[3] = _mm512_extracti64x4_epi64(xb32, 1);

        for (s = 0; s < EXP63_VEC_NV; s++) {
            __m512i xv = _mm512_cvtepi32_epi64(xh[s]);
            __m512i yv = _mm512_cvtepu8_epi64(
                _mm_loadl_epi64((const __m128i *)(yp + 8 * s)));
            __m512i num = _mm512_mul_epu32(
                yv, _mm512_add_epi64(yv, _mm512_slli_epi64(xv, 9)));
            __m512i av = _mm512_add_epi64(
                _mm512_slli_epi64(_mm512_mul_epu32(num, i_hi), 12),
                _mm512_srli_epi64(_mm512_mul_epu32(num, i_lo), 20));
            __m512i vv = _mm512_mul_epu32(exp63_hi32_x8(av), rcp_h);
            __m512i mv = _mm512_add_epi64(
                _mm512_srli_epi64(_mm512_add_epi64(vv, ceil53), 53),
                jmask);
            nv[s] = _mm512_srli_epi64(mv, SHUTTLE_EXP63_BETA);
            jv[s] = _mm512_and_si512(mv, jmask);
            xr[s] = _mm512_add_epi64(
                _mm512_sub_epi64(
                    _mm512_slli_epi64(_mm512_mul_epu32(mv, lb_h),
                                      32 - SHUTTLE_EXP63_BETA),
                    _mm512_slli_epi64(av, 4)),
                _mm512_srli_epi64(_mm512_mul_epu32(mv, lb_l),
                                  SHUTTLE_EXP63_BETA));
            xrh[s] = exp63_hi32_x8(xr[s]);
            p[s] = _mm512_set1_epi64(
                (long long)SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE]);
        }

        for (k = SHUTTLE_EXP63_DEGREE - 1; k >= 0; k--) {
            const __m512i ck =
                _mm512_set1_epi64((long long)SHUTTLE_EXP63_C[k]);
            for (s = 0; s < EXP63_VEC_NV; s++) {
                p[s] = _mm512_add_epi64(
                    exp63_mulh3_x8(p[s], exp63_hi32_x8(p[s]), xr[s],
                                   xrh[s]),
                    ck);
            }
        }

        {
            const __m512i pt0 =
                _mm512_loadu_si512((const void *)(pool->t + 0));
            const __m512i pt1 =
                _mm512_loadu_si512((const void *)(pool->t + 8));
            const __m512i pt2 =
                _mm512_loadu_si512((const void *)(pool->t + 16));
            const __m512i pt3 =
                _mm512_loadu_si512((const void *)(pool->t + 24));
            const __m512i tmask64 = _mm512_set1_epi64((
                long long)((UINT64_C(1) << SAMPLE_Y_TAIL_POOL_BITS) - 1u));
            const __m512i one64 = _mm512_set1_epi64(1);
            const __m512i bit16 = _mm512_set1_epi64(16);
            __m512i cnt_t = _mm512_set1_epi64((long long)pool->cnt_t);
            uint32_t acc = 0, foldb = 0, eqb = 0, exb_t = 0;

            for (s = 0; s < EXP63_VEC_NV; s++) {
                __m512i ttab =
                    _mm512_permutex2var_epi64(tab_lo, jv[s], tab_hi);
                __m512i wv = exp63_mulh3_x8(p[s], exp63_hi32_x8(p[s]),
                                            ttab, exp63_hi32_x8(ttab));
                __m512i tv =
                    _mm512_srlv_epi64(_mm512_add_epi64(wv, wv), nv[s]);
                __m512i w = _mm512_cvtepu16_epi64(
                    _mm_loadu_si128((const __m128i *)(rej + 16 * s)));
                __m512i uh = _mm512_srli_epi64(w, 1);
                __m512i th =
                    _mm512_srli_epi64(tv, SAMPLE_Y_TAIL_POOL_BITS);
                __m512i tl = _mm512_and_si512(tv, tmask64);
                __mmask8 eq = _mm512_cmpeq_epi64_mask(uh, th);
                __mmask8 ex = 0;
                __m512i idx = pool_indices8_epi64(eq, &cnt_t, &ex,
                                                  SAMPLE_Y_POOL_T_WORDS);
                __m512i plo = _mm512_permutex2var_epi64(pt0, idx, pt1);
                __m512i phi = _mm512_permutex2var_epi64(pt2, idx, pt3);
                __m512i pword = _mm512_mask_blend_epi64(
                    _mm512_test_epi64_mask(idx, bit16), plo, phi);
                __mmask8 am, fm;
                pword = _mm512_maskz_mov_epi64((__mmask8)~ex, pword);
                am = _mm512_cmplt_epu64_mask(uh, th) |
                     (eq & _mm512_cmplt_epu64_mask(pword, tl));
                fm = _mm512_test_epi64_mask(w, one64);
                acc |= (uint32_t)am << (8 * s);
                foldb |= (uint32_t)fm << (8 * s);
                eqb |= (uint32_t)eq << (8 * s);
                exb_t |= (uint32_t)ex << (8 * s);
            }

            {
                uint32_t accept = acc & ~(zero_m & foldb);
                size_t need = len - *coefcnt;
                int naccept = _mm_popcnt_u32(accept);
                uint32_t eff, cmask;
                int consumed, nwritten;
                unsigned nlo, nhi;
                uint64_t sbits;
                __m512i comp, res, res_lo, res_hi;

                if ((size_t)naccept < need) {
                    eff = accept;
                    consumed = GAUSS_BATCH;
                    nwritten = naccept;
                } else {
                    eff = _pdep_u32(_bzhi_u32(0xFFFFFFFFu, (unsigned)need),
                                    accept);
                    consumed = (int)__builtin_ctz(_pdep_u32(
                                   1u << ((unsigned)need - 1u), accept)) +
                               1;
                    nwritten = (int)need;
                }

                cmask = _bzhi_u32(0xFFFFFFFFu, (unsigned)consumed);
                pool->cnt_t += (uint32_t)_mm_popcnt_u32(eqb & cmask);
                pool->exhausted |= 1u ^ ct_is_zero_u32(exb_t & cmask);

                comp = _mm512_maskz_compress_epi16((__mmask32)eff, cand);
                sbits =
                    load_le64(signs + (*coefcnt >> 3)) >> (*coefcnt & 7u);
                res =
                    _mm512_mask_sub_epi16(comp, (__mmask32)(uint32_t)sbits,
                                          _mm512_setzero_si512(), comp);
                nlo = (unsigned)nwritten < 16u ? (unsigned)nwritten : 16u;
                nhi = (unsigned)nwritten > 16u ? (unsigned)nwritten - 16u
                                               : 0u;
                res_lo =
                    _mm512_cvtepi16_epi32(_mm512_castsi512_si256(res));
                res_hi = _mm512_cvtepi16_epi32(
                    _mm512_extracti64x4_epi64(res, 1));
                _mm512_mask_storeu_epi32(
                    r + *coefcnt, (__mmask16)_bzhi_u32(0xFFFFu, nlo),
                    res_lo);
                _mm512_mask_storeu_epi32(
                    r + *coefcnt + 16, (__mmask16)_bzhi_u32(0xFFFFu, nhi),
                    res_hi);
                *coefcnt += (size_t)nwritten;
                return consumed;
            }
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
            uint32_t w16 = load_le16(
                rej + (size_t)SAMPLE_Y_TAIL_FRESH_BYTES * (size_t)j);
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
        sampler_sigma2(x, batch, pool);
        sampler_thresh63_batch(thr, x, batch + SAMPLE_Y_CDT_RAND_BYTES);
        return gauss_finalize_batch(
            r, coefcnt, len, x, batch + SAMPLE_Y_CDT_RAND_BYTES, thr,
            batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES, signs,
            pool);
    }
#    endif
}
#endif
