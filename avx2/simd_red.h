/*
 * avx2/simd_red.h -- AVX2 (ymm, 8x int32) vector mirrors of the scalar
 * scheme-domain reductions in reduce.c, plus the small mod-q / mod-H_h
 * folds used by the rounding/hint/norm hot paths.
 *
 * Every routine here is a LANE-WISE BIT-EXACT mirror of its scalar
 * counterpart (reduce.c reduce32 / caddq / freeze / reduce_mod_2q; the
 * rounding.c bmodpm_q / highbits_reduced / addmod_Hh / centermod_Hh;
 * poly.c poly_sqnorm centering).  The arithmetic is the SAME Barrett
 * reciprocal (BARRETT_SH=46, REC=floor(2^46/d)) and the SAME masked
 * corrections, so the AVX2 result equals the scalar result for every
 * int32 input -- this is what keeps the avx2 fork byte-exact to ref.
 *
 * CT discipline: branchless throughout (compare -> all-ones mask -> AND
 * with the modulus -> add/sub).  No idiv, no `% const`, no float.  Pure
 * AVX2/BMI2 (ymm only); -mno-avx512f keeps it zmm-free.
 *
 * Only the avx2 poly.c / rounding.c forks include this (guarded by
 * SHUTTLE_ROUNDING_SIMD / USE_AVX2_NTT); the ref build never sees it.
 */
#ifndef SHUTTLE_SIMD_RED_H
#define SHUTTLE_SIMD_RED_H

#include <immintrin.h>
#include <stdint.h>

#include "params.h"          /* Q, DQ, ALPHA_H, HH */
#include "rounding_consts.h" /* LOG2_ALPHA_H (the alpha_h shift) */

/* ---- width-abstracting aliases so the rounding.c hint/lift loops are
 * written ONCE and compile to ymm here / zmm in the avx512 fork.  SIMD_W =
 * int32 lanes per vector. ---- */
typedef __m256i simdv;
#define SIMD_W 8
#define simdv_load(p) _mm256_loadu_si256((const __m256i *)(p))
#define simdv_store(p, v) _mm256_storeu_si256((__m256i *)(p), (v))
#define simdv_set1(x) _mm256_set1_epi32(x)
#define simdv_setzero() _mm256_setzero_si256()
#define simdv_add(a, b) _mm256_add_epi32((a), (b))
#define simdv_sub(a, b) _mm256_sub_epi32((a), (b))
#define simdv_and(a, b) _mm256_and_si256((a), (b))
#define simdv_xor(a, b) _mm256_xor_si256((a), (b))
#define simdv_slli(a, n) _mm256_slli_epi32((a), (n))
#define simdv_srai(a, n) _mm256_srai_epi32((a), (n))
#define simdv_srli(a, n) _mm256_srli_epi32((a), (n))
#define simdv_mullo(a, b) _mm256_mullo_epi32((a), (b))

#define SIMD_SBARRETT_Q_SH 44
#define SIMD_SBARRETT_Q_M \
    ((int32_t)(((int64_t)1 << SIMD_SBARRETT_Q_SH) / (int64_t)Q))
#define SIMD_SBARRETT_Q_RND_M                                            \
    ((int32_t)((((int64_t)1 << SIMD_SBARRETT_Q_SH) + (int64_t)(Q / 2)) / \
               (int64_t)Q))
#define SIMD_SBARRETT_2Q_SH 45
#define SIMD_SBARRETT_2Q_M \
    ((int32_t)(((int64_t)1 << SIMD_SBARRETT_2Q_SH) / (int64_t)DQ))

/* Signed Barrett floor reduction mod d in [0, d) for all int32 a.
 * High 32 bits of each int64 product are shifted right by (SH - 32)
 * using 32-bit arithmetic shift, which is exact for 32 <= SH < 64. */
static inline __m256i simd_sbarrett_pos(__m256i a, int32_t d, int32_t M,
                                        int sh_hi)
{
    const __m256i vm = _mm256_set1_epi32(M);
    const __m256i vd = _mm256_set1_epi32(d);
    const __m256i vdm1 = _mm256_set1_epi32(d - 1);
    const __m128i vsh = _mm_cvtsi32_si128(sh_hi);
    __m256i pe = _mm256_mul_epi32(a, vm);
    __m256i ao = _mm256_srli_epi64(a, 32);
    __m256i po = _mm256_mul_epi32(ao, vm);
    __m256i qe = _mm256_srli_epi64(_mm256_sra_epi32(pe, vsh), 32);
    __m256i qo = _mm256_sra_epi32(po, vsh);
    __m256i qh = _mm256_blend_epi32(qe, qo, 0xAA);
    __m256i r = _mm256_sub_epi32(a, _mm256_mullo_epi32(qh, vd));
    __m256i mlt = _mm256_srai_epi32(r, 31);
    r = _mm256_add_epi32(r, _mm256_and_si256(mlt, vd));
    __m256i mge = _mm256_cmpgt_epi32(r, vdm1);
    return _mm256_sub_epi32(r, _mm256_and_si256(mge, vd));
}

/* freeze: standard representative in [0,Q). */
static inline __m256i simd_freeze(__m256i a)
{
    return simd_sbarrett_pos(a, (int32_t)Q, SIMD_SBARRETT_Q_M,
                             SIMD_SBARRETT_Q_SH - 32);
}

/* reduce_mod_2q: canonical residue in [0,2Q). */
static inline __m256i simd_reduce_mod_2q(__m256i a)
{
    return simd_sbarrett_pos(a, (int32_t)DQ, SIMD_SBARRETT_2Q_M,
                             SIMD_SBARRETT_2Q_SH - 32);
}

/* caddq2: add 2Q to negative lanes (valid for [-2Q, 2Q) -> [0, 2Q)). */
static inline __m256i simd_caddq2(__m256i a)
{
    __m256i mlt = _mm256_srai_epi32(a, 31);
    return _mm256_add_epi32(a,
                            _mm256_and_si256(mlt, _mm256_set1_epi32(DQ)));
}

/* bmodpm_q: centered residue mod q in [-(Q-1)/2, (Q-1)/2]. */
static inline __m256i simd_bmodpm_q(__m256i a)
{
    const __m256i vm = _mm256_set1_epi32(SIMD_SBARRETT_Q_RND_M);
    const __m256i vhalf =
        _mm256_set1_epi64x((long long)1 << (SIMD_SBARRETT_Q_SH - 1));
    const __m256i vq = _mm256_set1_epi32((int)Q);
    const __m256i hi = _mm256_set1_epi32((int)((Q - 1) / 2));
    const __m256i nhi = _mm256_set1_epi32(-(int)((Q - 1) / 2));
    __m256i pe = _mm256_add_epi64(_mm256_mul_epi32(a, vm), vhalf);
    __m256i ao = _mm256_srli_epi64(a, 32);
    __m256i po = _mm256_add_epi64(_mm256_mul_epi32(ao, vm), vhalf);
    __m256i qe = _mm256_srli_epi64(
        _mm256_srai_epi32(pe, SIMD_SBARRETT_Q_SH - 32), 32);
    __m256i qo = _mm256_srai_epi32(po, SIMD_SBARRETT_Q_SH - 32);
    __m256i qh = _mm256_blend_epi32(qe, qo, 0xAA);
    __m256i r = _mm256_sub_epi32(a, _mm256_mullo_epi32(qh, vq));
    __m256i mgt = _mm256_cmpgt_epi32(r, hi);
    r = _mm256_sub_epi32(r, _mm256_and_si256(mgt, vq));
    __m256i mlt = _mm256_cmpgt_epi32(nhi, r);
    return _mm256_add_epi32(r, _mm256_and_si256(mlt, vq));
}

/* Round-half-up (ties toward +inf) division by alpha via magic reciprocal.
 * On |v| < 2^20 the biased numerator is strictly positive, so logical
 * right shift is identical to arithmetic right shift. */
static inline __m256i simd_round_div_hup(__m256i v, int32_t rcp2,
                                         int shift, int64_t bias,
                                         int32_t koff)
{
    const __m256i vr2 = _mm256_set1_epi32(rcp2);
    const __m256i vbias = _mm256_set1_epi64x((long long)bias);
    const __m256i vkoff = _mm256_set1_epi32(koff);
    const __m128i vsh = _mm_cvtsi32_si128(shift);
    __m256i pe = _mm256_add_epi64(_mm256_mul_epi32(v, vr2), vbias);
    __m256i vo = _mm256_srli_epi64(v, 32);
    __m256i po = _mm256_add_epi64(_mm256_mul_epi32(vo, vr2), vbias);
    pe = _mm256_srl_epi64(pe, vsh);
    po = _mm256_srl_epi64(po, vsh);
    __m256i q = _mm256_blend_epi32(pe, _mm256_slli_epi64(po, 32), 0xAA);
    return _mm256_sub_epi32(q, vkoff);
}

/* highbits_reduced: round-to-nearest /alpha_h then fold into [0,H_h).
 * x in [0,2q), ALPHA_H a power of two.  Mirrors rounding.c. */
static inline __m256i simd_highbits_reduced(__m256i x)
{
    __m256i b = _mm256_add_epi32(x, _mm256_set1_epi32((int)ALPHA_H >> 1));
    b = _mm256_srli_epi32(b, LOG2_ALPHA_H);
    const __m256i vhh = _mm256_set1_epi32((int)HH);
    /* b >= HH ? b - HH : b  (b in [0,HH], so unsigned == signed cmp) */
    __m256i mge =
        _mm256_cmpgt_epi32(b, _mm256_sub_epi32(vhh, _mm256_set1_epi32(1)));
    return _mm256_sub_epi32(b, _mm256_and_si256(mge, vhh));
}

/* addmod_Hh: x in [0,2*H_h) -> [0,H_h) by one masked subtract. */
static inline __m256i simd_addmod_Hh(__m256i x)
{
    const __m256i vhh = _mm256_set1_epi32((int)HH);
    __m256i mge =
        _mm256_cmpgt_epi32(x, _mm256_sub_epi32(vhh, _mm256_set1_epi32(1)));
    return _mm256_sub_epi32(x, _mm256_and_si256(mge, vhh));
}

/* centermod_Hh: x in (-H_h, H_h) -> [0,H_h) by one masked add (x<0 ->
 * +H_h). */
static inline __m256i simd_centermod_Hh(__m256i x)
{
    __m256i m = _mm256_srai_epi32(x, 31); /* -1 if x<0 */
    return _mm256_add_epi32(
        x, _mm256_and_si256(m, _mm256_set1_epi32((int)HH)));
}

/* simd_freeze_pack16: freeze 16 int32 coeffs (two ymm) to [0,q) and pack
 * them as 16 uint16 at dst.  Each freeze is bit-exact to scalar freeze,
 * and the values are in [0,q) < 2^16 so packus is lossless.  The packus
 * lane interleave is undone by a 0xD8 quadword permute. */
static inline void simd_freeze_pack16(uint16_t *dst, __m256i a, __m256i b)
{
    __m256i fa = simd_freeze(a);
    __m256i fb = simd_freeze(b);
    __m256i pk = _mm256_packus_epi32(fa, fb); /* lane-interleaved u16   */
    pk = _mm256_permute4x64_epi64(pk, 0xD8);  /* fix to linear order    */
    _mm256_storeu_si256((__m256i *)dst, pk);
}

/* simd_poly16_negate: in-place a[k] = subm16(0, a[k]) over N uint16 coeffs
 * in canonical [0,q).  subm16(0,z) = (z==0)? 0 : q-z; vectorized as q-z
 * with the z==0 lanes masked back to 0 (16x uint16 / ymm).  Bit-exact to
 * the scalar subm16(0,.). */
static inline void simd_poly16_negate(uint16_t *a, unsigned n)
{
    const __m256i vq = _mm256_set1_epi16((short)Q);
    const __m256i vz = _mm256_setzero_si256();
    unsigned k;
    for (k = 0; k < n; k += 16) {
        __m256i z = _mm256_loadu_si256((const __m256i *)&a[k]);
        __m256i qmz = _mm256_sub_epi16(vq, z);        /* q - z          */
        __m256i iszero = _mm256_cmpeq_epi16(z, vz);   /* -1 where z==0  */
        __m256i r = _mm256_andnot_si256(iszero, qmz); /* 0 if z==0     */
        _mm256_storeu_si256((__m256i *)&a[k], r);
    }
}

/* simd_widen_u16_to_i32: t[k] = (int32_t)a[k] over n uint16 -> int32. */
static inline void simd_widen_u16_to_i32(int32_t *t, const uint16_t *a,
                                         unsigned n)
{
    unsigned k;
    for (k = 0; k < n; k += 8) {
        __m128i lo = _mm_loadu_si128((const __m128i *)&a[k]);
        __m256i w = _mm256_cvtepu16_epi32(lo);
        _mm256_storeu_si256((__m256i *)&t[k], w);
    }
}

/* simd_freeze_pack: freeze 16 int32 coeffs at src to [0,q) and store as 16
 * uint16 at dst.  Width-abstracted entry so poly_to_ntt_dom is one source
 * across both forks (avx2: two ymm; avx512: one zmm). */
static inline void simd_freeze_pack(uint16_t *dst, const int32_t *src)
{
    simd_freeze_pack16(dst, _mm256_loadu_si256((const __m256i *)src),
                       _mm256_loadu_si256((const __m256i *)(src + 8)));
}

/* horizontal sum of an int64x4 ymm into a scalar int64. */
static inline int64_t simd_hsum_epi64(__m256i v)
{
    __m128i lo = _mm256_castsi256_si128(v);
    __m128i hi = _mm256_extracti128_si256(v, 1);
    __m128i s = _mm_add_epi64(lo, hi);
    int64_t a = (int64_t)_mm_extract_epi64(s, 0);
    int64_t b = (int64_t)_mm_extract_epi64(s, 1);
    return a + b;
}

/* simd_sub_modq_u16: dst[k] = (b[k] - agen[k]) mod q in [0, q) as uint16,
 * for b[k] - agen[k] in (-q, 3q). */
static inline void simd_sub_modq_u16(uint16_t *dst, const int32_t *b,
                                     const uint16_t *agen, unsigned n)
{
    const __m256i vq = _mm256_set1_epi32((int)Q);
    const __m256i vqm1 = _mm256_set1_epi32((int)Q - 1);
    unsigned k;
    for (k = 0; k < n; k += 16) {
        __m256i vb0 = _mm256_loadu_si256((const __m256i *)&b[k]);
        __m256i va0 = _mm256_cvtepu16_epi32(
            _mm_loadu_si128((const __m128i *)&agen[k]));
        __m256i d0 = _mm256_sub_epi32(vb0, va0);
        __m256i r0 = _mm256_add_epi32(
            d0, _mm256_and_si256(_mm256_srai_epi32(d0, 31), vq));
        r0 = _mm256_sub_epi32(
            r0, _mm256_and_si256(_mm256_cmpgt_epi32(r0, vqm1), vq));
        r0 = _mm256_sub_epi32(
            r0, _mm256_and_si256(_mm256_cmpgt_epi32(r0, vqm1), vq));

        __m256i vb1 = _mm256_loadu_si256((const __m256i *)&b[k + 8]);
        __m256i va1 = _mm256_cvtepu16_epi32(
            _mm_loadu_si128((const __m128i *)&agen[k + 8]));
        __m256i d1 = _mm256_sub_epi32(vb1, va1);
        __m256i r1 = _mm256_add_epi32(
            d1, _mm256_and_si256(_mm256_srai_epi32(d1, 31), vq));
        r1 = _mm256_sub_epi32(
            r1, _mm256_and_si256(_mm256_cmpgt_epi32(r1, vqm1), vq));
        r1 = _mm256_sub_epi32(
            r1, _mm256_and_si256(_mm256_cmpgt_epi32(r1, vqm1), vq));

        __m256i pk = _mm256_packus_epi32(r0, r1);
        pk = _mm256_permute4x64_epi64(pk, 0xD8);
        _mm256_storeu_si256((__m256i *)&dst[k], pk);
    }
}

/* simd_commit_split_poly: split comY in [0, 2q) into highbits (comY_h) and
 * optional low bit (comY_0 != NULL, only slot 0 can be nonzero). */
static inline void simd_commit_split_poly(int32_t *comY_0, int32_t *comY_h,
                                          const int32_t *comY, unsigned n)
{
    const __m256i vone = _mm256_set1_epi32(1);
    unsigned k;
    if (comY_0 != NULL) {
        for (k = 0; k < n; k += 8) {
            __m256i w = _mm256_loadu_si256((const __m256i *)&comY[k]);
            _mm256_storeu_si256((__m256i *)&comY_0[k],
                                _mm256_and_si256(w, vone));
            _mm256_storeu_si256((__m256i *)&comY_h[k],
                                simd_highbits_reduced(w));
        }
    } else {
        for (k = 0; k < n; k += 8) {
            __m256i w = _mm256_loadu_si256((const __m256i *)&comY[k]);
            _mm256_storeu_si256((__m256i *)&comY_h[k],
                                simd_highbits_reduced(w));
        }
    }
}

/* Input ranges of the fused signer hint below.  comY is the lift output
 * in [0,2q).  z2 is the e-part of the compressed IRS response: every IRS
 * transition moves a coefficient of y by at most SIGN_SK_MAX, so
 * |z2| <= SIGN_Z_MAX < q and comY - 2*z2 lies in (-2q, 4q).  The UseHint
 * numerator (comY_h*alpha_h + bit - wt) >> 1 lies in [-q, q) because
 * H_h*alpha_h == 2(q-1).  On these ranges the mod-2q and the centered
 * mod-q reductions are exact with conditional adds and subtracts. */
#define SIGN_SK_MAX_SE                                            \
    ((ALPHA_S * BS_ENC) > (ALPHA_E * BE_ENC) ? (ALPHA_S * BS_ENC) \
                                             : (ALPHA_E * BE_ENC))
#define SIGN_SK_MAX (ALPHA_1 > SIGN_SK_MAX_SE ? ALPHA_1 : SIGN_SK_MAX_SE)
#define SIGN_Z_MAX \
    (WIDE_K * WIDE_RCDT_LEN + WIDE_K - 1 + TAU * SIGN_SK_MAX)
_Static_assert(SIGN_Z_MAX < Q, "|z2| < q");
_Static_assert((int64_t)HH *ALPHA_H == 2 * ((int64_t)Q - 1),
               "H_h * alpha_h == 2(q-1)");

/* x in (-2q, 4q) -> x mod 2q in [0, 2q). */
static inline __m256i simd_mod_2q_narrow(__m256i x)
{
    const __m256i vdq = _mm256_set1_epi32((int)DQ);
    const __m256i vdqm1 = _mm256_set1_epi32((int)DQ - 1);
    x = _mm256_add_epi32(x,
                         _mm256_and_si256(_mm256_srai_epi32(x, 31), vdq));
    return _mm256_sub_epi32(
        x, _mm256_and_si256(_mm256_cmpgt_epi32(x, vdqm1), vdq));
}

/* x in [-q, q) -> centered residue mod q in [-(q-1)/2, (q-1)/2]. */
static inline __m256i simd_pm_q_narrow(__m256i x)
{
    const __m256i vq = _mm256_set1_epi32((int)Q);
    const __m256i hi = _mm256_set1_epi32((int)((Q - 1) / 2));
    const __m256i nhi = _mm256_set1_epi32(-(int)((Q - 1) / 2));
    x = _mm256_sub_epi32(x,
                         _mm256_and_si256(_mm256_cmpgt_epi32(x, hi), vq));
    return _mm256_add_epi32(
        x, _mm256_and_si256(_mm256_cmpgt_epi32(nhi, x), vq));
}

/* Fused signer MakeHint + UseHint + z2p squared-norm accumulation for one
 * commitment polynomial slot (p0 != 0 for slot 0 where c0 = LSB(z0 - c)).
 */
static inline int64_t simd_sign_hint_z2p_poly(
    int32_t *hint, int32_t *z2p, const int32_t *comY,
    const int32_t *comY_h, const int32_t *z2, const int32_t *z0,
    const int32_t *c, unsigned n, int p0)
{
    const __m256i vone = _mm256_set1_epi32(1);
    const __m256i vmask32 = _mm256_set1_epi64x(0xFFFFFFFFLL);
    __m256i acc = _mm256_setzero_si256();
    unsigned k;
    for (k = 0; k < n; k += 16) {
        __m256i w0 = _mm256_loadu_si256((const __m256i *)&comY[k]);
        __m256i w1 = _mm256_loadu_si256((const __m256i *)&comY[k + 8]);
        __m256i z2_0 = _mm256_loadu_si256((const __m256i *)&z2[k]);
        __m256i z2_1 = _mm256_loadu_si256((const __m256i *)&z2[k + 8]);
        __m256i wt0 = simd_mod_2q_narrow(
            _mm256_sub_epi32(w0, _mm256_slli_epi32(z2_0, 1)));
        __m256i wt1 = simd_mod_2q_narrow(
            _mm256_sub_epi32(w1, _mm256_slli_epi32(z2_1, 1)));
        __m256i hbw0 = _mm256_loadu_si256((const __m256i *)&comY_h[k]);
        __m256i hbw1 = _mm256_loadu_si256((const __m256i *)&comY_h[k + 8]);
        __m256i hbwt0 = simd_highbits_reduced(wt0);
        __m256i hbwt1 = simd_highbits_reduced(wt1);
        _mm256_storeu_si256(
            (__m256i *)&hint[k],
            simd_centermod_Hh(_mm256_sub_epi32(hbw0, hbwt0)));
        _mm256_storeu_si256(
            (__m256i *)&hint[k + 8],
            simd_centermod_Hh(_mm256_sub_epi32(hbw1, hbwt1)));

        __m256i app0 = _mm256_slli_epi32(hbw0, LOG2_ALPHA_H);
        __m256i app1 = _mm256_slli_epi32(hbw1, LOG2_ALPHA_H);
        if (p0) {
            __m256i d0 = _mm256_sub_epi32(
                _mm256_loadu_si256((const __m256i *)&z0[k]),
                _mm256_loadu_si256((const __m256i *)&c[k]));
            __m256i d1 = _mm256_sub_epi32(
                _mm256_loadu_si256((const __m256i *)&z0[k + 8]),
                _mm256_loadu_si256((const __m256i *)&c[k + 8]));
            app0 = _mm256_add_epi32(app0, _mm256_and_si256(d0, vone));
            app1 = _mm256_add_epi32(app1, _mm256_and_si256(d1, vone));
        }
        __m256i r0 = simd_pm_q_narrow(
            _mm256_srai_epi32(_mm256_sub_epi32(app0, wt0), 1));
        __m256i r1 = simd_pm_q_narrow(
            _mm256_srai_epi32(_mm256_sub_epi32(app1, wt1), 1));
        if (z2p != NULL) {
            _mm256_storeu_si256((__m256i *)&z2p[k], r0);
            _mm256_storeu_si256((__m256i *)&z2p[k + 8], r1);
        }
        __m256i r16 = _mm256_packs_epi32(r0, r1);
        __m256i sq = _mm256_madd_epi16(r16, r16);
        __m256i lo = _mm256_and_si256(sq, vmask32);
        __m256i hi = _mm256_srli_epi64(sq, 32);
        acc = _mm256_add_epi64(acc, _mm256_add_epi64(lo, hi));
    }
    return simd_hsum_epi64(acc);
}

/* Branchless exact count of zero int32 coefficients over n (multiple of 8)
 * slots.  vpcmpeqd yields -1 on zero lanes and 0 otherwise, so subtracting
 * the mask increments the per-lane counter by 1 on each zero coefficient.
 */
static inline uint32_t simd_poly_zero_count(const int32_t *a,
                                            unsigned int n)
{
    const __m256i vz = _mm256_setzero_si256();
    __m256i acc = _mm256_setzero_si256();
    unsigned int k;
    for (k = 0; k < n; k += 8) {
        __m256i v = _mm256_loadu_si256((const __m256i *)&a[k]);
        acc = _mm256_sub_epi32(acc, _mm256_cmpeq_epi32(v, vz));
    }
    {
        __m128i s = _mm_add_epi32(_mm256_castsi256_si128(acc),
                                  _mm256_extracti128_si256(acc, 1));
        s = _mm_add_epi32(s, _mm_srli_si128(s, 8));
        s = _mm_add_epi32(s, _mm_srli_si128(s, 4));
        return (uint32_t)_mm_cvtsi128_si32(s);
    }
}

#endif /* SHUTTLE_SIMD_RED_H */
