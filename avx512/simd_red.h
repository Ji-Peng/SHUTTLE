/*
 * avx512/simd_red.h -- AVX-512 (zmm, 16x int32) vector mirrors of the
 * scalar scheme-domain reductions in reduce.c, plus the small mod-q /
 * mod-H_h folds used by the rounding/hint/norm hot paths.
 *
 * Bit-exact lane-wise mirror of the scalar reduce.c / rounding.c / poly.c
 * helpers (same Barrett reciprocal BARRETT_SH=46, REC=floor(2^46/d), same
 * masked corrections), so the avx512 fork stays byte-exact to ref.  Uses
 * native AVX-512 mask compares (vpcmpud / vpcmpd) for the branchless
 * corrections.  CT: no idiv, no `% const`, no float.  AVX-512F/BW/DQ/VL.
 *
 * Only the avx512 poly.c / rounding.c forks include this (guarded by
 * SHUTTLE_ROUNDING_SIMD / USE_AVX512_NTT); the ref build never sees it.
 */
#ifndef SHUTTLE_SIMD_RED_H
#define SHUTTLE_SIMD_RED_H

#include <immintrin.h>
#include <stdint.h>

#include "params.h"          /* Q, DQ, ALPHA_H, HH */
#include "poly.h"            /* poly (signer z1 norm) */
#include "rounding_consts.h" /* LOG2_ALPHA_H (the alpha_h shift) */

/* ---- width-abstracting aliases so the rounding.c hint/lift loops are
 * written ONCE and compile to zmm here / ymm in the avx2 fork.  SIMD_W =
 * int32 lanes per vector. ---- */
typedef __m512i simdv;
#define SIMD_W 16
#define simdv_load(p) _mm512_loadu_si512((const void *)(p))
#define simdv_store(p, v) _mm512_storeu_si512((void *)(p), (v))
#define simdv_set1(x) _mm512_set1_epi32(x)
#define simdv_setzero() _mm512_setzero_si512()
#define simdv_add(a, b) _mm512_add_epi32((a), (b))
#define simdv_sub(a, b) _mm512_sub_epi32((a), (b))
#define simdv_and(a, b) _mm512_and_si512((a), (b))
#define simdv_xor(a, b) _mm512_xor_si512((a), (b))
#define simdv_slli(a, n) _mm512_slli_epi32((a), (n))
#define simdv_srai(a, n) _mm512_srai_epi32((a), (n))
#define simdv_srli(a, n) _mm512_srli_epi32((a), (n))
#define simdv_mullo(a, b) _mm512_mullo_epi32((a), (b))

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
 * M = floor(2^SH / d) fits in positive int32, so a*M fits in int64.
 * For a >= 0: floor(a*M / 2^SH) in [floor(a/d)-1, floor(a/d)] -> r in [0,
 * 2d). For a < 0:  floor(a*M / 2^SH) in [floor(a/d), floor(a/d)+1] -> r in
 * [-d, d). One conditional add and one conditional subtract yield
 * canonical [0, d). */
static inline __m512i simd_sbarrett_pos(__m512i a, int32_t d, int32_t M,
                                        int sh_hi)
{
    const __m512i vm = _mm512_set1_epi32(M);
    const __m512i vd = _mm512_set1_epi32(d);
    const __m128i vsh = _mm_cvtsi32_si128(sh_hi);
    __m512i pe = _mm512_mul_epi32(a, vm);
    __m512i ao = _mm512_srli_epi64(a, 32);
    __m512i po = _mm512_mul_epi32(ao, vm);
    __m512i qe = _mm512_srli_epi64(_mm512_sra_epi32(pe, vsh), 32);
    __m512i qo = _mm512_sra_epi32(po, vsh);
    __m512i qh = _mm512_mask_blend_epi32(0xAAAA, qe, qo);
    __m512i r = _mm512_sub_epi32(a, _mm512_mullo_epi32(qh, vd));
    __mmask16 lt = _mm512_cmplt_epi32_mask(r, _mm512_setzero_si512());
    r = _mm512_mask_add_epi32(r, lt, r, vd);
    __mmask16 ge = _mm512_cmpge_epi32_mask(r, vd);
    return _mm512_mask_sub_epi32(r, ge, r, vd);
}

static inline __m512i simd_freeze(__m512i a)
{
    return simd_sbarrett_pos(a, (int32_t)Q, SIMD_SBARRETT_Q_M,
                             SIMD_SBARRETT_Q_SH - 32);
}

static inline __m512i simd_reduce_mod_2q(__m512i a)
{
    return simd_sbarrett_pos(a, (int32_t)DQ, SIMD_SBARRETT_2Q_M,
                             SIMD_SBARRETT_2Q_SH - 32);
}

/* caddq2: add 2Q to negative lanes (valid for [-2Q, 2Q) -> [0, 2Q)). */
static inline __m512i simd_caddq2(__m512i a)
{
    __mmask16 lt = _mm512_cmplt_epi32_mask(a, _mm512_setzero_si512());
    return _mm512_mask_add_epi32(a, lt, a, _mm512_set1_epi32(DQ));
}

/* bmodpm_q: centered residue mod q in [-(Q-1)/2, (Q-1)/2]. */
static inline __m512i simd_bmodpm_q(__m512i a)
{
    const __m512i vm = _mm512_set1_epi32(SIMD_SBARRETT_Q_RND_M);
    const __m512i vhalf =
        _mm512_set1_epi64((long long)1 << (SIMD_SBARRETT_Q_SH - 1));
    const __m512i vq = _mm512_set1_epi32((int)Q);
    const __m512i hi = _mm512_set1_epi32((int)((Q - 1) / 2));
    const __m512i nhi = _mm512_set1_epi32(-(int)((Q - 1) / 2));
    __m512i pe = _mm512_add_epi64(_mm512_mul_epi32(a, vm), vhalf);
    __m512i ao = _mm512_srli_epi64(a, 32);
    __m512i po = _mm512_add_epi64(_mm512_mul_epi32(ao, vm), vhalf);
    __m512i qe = _mm512_srli_epi64(
        _mm512_srai_epi32(pe, SIMD_SBARRETT_Q_SH - 32), 32);
    __m512i qo = _mm512_srai_epi32(po, SIMD_SBARRETT_Q_SH - 32);
    __m512i qh = _mm512_mask_blend_epi32(0xAAAA, qe, qo);
    __m512i r = _mm512_sub_epi32(a, _mm512_mullo_epi32(qh, vq));
    __mmask16 mgt = _mm512_cmpgt_epi32_mask(r, hi);
    r = _mm512_mask_sub_epi32(r, mgt, r, vq);
    __mmask16 mlt = _mm512_cmplt_epi32_mask(r, nhi);
    return _mm512_mask_add_epi32(r, mlt, r, vq);
}

/* Round-half-up (ties toward +inf) division by alpha via magic reciprocal.
 * Bit-exact to scalar round_div_hup over |v| < 2^20. */
static inline __m512i simd_round_div_hup(__m512i v, int32_t rcp2,
                                         int shift, int64_t bias,
                                         int32_t koff)
{
    const __m512i vr2 = _mm512_set1_epi32(rcp2);
    const __m512i vbias = _mm512_set1_epi64((long long)bias);
    const __m512i vkoff = _mm512_set1_epi32(koff);
    const __m128i vsh = _mm_cvtsi32_si128(shift);
    __m512i pe = _mm512_add_epi64(_mm512_mul_epi32(v, vr2), vbias);
    __m512i vo = _mm512_srli_epi64(v, 32);
    __m512i po = _mm512_add_epi64(_mm512_mul_epi32(vo, vr2), vbias);
    pe = _mm512_sra_epi64(pe, vsh);
    po = _mm512_sra_epi64(po, vsh);
    __m512i q =
        _mm512_mask_blend_epi32(0xAAAA, pe, _mm512_slli_epi64(po, 32));
    return _mm512_sub_epi32(q, vkoff);
}

/* highbits_reduced: round-to-nearest /alpha_h then fold into [0,H_h). */
static inline __m512i simd_highbits_reduced(__m512i x)
{
    __m512i b = _mm512_add_epi32(x, _mm512_set1_epi32((int)ALPHA_H >> 1));
    b = _mm512_srli_epi32(b, LOG2_ALPHA_H);
    const __m512i vhh = _mm512_set1_epi32((int)HH);
    __mmask16 mge = _mm512_cmpge_epi32_mask(b, vhh);
    return _mm512_mask_sub_epi32(b, mge, b, vhh);
}

/* addmod_Hh: x in [0,2*H_h) -> [0,H_h). */
static inline __m512i simd_addmod_Hh(__m512i x)
{
    const __m512i vhh = _mm512_set1_epi32((int)HH);
    __mmask16 mge = _mm512_cmpge_epi32_mask(x, vhh);
    return _mm512_mask_sub_epi32(x, mge, x, vhh);
}

/* centermod_Hh: x in (-H_h, H_h) -> [0,H_h). */
static inline __m512i simd_centermod_Hh(__m512i x)
{
    const __m512i vhh = _mm512_set1_epi32((int)HH);
    __mmask16 mlt = _mm512_cmplt_epi32_mask(x, _mm512_setzero_si512());
    return _mm512_mask_add_epi32(x, mlt, x, vhh);
}

/* simd_freeze_pack16: freeze 16 int32 coeffs (one zmm) to [0,q) and pack
 * them as 16 uint16 at dst.  freeze is bit-exact to scalar; values in
 * [0,q) < 2^16 so the int32->int16 truncate is lossless. */
static inline void simd_freeze_pack16(uint16_t *dst, __m512i a)
{
    __m256i pk = _mm512_cvtepi32_epi16(simd_freeze(a));
    _mm256_storeu_si256((__m256i *)dst, pk);
}

/* simd_freeze_pack: freeze 16 int32 coeffs at src to [0,q) and store as 16
 * uint16 at dst.  Width-abstracted entry so poly_to_ntt_dom is one source
 * across both forks (avx2: two ymm; avx512: one zmm). */
static inline void simd_freeze_pack(uint16_t *dst, const int32_t *src)
{
    simd_freeze_pack16(dst, _mm512_loadu_si512((const void *)src));
}

/* simd_poly16_negate: in-place a[k] = subm16(0, a[k]) over n uint16 coeffs
 * in canonical [0,q).  subm16(0,z) = (z==0)? 0 : q-z (32x uint16 / zmm).
 * Bit-exact to the scalar subm16(0,.). */
static inline void simd_poly16_negate(uint16_t *a, unsigned n)
{
    const __m512i vq = _mm512_set1_epi16((short)Q);
    const __m512i vz = _mm512_setzero_si512();
    unsigned k;
    for (k = 0; k < n; k += 32) {
        __m512i z = _mm512_loadu_si512((const void *)&a[k]);
        __m512i qmz = _mm512_sub_epi16(vq, z);
        __mmask32 iszero = _mm512_cmpeq_epi16_mask(z, vz);
        __m512i r = _mm512_maskz_mov_epi16(_knot_mask32(iszero), qmz);
        _mm512_storeu_si512((void *)&a[k], r);
    }
}

/* simd_widen_u16_to_i32: t[k] = (int32_t)a[k] over n uint16 -> int32. */
static inline void simd_widen_u16_to_i32(int32_t *t, const uint16_t *a,
                                         unsigned n)
{
    unsigned k;
    for (k = 0; k < n; k += 16) {
        __m256i lo = _mm256_loadu_si256((const __m256i *)&a[k]);
        __m512i w = _mm512_cvtepu16_epi32(lo);
        _mm512_storeu_si512((void *)&t[k], w);
    }
}

/* simd_sub_modq_u16: dst[k] = (b[k] - agen[k]) mod q in [0, q) as uint16,
 * for b[k] - agen[k] in (-q, 3q). */
static inline void simd_sub_modq_u16(uint16_t *dst, const int32_t *b,
                                     const uint16_t *agen, unsigned n)
{
    const __m512i vq = _mm512_set1_epi32((int)Q);
    const __m512i vz = _mm512_setzero_si512();
    unsigned k;
    for (k = 0; k < n; k += 16) {
        __m512i vb = _mm512_loadu_si512((const void *)&b[k]);
        __m512i va = _mm512_cvtepu16_epi32(
            _mm256_loadu_si256((const __m256i *)&agen[k]));
        __m512i d = _mm512_sub_epi32(vb, va);
        __mmask16 lt = _mm512_cmplt_epi32_mask(d, vz);
        __m512i r = _mm512_mask_add_epi32(d, lt, d, vq);
        __mmask16 ge1 = _mm512_cmpge_epi32_mask(r, vq);
        r = _mm512_mask_sub_epi32(r, ge1, r, vq);
        __mmask16 ge2 = _mm512_cmpge_epi32_mask(r, vq);
        r = _mm512_mask_sub_epi32(r, ge2, r, vq);
        _mm256_storeu_si256((__m256i *)&dst[k], _mm512_cvtepi32_epi16(r));
    }
}

/* simd_commit_split_poly: split comY in [0, 2q) into highbits (comY_h) and
 * optional low bit (comY_0 != NULL, only slot 0 can be nonzero). */
static inline void simd_commit_split_poly(int32_t *comY_0, int32_t *comY_h,
                                          const int32_t *comY, unsigned n)
{
    const __m512i vone = _mm512_set1_epi32(1);
    unsigned k;
    if (comY_0 != NULL) {
        for (k = 0; k < n; k += 16) {
            __m512i w = _mm512_loadu_si512((const void *)&comY[k]);
            _mm512_storeu_si512((void *)&comY_0[k],
                                _mm512_and_si512(w, vone));
            _mm512_storeu_si512((void *)&comY_h[k],
                                simd_highbits_reduced(w));
        }
    } else {
        for (k = 0; k < n; k += 16) {
            __m512i w = _mm512_loadu_si512((const void *)&comY[k]);
            _mm512_storeu_si512((void *)&comY_h[k],
                                simd_highbits_reduced(w));
        }
    }
}

/* Signer-side coefficient bounds.  SampleY emits |y| <= SIGN_Y_MAX
 * (z = WIDE_K*x + y with x <= WIDE_RCDT_LEN, 0 <= y < WIDE_K, then a
 * sign); CompressY by alpha >= 1 gives |y'| <= SIGN_Y_MAX/alpha + 1; IRS
 * returns z~ = y + sk~ . c' with c' of weight TAU and entries +-1, and
 * CompressY(y + alpha*v) = CompressY(y) + v, so the signer's response
 * slot p obeys |z_p| <= SIGN_Y_MAX/alpha_p + 1 + TAU*B_p, with B_0 = 1,
 * B_s = BS_ENC and B_e = BE_ENC (the skDecode range checks). */
#define SIGN_Y_MAX ((int64_t)WIDE_K * (WIDE_RCDT_LEN + 1) - 1)
#define SIGN_Z_BOUND(alpha, b) \
    (SIGN_Y_MAX / (alpha) + 1 + (int64_t)TAU * (b))
_Static_assert(2 * SIGN_Z_BOUND(ALPHA_E, BE_ENC) < 2 * (int64_t)Q,
               "w - 2*z2 must lie in (-2q, 4q)");
_Static_assert(SIGN_Z_BOUND(ALPHA_1, 1) <= ((int64_t)Q - 1) / 2 &&
                   SIGN_Z_BOUND(ALPHA_S, BS_ENC) <= ((int64_t)Q - 1) / 2,
               "signer z1 coefficients are already centered mod q");
_Static_assert(((int64_t)HH - 1) * ALPHA_H + 1 < 2 * (int64_t)Q,
               "UseHint numerator must lie in (-2q, 2q)");

/* x mod 2q in [0, 2q) for x in (-2q, 4q): masked add, masked subtract. */
static inline __m512i simd_mod_2q_from_range(__m512i x)
{
    const __m512i vdq = _mm512_set1_epi32((int)DQ);
    x = _mm512_mask_add_epi32(x, _mm512_movepi32_mask(x), x, vdq);
    return _mm512_mask_sub_epi32(x, _mm512_cmpge_epi32_mask(x, vdq), x,
                                 vdq);
}

/* Centered x mod q in [-(q-1)/2, (q-1)/2] for |x| <= (3q-1)/2. */
static inline __m512i simd_center_q_from_range(__m512i x)
{
    const __m512i vq = _mm512_set1_epi32((int)Q);
    const __m512i hi = _mm512_set1_epi32((int)((Q - 1) / 2));
    const __m512i nhi = _mm512_set1_epi32(-(int)((Q - 1) / 2));
    x = _mm512_mask_sub_epi32(x, _mm512_cmpgt_epi32_mask(x, hi), x, vq);
    return _mm512_mask_add_epi32(x, _mm512_cmplt_epi32_mask(x, nhi), x,
                                 vq);
}

/* Fused signer MakeHint + UseHint + z2p squared-norm accumulation for one
 * commitment polynomial slot (p0 != 0 for slot 0 where c0 = LSB(z0 - c)).
 * The operand ranges come
 * from the signer bounds above: w - 2*z2 in (-2q, 4q) and the halved
 * UseHint numerator in [-q, q), so both reductions are masked add and
 * subtract steps.  Reuses comY_h = highbits_reduced(comY): for all 0 <= a,
 * b < H_h, addmod_Hh(centermod_Hh(a - b) + b) == a identically, so UseHint
 * recovers comY_h exactly and z2p = bmodpm_q(((comY_h << LOG2_ALPHA_H) +
 * c0 - wt)
 * >> 1) is bit-exact to running make_hint + reduce_mod_2q + use_hint. */
static inline int64_t simd_sign_hint_z2p_poly(
    int32_t *hint, int32_t *z2p, const int32_t *comY,
    const int32_t *comY_h, const int32_t *z2, const int32_t *z0,
    const int32_t *c, unsigned n, int p0)
{
    const __m512i vone = _mm512_set1_epi32(1);
    const __m512i vmask32 = _mm512_set1_epi64(0xFFFFFFFFLL);
    __m512i acc = _mm512_setzero_si512();
    unsigned k;
    for (k = 0; k < n; k += 32) {
        __m512i w0 = _mm512_loadu_si512((const void *)&comY[k]);
        __m512i w1 = _mm512_loadu_si512((const void *)&comY[k + 16]);
        __m512i z2_0 = _mm512_loadu_si512((const void *)&z2[k]);
        __m512i z2_1 = _mm512_loadu_si512((const void *)&z2[k + 16]);
        __m512i wt0 = simd_mod_2q_from_range(
            _mm512_sub_epi32(w0, _mm512_slli_epi32(z2_0, 1)));
        __m512i wt1 = simd_mod_2q_from_range(
            _mm512_sub_epi32(w1, _mm512_slli_epi32(z2_1, 1)));
        __m512i hbw0 = _mm512_loadu_si512((const void *)&comY_h[k]);
        __m512i hbw1 = _mm512_loadu_si512((const void *)&comY_h[k + 16]);
        __m512i hbwt0 = simd_highbits_reduced(wt0);
        __m512i hbwt1 = simd_highbits_reduced(wt1);
        _mm512_storeu_si512(
            (void *)&hint[k],
            simd_centermod_Hh(_mm512_sub_epi32(hbw0, hbwt0)));
        _mm512_storeu_si512(
            (void *)&hint[k + 16],
            simd_centermod_Hh(_mm512_sub_epi32(hbw1, hbwt1)));

        __m512i app0 = _mm512_slli_epi32(hbw0, LOG2_ALPHA_H);
        __m512i app1 = _mm512_slli_epi32(hbw1, LOG2_ALPHA_H);
        if (p0) {
            __m512i d0 =
                _mm512_sub_epi32(_mm512_loadu_si512((const void *)&z0[k]),
                                 _mm512_loadu_si512((const void *)&c[k]));
            __m512i d1 = _mm512_sub_epi32(
                _mm512_loadu_si512((const void *)&z0[k + 16]),
                _mm512_loadu_si512((const void *)&c[k + 16]));
            app0 = _mm512_add_epi32(app0, _mm512_and_si512(d0, vone));
            app1 = _mm512_add_epi32(app1, _mm512_and_si512(d1, vone));
        }
        __m512i r0 = simd_center_q_from_range(
            _mm512_srai_epi32(_mm512_sub_epi32(app0, wt0), 1));
        __m512i r1 = simd_center_q_from_range(
            _mm512_srai_epi32(_mm512_sub_epi32(app1, wt1), 1));
        if (z2p != NULL) {
            _mm512_storeu_si512((void *)&z2p[k], r0);
            _mm512_storeu_si512((void *)&z2p[k + 16], r1);
        }
        __m512i r16 = _mm512_packs_epi32(r0, r1);
        __m512i sq = _mm512_madd_epi16(r16, r16);
        __m512i lo = _mm512_and_si512(sq, vmask32);
        __m512i hi = _mm512_srli_epi64(sq, 32);
        acc = _mm512_add_epi64(acc, _mm512_add_epi64(lo, hi));
    }
    return _mm512_reduce_add_epi64(acc);
}

/* Exact integer squared norm of z1 (Z1LEN polys) with |c_k| clamped at
 * 32767 (32767^2 > BV_SQ across all modes) so arbitrary int32 inputs
 * cannot overflow vpmaddwd or int64. */
static inline int64_t simd_sign_sqnorm_z1(const poly *z1)
{
    const __m512i vcap = _mm512_set1_epi32(32767);
    const __m512i vmask32 = _mm512_set1_epi64(0xFFFFFFFFLL);
    __m512i acc = _mm512_setzero_si512();
    unsigned p, k;
    for (p = 0; p < (unsigned)Z1LEN; ++p) {
        for (k = 0; k < N; k += 32) {
            __m512i c0 =
                _mm512_loadu_si512((const void *)&z1[p].coeffs[k]);
            __m512i c1 =
                _mm512_loadu_si512((const void *)&z1[p].coeffs[k + 16]);
            __m512i r0 = _mm512_min_epu32(_mm512_abs_epi32(c0), vcap);
            __m512i r1 = _mm512_min_epu32(_mm512_abs_epi32(c1), vcap);
            __m512i r16 = _mm512_packs_epi32(r0, r1);
            __m512i sq = _mm512_madd_epi16(r16, r16);
            acc = _mm512_add_epi64(
                acc, _mm512_add_epi64(_mm512_and_si512(sq, vmask32),
                                      _mm512_srli_epi64(sq, 32)));
        }
    }
    return _mm512_reduce_add_epi64(acc);
}

/* Branchless exact count of zero int32 coefficients over n (multiple of
 * 16) slots using masked 16-lane increments. */
static inline uint32_t simd_poly_zero_count(const int32_t *a,
                                            unsigned int n)
{
    const __m512i vz = _mm512_setzero_si512();
    const __m512i vone = _mm512_set1_epi32(1);
    __m512i acc = _mm512_setzero_si512();
    unsigned int k;
    for (k = 0; k < n; k += 16) {
        __m512i v = _mm512_loadu_si512((const void *)&a[k]);
        __mmask16 m = _mm512_cmpeq_epi32_mask(v, vz);
        acc = _mm512_mask_add_epi32(acc, m, acc, vone);
    }
    return (uint32_t)_mm512_reduce_add_epi32(acc);
}

#endif /* SHUTTLE_SIMD_RED_H */
