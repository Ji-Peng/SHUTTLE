/*
 * avx2/rounding.c -- AVX2/AVX512 SIMD fork of the rounding/lift/hint/
 *                    norm substrate, behind USE_AVX2_NTT / USE_AVX512_NTT.
 *
 * === SIMD NTT wiring (the SIMD NTT in the commitment + norm hot path) ===
 * Besides vectorized rounding and hint loops, this fork routes the two
 * NTT-domain matrix-vector products of the commitment lift through SIMD:
 *
 *   - mat_mul_2q       (signer: comY = A y' mod 2q, the IRS-loop
 *                       commitment)
 *   - mat_mul_z1_2q    (verifier-side z2' reconstruction = w - 2 z2 mod
 * 2q)
 *
 * Both route the vectorized NTT kernels exported by poly_ntt.c
 * (poly_ntt_simd / poly_invntt_tomont_simd /
 * poly_pointwise_montgomery_simd / poly_ntt_simd_import), which
 * test_ntt_avx / test_ntt_avx512 validate byte-exact to the scalar oracle
 * (the SIMD pipeline ntt->pointwise->invntt == scalar schoolbook product).
 *
 * === WHY THIS IS BYTE-EXACT (the KAT invariant) ===
 * The cached operands bhat / Ahat are produced upstream by the
 * SCHEME-facing poly_ntt (build_cached_matrix in sign.c; the poly_ntt
 * calls in test_rounding) -- i.e. they are in the CANONICAL (ref
 * bit-reversed) NTT slot order, NOT the AVX backend-native order.  The AVX
 * pointwise/invntt kernels consume the BACKEND-NATIVE slot order.  So
 * before any SIMD pointwise we IMPORT each cached canonical operand ONCE
 * into native order via poly_ntt_simd_import (nttunpack: a pure shuffle
 * ladder, no butterflies).  The fresh secret vector (y' / z1) is
 * forward-transformed with poly_ntt_simd, which already lands in native
 * order.  Both pointwise operands then share the one native order, so
 * pointwise needs no reorder; the accumulation (subm16(0,.) negation
 * + poly16_add) is elementwise in [0,q), hence order-agnostic; and
 * poly_invntt_tomont_simd returns standard [0,q) (after the signed-config
 * centered->[0,q) canonicalization it already performs internally).  The
 * validated equivalence nttunpack(canonical) -> pointwise_simd ->
 * invntt_simd  ==  scalar mod q means each q-domain accumulator t_i is
 * IDENTICAL to the scalar compute_t.  The mod-2q lift (2t + true-parity
 * + masked add/sub) downstream is UNCHANGED scalar, so comY (and the
 * reconstructed z2') are bit-identical to the scalar mat_mul_2q /
 * mat_mul_z1_2q -> comY_h / seedC / challenge / signature / KAT all
 * unchanged.  The local oracle is test_rounding section (c): it builds
 * bhat/Ahat via the canonical poly_ntt and asserts mat_mul_2q /
 * mat_mul_z1_2q == a naive plain-int mod-2q reference; that exercise runs
 * through THIS SIMD path here.
 *
 * === IMPORT GRANULARITY (one nttunpack per cached operand per call) ===
 * Each cached operand (bhat[i], Ahat[i*ELL+j]) is consumed exactly ONCE
 * per mat_mul call (bhat[i] once in the i-loop, Ahat[i*ELL+j] once per
 * (i,j)), so importing it once per call == importing it once per use: no
 * per- product-term re-import waste.  nttunpack is shuffle-only and far
 * cheaper than the NTT it precedes.  (Re-importing across IRS iterations
 * -- the cached matrix is rebuilt once per Sign but mat_mul_2q may re-run
 * -- is the price of not forking sign.c; it is bounded by the nttunpack
 * cost, not the NTT cost.)
 *
 * Everything else in this file is IDENTICAL to ref/rounding.c and remains
 * the single CT-audit surface: every op on SECRET-derived data stays
 * branchless masked arithmetic with no idiv / `% const` / float.
 *
 * Read rounding.h FIRST for the API, the StretchS no-mod range analysis,
 * the norm int64-overflow analysis, and the lift/hint/gate rationale.
 *
 * The CompressY round-to-nearest magic reciprocals (RCP_ALPHA_* /
 * SH_ROUND_* / ROUND_BIAS_* / ROUND_K_*) and the LOG2_ALPHA_H shift come
 * from the reproducible generator tools/gen_rounding.py (header
 * tools/rounding_consts.h, included via -I../tools); they reproduce exact
 * integer round-to-nearest-ties-UP (toward +inf) over the full reachable
 * |v| < 2^20 range (proven exhaustively by the generator).  Ties-up is
 * SHIFT-INVARIANT so CompressY(y+StretchS(x)) = CompressY(y)+x holds for
 * every divisor; ties-away broke that identity on even divisors.
 */
#include "rounding.h"

#include <stdint.h>

#include "ct.h"
#include "params.h"
#include "poly_ntt.h" /* poly_ntt / poly_invntt_tomont / pointwise */
#include "reduce.h"   /* reduce_mod_2q / freeze / reduce32 */
#include "rounding_consts.h" /* RCP_ALPHA_* / SH_ROUND_* / ROUND_BIAS_* / LOG2_ALPHA_H */
#include "test/prof.h" /* PT_NTT_FWD/PW/INV -- ((void)0) unless PROF_TIME */
#include "zeroize.h"

/* A few scalar static folds are live only on the non-SIMD (#else) path;
 * the SIMD fork replaces them with their simd_* mirror.  Mark them so the
 * SIMD build does not warn (-Wunused-function). */
#if defined(__GNUC__) || defined(__clang__)
#    define SHUTTLE_MAYBE_UNUSED __attribute__((unused))
#else
#    define SHUTTLE_MAYBE_UNUSED
#endif

/* ====================================================================== *
 *  SIMD NTT entry points: the genuine vectorized kernels exported by
 * * avx2/avx512 poly_ntt.c.  Declared here (the scheme-facing poly.h shim
 * * prototypes only the canonical/scalar-dispatching ops); only this fork
 * * calls the *_simd_* family.  Guarded so a non-AVX build never
 * references * them. *
 * ======================================================================
 */
#if defined(USE_AVX2_NTT) || defined(USE_AVX512_NTT)
#    define SHUTTLE_ROUNDING_SIMD 1
void poly_ntt_simd(poly16 *a);
void poly_invntt_tomont_simd(poly16 *a);
void poly_pointwise_montgomery_simd(poly16 *c, const poly16 *a,
                                    const poly16 *b);
void poly_ntt_simd_import(poly16 *a);
/* SIMD (ymm/zmm) lane-wise mirrors of the scalar reduce/center/hint folds
 * used to vectorize the freeze-glue / use_hint / norm loops below.  Every
 * helper is bit-exact to its reduce.c / rounding.c scalar counterpart, so
 * the avx2/avx512 forks stay byte-exact to ref. */
#    include "simd_red.h"
#endif

/* ====================================================================== *
 *  Internal helpers (all static, all branchless / no idiv on secret data)
 * *
 * ======================================================================
 */

/* round_div_hup: round v/alpha to nearest, TIES UP (toward +inf), with the
 * per-divisor magic reciprocal (recip, shift, bias, koff) so no hardware
 * divide touches secret data.  Round-half-up is SHIFT-INVARIANT, which the
 * CompressY commitment-reconstruction identity requires (round-half-away
 * was NOT shift-invariant and broke the identity on even divisors -- see
 * rounding.h / gen_rounding.py).  v is offset into the non-negative domain
 * (where ties-up == ties-away) by K*alpha, folded into `bias`; the proven
 * unsigned round is applied, then K is subtracted:
 *   q   = (2*v*recip + bias) >> shift  == round_half_up(v/alpha) + K
 *   res = q - koff                     == round_half_up(v/alpha)
 * The shifted operand 2*v*recip+bias = 2*(v+K*alpha)*recip + alpha*recip
 * is always >= 0 (v+K*alpha >= 0 for every reachable v), so the arithmetic
 * shift is an exact floor and NO sign mask / abs / re-sign is needed.
 * 2*v*recip+bias < 2^63 by the generator's int64-safety check, so the
 * product is computed in int64. */
SHUTTLE_MAYBE_UNUSED static int32_t round_div_hup(int32_t v, int64_t recip,
                                                  int shift, int64_t bias,
                                                  int32_t koff)
{
    int64_t q = (2 * (int64_t)v * recip + bias) >> shift;
    return (int32_t)q - koff;
}

/* bmodpm_pow2: centered representative mod a power-of-two alpha (2 or 4),
 * range [-alpha/2, alpha/2).  alpha = 1<<lg.  v0 = (v & (alpha-1)) then
 * subtract alpha if the result is >= alpha/2.  Branchless masked subtract.
 * (v is the non-negative rep in [0,q), so v & (alpha-1) is the low bits.)
 */
static int32_t bmodpm_pow2(int32_t v, int32_t alpha)
{
    int32_t r = v & (alpha - 1); /* [0, alpha)                     */
    int32_t half = alpha >> 1;   /* alpha/2                        */
    /* if r >= half : r -= alpha  -> [-alpha/2, alpha/2)             */
    uint32_t mge = ct_ge_i32_mask(r, half);
    r -= (int32_t)(mge & (uint32_t)alpha); /* ct: no branch */
    return r;
}

/* bmodpm_q: centered representative mod q (q odd -> [-(q-1)/2, (q-1)/2]).
 * reduce32 lands a in (-q, q); one masked add and one masked subtract of q
 * fold it into the centered window.  Branchless. */
static int32_t bmodpm_q(int32_t a)
{
    int32_t r = reduce32(a);               /* (-q, q)                  */
    int32_t hi = (int32_t)((Q - 1) / 2);   /* q odd: (q-1)/2           */
    uint32_t mgt = ct_lt_i32_mask(hi, r);  /* r > hi -> -q             */
    r -= (int32_t)(mgt & (uint32_t)Q);     /* ct: no branch */
    uint32_t mlt = ct_lt_i32_mask(r, -hi); /* r < -hi -> +q           */
    r += (int32_t)(mlt & (uint32_t)Q);     /* ct: no branch */
    return r;
}

/* addmod_Hh: reduce x in [0, 2*H_h) to [0, H_h) by ONE masked subtract.
 * Used where x = h + floor(./alpha_h) is known to be < 2*H_h.  (Scalar
 * use_hint path only; the SIMD fork uses simd_addmod_Hh.) */
SHUTTLE_MAYBE_UNUSED static int32_t addmod_Hh(int32_t x)
{
    uint32_t mge = ct_ge_i32_mask(x, (int32_t)HH);
    return x - (int32_t)(mge & (uint32_t)HH); /* ct: no branch */
}

/* centermod_Hh: fold a difference x in (-H_h, H_h) into [0, H_h) by ONE
 * masked add (x<0 -> +H_h).  Used for highbits(.)-highbits(.) in MakeHint
 * (both operands in [0,H_h), so the difference is in (-H_h, H_h)).  This
 * is a FOLD of an in-range value (range-check), never a general `% H_h`.
 * (Scalar make_hint path only; the SIMD fork uses simd_centermod_Hh.)
 */
SHUTTLE_MAYBE_UNUSED static int32_t centermod_Hh(int32_t x)
{
    uint32_t mlt = ct_barrier_u32((uint32_t)(x >> 31));
    return x + (int32_t)(mlt & (uint32_t)HH); /* ct: no branch */
}

/* ====================================================================== *
 *  LSB / lift (alg:LSB, alg:lift22Q) *
 * ======================================================================
 */

int32_t lsb_coeff(int32_t x)
{
    /* 2q is even, so (x mod 2q) mod 2 equals x & 1 for every int32 x. */
    return x & 1;
}

int32_t lift_to_mod2q_coeff(int32_t xbar, int32_t b)
{
    /* x = xbar if (xbar&1)==b else xbar+q.  Branchless: add q exactly when
     * the parities differ.  xbar in [0,q) -> x in [0,2q). */
    uint32_t m = ct_mask_u32((uint32_t)((xbar ^ b) & 1));
    return xbar + (int32_t)(m & (uint32_t)Q); /* ct: no branch */
}

/* ====================================================================== *
 *  CompressY / StretchS (alg:compress-y, alg:stretch-s) *
 * ======================================================================
 */

/* The per-block divisor / multiplier is selected by the KVEC partition
 * index (compile-time: block 0 is poly index 0, block s is 1..ELL, block e
 * is 1+ELL..KVEC-1), NOT by any coefficient value. */
SHUTTLE_MAYBE_UNUSED static void compress_block(poly *out, const poly *in,
                                                int64_t recip, int shift,
                                                int64_t bias, int32_t koff)
{
    unsigned i;
    for (i = 0; i < N; ++i)
        out->coeffs[i] =
            round_div_hup(in->coeffs[i], recip, shift, bias, koff);
}

#ifdef SHUTTLE_ROUNDING_SIMD
/* Vectorized round-half-up divide by compile-time constant ALPHA.
 * Power-of-two divisors (4 or 8) lower to add-half + arithmetic shift;
 * general divisors use the exact magic reciprocal in int64 lanes. */
#    define COMPRESS_POLY_SIMD(OUTP, INP, ALPHA, RCP, SH, BIAS, KOFF)  \
        do {                                                           \
            unsigned i_;                                               \
            if ((ALPHA) == 4) {                                        \
                const simdv vhalf_ = simdv_set1(2);                    \
                for (i_ = 0; i_ < N; i_ += SIMD_W) {                   \
                    simdv v_ = simdv_load(&(INP)->coeffs[i_]);         \
                    simdv_store(&(OUTP)->coeffs[i_],                   \
                                simdv_srai(simdv_add(v_, vhalf_), 2)); \
                }                                                      \
            } else if ((ALPHA) == 8) {                                 \
                const simdv vhalf_ = simdv_set1(4);                    \
                for (i_ = 0; i_ < N; i_ += SIMD_W) {                   \
                    simdv v_ = simdv_load(&(INP)->coeffs[i_]);         \
                    simdv_store(&(OUTP)->coeffs[i_],                   \
                                simdv_srai(simdv_add(v_, vhalf_), 3)); \
                }                                                      \
            } else {                                                   \
                for (i_ = 0; i_ < N; i_ += SIMD_W) {                   \
                    simdv v_ = simdv_load(&(INP)->coeffs[i_]);         \
                    simdv_store(                                       \
                        &(OUTP)->coeffs[i_],                           \
                        simd_round_div_hup(v_, (int32_t)(2 * (RCP)),   \
                                           (SH), (BIAS), (KOFF)));     \
                }                                                      \
            }                                                          \
        } while (0)
#endif

void compress_y(poly out[KVEC], const poly in[KVEC])
{
    int p;
#ifdef SHUTTLE_ROUNDING_SIMD
    /* block 0: alpha_1 */
    COMPRESS_POLY_SIMD(&out[0], &in[0], ALPHA_1, RCP_ALPHA_1, SH_ROUND_1,
                       ROUND_BIAS_1, ROUND_K_1);
    /* block s: alpha_s over polys 1..ELL */
    for (p = 1; p < 1 + ELL; ++p)
        COMPRESS_POLY_SIMD(&out[p], &in[p], ALPHA_S, RCP_ALPHA_S,
                           SH_ROUND_S, ROUND_BIAS_S, ROUND_K_S);
    /* block e: alpha_e over polys 1+ELL..KVEC-1 */
    for (p = 1 + ELL; p < KVEC; ++p)
        COMPRESS_POLY_SIMD(&out[p], &in[p], ALPHA_E, RCP_ALPHA_E,
                           SH_ROUND_E, ROUND_BIAS_E, ROUND_K_E);
#else
    /* block 0: alpha_1 */
    compress_block(&out[0], &in[0], RCP_ALPHA_1, SH_ROUND_1, ROUND_BIAS_1,
                   ROUND_K_1);
    /* block s: alpha_s over polys 1..ELL */
    for (p = 1; p < 1 + ELL; ++p)
        compress_block(&out[p], &in[p], RCP_ALPHA_S, SH_ROUND_S,
                       ROUND_BIAS_S, ROUND_K_S);
    /* block e: alpha_e over polys 1+ELL..KVEC-1 */
    for (p = 1 + ELL; p < KVEC; ++p)
        compress_block(&out[p], &in[p], RCP_ALPHA_E, SH_ROUND_E,
                       ROUND_BIAS_E, ROUND_K_E);
#endif
}

void stretch_s(poly out[KVEC], const poly in[KVEC])
{
    int p;
    unsigned i;
#ifdef SHUTTLE_ROUNDING_SIMD
    const simdv va1 = simdv_set1((int)ALPHA_1);
    const simdv vas = simdv_set1((int)ALPHA_S);
    const simdv vae = simdv_set1((int)ALPHA_E);
    for (i = 0; i < N; i += SIMD_W)
        simdv_store(&out[0].coeffs[i],
                    simdv_mullo(simdv_load(&in[0].coeffs[i]), va1));
    for (p = 1; p < 1 + ELL; ++p)
        for (i = 0; i < N; i += SIMD_W)
            simdv_store(&out[p].coeffs[i],
                        simdv_mullo(simdv_load(&in[p].coeffs[i]), vas));
    for (p = 1 + ELL; p < KVEC; ++p)
        for (i = 0; i < N; i += SIMD_W)
            simdv_store(&out[p].coeffs[i],
                        simdv_mullo(simdv_load(&in[p].coeffs[i]), vae));
#else
    /* Exact integer multiply, NO modular reduction (see rounding.h COMP).
     * The block multipliers are compile-time constants. */
    for (i = 0; i < N; ++i)
        out[0].coeffs[i] = (int32_t)ALPHA_1 * in[0].coeffs[i];
    for (p = 1; p < 1 + ELL; ++p)
        for (i = 0; i < N; ++i)
            out[p].coeffs[i] = (int32_t)ALPHA_S * in[p].coeffs[i];
    for (p = 1 + ELL; p < KVEC; ++p)
        for (i = 0; i < N; ++i)
            out[p].coeffs[i] = (int32_t)ALPHA_E * in[p].coeffs[i];
#endif
}

/* ====================================================================== *
 *  RoundB fused with e' update (alg:roundb + KeyGen 8-9) *
 * ======================================================================
 */

void roundB_update_s2(poly pkb[EM], poly ep[EM], const poly pkb0[EM],
                      const poly e[EM])
{
    int p;
    unsigned i;
    for (p = 0; p < EM; ++p) {
        for (i = 0; i < N; ++i) {
            int32_t b0 = pkb0[p].coeffs[i];
            int32_t vp = freeze(b0);               /* b0 mod q, [0,q)   */
            int32_t v0 = bmodpm_pow2(vp, ALPHA_B); /* [-ab/2, ab/2)    */
            int32_t b = vp - v0; /* multiple of alpha_b in [0,q)        */
            /* delta = (b - b0) bmodpm q, centered rounding error.       */
            int32_t delta = bmodpm_q(b - b0);
            pkb[p].coeffs[i] = b;
            ep[p].coeffs[i] = e[p].coeffs[i] + delta; /* absorb */
        }
    }
}

/* ====================================================================== *
 *  mod-2q commitment products (the lift)                                 *
 * ======================================================================
 */

/* poly_to_ntt_dom: bridge a signed scheme-domain `poly` (small coeffs)
 * into the NTT domain.  freeze each coeff into [0,q) (poly16), then NTT.
 * The compressed mask / response coeffs are bounded < q (CompressY shrinks
 * by alpha_* >= 3), so this is exact -- it stands in for a dedicated
 * small-coefficient NTT entry (SHUTTLE has none; freeze+NTT is the uniform
 * bridge).
 *
 * The fresh secret vector is the one operand we forward-transform per
 * mat_mul, so it goes through the SIMD forward NTT (poly_ntt_simd), which
 * lands in the AVX backend-native order -- the order the SIMD pointwise
 * expects.  (Scalar build: poly_ntt, canonical order.) */
static void poly_to_ntt_dom(poly16 *out, const poly *in)
{
#ifdef SHUTTLE_ROUNDING_SIMD
    unsigned k;
    /* Vectorized freeze + int32->uint16 pack (16 coeffs / iteration).
     * Bit-exact to the scalar (uint16_t)freeze: each lane is freeze in
     * [0,q) < 2^16, so the pack is lossless. */
    for (k = 0; k < N; k += 16)
        simd_freeze_pack(&out->coeffs[k], &in->coeffs[k]);
    poly_ntt_simd(out); /* -> AVX backend-native NTT order */
#else
    unsigned i;
    for (i = 0; i < N; ++i)
        out->coeffs[i] = (uint16_t)freeze(in->coeffs[i]);
    poly_ntt(out);
#endif
}

#ifdef SHUTTLE_ROUNDING_SIMD
/* import_cached: lay a CANONICAL (ref bit-reversed) cached NTT operand
 * into the AVX backend-native slot order via nttunpack (shuffle-only, no
 * butterflies).  Called once per cached operand per mat_mul (== once per
 * use; see file banner), bridging the build_cached_matrix / test poly_ntt
 * (canonical) operand into the order the SIMD pointwise consumes. */
static void import_cached(poly16 *dst, const poly16 *canonical)
{
    *dst = *canonical;
    poly_ntt_simd_import(dst); /* canonical -> native (nttunpack) */
}

/* simd_pw_canon: canonicalize a SIMD pointwise output to [0,q).
 *
 * Representation gotcha, SIGNED config only (q15361, mode 128): the
 * signed pointwise_avx leaves a CENTERED signed Montgomery product in
 * (-q,q) (the dmul output |x|<q), NOT in [0,q).  The unsigned valley
 * configs (q61441/q59393) already return [0,q).  The compute_t
 * accumulation below (subm16(0,.) negation + poly16_add == addm16) is
 * defined on the unsigned [0,q) representation, so for the signed config
 * we must fold the centered value into [0,q) first -- one constant-time
 * conditional add of q to the negative lanes (identical to poly_ntt.c's
 * canon_signed_to_unsigned after invntt).  The scalar pointwise_ref
 * already yields [0,q), so this is the SIMD-only reconciliation that makes
 * the accumulation -- and hence the q-domain accumulator t_i -- byte-exact
 * to the scalar compute_t. */
static void simd_pw_canon(poly16 *a)
{
#    if SHUTTLE_NTT_SIGNED
    const __m256i vq = _mm256_set1_epi16((short)Q);
    unsigned k;
    for (k = 0; k < N; k += 16) {
        __m256i x = _mm256_loadu_si256((const __m256i *)&a->coeffs[k]);
        x = _mm256_add_epi16(
            x, _mm256_and_si256(_mm256_srai_epi16(x, 15), vq));
        _mm256_storeu_si256((__m256i *)&a->coeffs[k], x);
    }
#    else
    (void)a; /* unsigned valley configs: pointwise already [0,q) */
#    endif
}
#endif

/* compute_t: t_i = -bhat_i . x0 + sum_j Ahat[i][j] . xs_j  (mod q), normal
 * domain in [0,q).  Inputs are NTT-domain poly16 IN THE BACKEND-NATIVE
 * ORDER (the SIMD build imports the cached operands + forward-transforms
 * the fresh secret into native order before calling this; the scalar build
 * is canonical order -- compute_t is order-agnostic because
 * pointwise/accum/ invntt all stay within one order). */
static void compute_t(poly *t, const poly16 *bh_i,
                      const poly16 Ahat_native[EM * ELL],
                      const poly16 *x0h, const poly16 xsh[ELL], int i)
{
    poly16 acc, prod, th;
    unsigned k;
    int j;
    (void)k; /* unused in the SIMD path (vectorized loops below) */
#ifdef SHUTTLE_ROUNDING_SIMD
    poly_pointwise_montgomery_simd(&acc, bh_i, x0h);
    simd_pw_canon(&acc); /* signed config: centered (-q,q) -> [0,q) */
    simd_poly16_negate(acc.coeffs, N); /* -bhat_i . x0 (elemwise) */
#else
    poly_pointwise_montgomery(&acc, bh_i, x0h);
    for (k = 0; k < N; ++k)
        acc.coeffs[k] =
            subm16(0, acc.coeffs[k]); /* -bhat_i . x0 (elemwise) */
#endif
    for (j = 0; j < ELL; ++j) {
#ifdef SHUTTLE_ROUNDING_SIMD
        poly_pointwise_montgomery_simd(&prod, &Ahat_native[i * ELL + j],
                                       &xsh[j]);
        simd_pw_canon(&prod); /* signed config: centered -> [0,q) */
#else
        poly_pointwise_montgomery(&prod, &Ahat_native[i * ELL + j],
                                  &xsh[j]);
#endif
        poly16_add(&acc, &acc, &prod); /* addm16, elementwise [0,q) */
    }
    th = acc;
#ifdef SHUTTLE_ROUNDING_SIMD
    poly_invntt_tomont_simd(&th); /* -> [0,q) (canonicalized internally) */
    simd_widen_u16_to_i32(t->coeffs, th.coeffs, N);
#else
    poly_invntt_tomont(&th); /* -> [0,q) (LiftToModTwoQ-ready) */
    for (k = 0; k < N; ++k)
        t->coeffs[k] = (int32_t)th.coeffs[k];
#endif
}

/* compute_t with the NTT pointwise (PT_NTT_PW) / inverse (PT_NTT_INV)
 * sub-buckets timed.  Only mat_mul_2q (the Sign commitment, PT_COMMIT)
 * uses this probed variant, so PT_NTT_* stay disjoint children of
 * PT_COMMIT; the shared (un-probed) compute_t still serves mat_mul_z1_2q
 * (Verify / Sign norm-reconstruction, PT_NORMCHECK / PT_VF_MATMUL).  The
 * probes are ((void)0) unless PROF_TIME, so the data path is identical. */
typedef struct {
    poly16 acc;
    poly16 prod;
} compute_t_buf;

static void compute_t_prof(poly *t, const poly16 *bh_i,
                           const poly16 Ahat_native[EM * ELL],
                           const poly16 *x0h, const poly16 xsh[ELL], int i,
                           compute_t_buf *buf)
{
    unsigned k;
    int j;
    (void)k; /* unused in the SIMD path (vectorized loops below) */
    {
        PROF_START(t_pw);
#ifdef SHUTTLE_ROUNDING_SIMD
        poly_pointwise_montgomery_simd(&buf->acc, bh_i, x0h);
        simd_pw_canon(&buf->acc);
        simd_poly16_negate(buf->acc.coeffs, N);
#else
        poly_pointwise_montgomery(&buf->acc, bh_i, x0h);
        for (k = 0; k < N; ++k)
            buf->acc.coeffs[k] = subm16(0, buf->acc.coeffs[k]);
#endif
        for (j = 0; j < ELL; ++j) {
#ifdef SHUTTLE_ROUNDING_SIMD
            poly_pointwise_montgomery_simd(
                &buf->prod, &Ahat_native[i * ELL + j], &xsh[j]);
            simd_pw_canon(&buf->prod);
#else
            poly_pointwise_montgomery(&buf->prod,
                                      &Ahat_native[i * ELL + j], &xsh[j]);
#endif
            poly16_add(&buf->acc, &buf->acc, &buf->prod);
        }
        PROF_STOP(PT_NTT_PW, t_pw);
    }
    {
        PROF_START(t_inv);
#ifdef SHUTTLE_ROUNDING_SIMD
        poly_invntt_tomont_simd(&buf->acc);
#else
        poly_invntt_tomont(&buf->acc);
#endif
        PROF_STOP(PT_NTT_INV, t_inv);
    }
#ifdef SHUTTLE_ROUNDING_SIMD
    simd_widen_u16_to_i32(t->coeffs, buf->acc.coeffs, N);
#else
    for (k = 0; k < N; ++k)
        t->coeffs[k] = (int32_t)buf->acc.coeffs[k];
#endif
}

#ifdef SHUTTLE_ROUNDING_SIMD
/* The signer's mask y' = CompressY(y) is small: SampleY outputs
 * y = +-(WIDE_K*x + lo) with the CDT index x <= WIDE_RCDT_LEN and
 * 0 <= lo < WIDE_K, and CompressY divides by an alpha >= 1 with rounding,
 * so |y'| <= YP_MAX < q.  For such inputs freeze(v) is one conditional add
 * of q, and freeze(t + v) for t in [0,q) is one conditional add and one
 * conditional subtract of q.  mat_mul_2q_native (and mat_mul_2q) is only
 * called by Sign on y'. */
#    define YP_MAX (WIDE_K * WIDE_RCDT_LEN + WIDE_K - 1)
_Static_assert(YP_MAX < Q, "|y'| < q");
_Static_assert(ALPHA_1 >= 1 && ALPHA_S >= 1 && ALPHA_E >= 1,
               "CompressY never grows a coefficient");

/* poly_small_to_ntt_dom: poly_to_ntt_dom for |coeff| < q. */
static void poly_small_to_ntt_dom(poly16 *out, const poly *in)
{
    const __m256i vq = _mm256_set1_epi32((int)Q);
    unsigned k;
    for (k = 0; k < N; k += 16) {
        __m256i a = _mm256_loadu_si256((const __m256i *)&in->coeffs[k]);
        __m256i b =
            _mm256_loadu_si256((const __m256i *)&in->coeffs[k + 8]);
        a = _mm256_add_epi32(
            a, _mm256_and_si256(_mm256_srai_epi32(a, 31), vq));
        b = _mm256_add_epi32(
            b, _mm256_and_si256(_mm256_srai_epi32(b, 31), vq));
        _mm256_storeu_si256(
            (__m256i *)&out->coeffs[k],
            _mm256_permute4x64_epi64(_mm256_packus_epi32(a, b), 0xD8));
    }
    poly_ntt_simd(out);
}
#endif

void mat_mul_2q_native(poly comY[EM], const poly yp[KVEC],
                       const poly16 bhat[EM],
                       const poly16 Ahat_native[EM * ELL])
{
    struct {
        poly16 x0h;
        poly16 xsh[ELL];
        compute_t_buf tbuf;
        poly t;
    } sec;
    int i, j;
    unsigned k;

    {
        PROF_START(t_fwd);
#ifdef SHUTTLE_ROUNDING_SIMD
        poly_small_to_ntt_dom(&sec.x0h, &yp[0]);
        for (j = 0; j < ELL; ++j)
            poly_small_to_ntt_dom(&sec.xsh[j], &yp[1 + j]);
#else
        poly_to_ntt_dom(&sec.x0h, &yp[0]);
        for (j = 0; j < ELL; ++j)
            poly_to_ntt_dom(&sec.xsh[j], &yp[1 + j]);
#endif
        PROF_STOP(PT_NTT_FWD, t_fwd);
    }

    for (i = 0; i < EM; ++i) {
        compute_t_prof(&sec.t, &bhat[i], Ahat_native, &sec.x0h, sec.xsh, i,
                       &sec.tbuf);
#ifdef SHUTTLE_ROUNDING_SIMD
        {
            const simdv vone = simdv_set1(1);
            const simdv vq = simdv_set1((int)Q);
            const simdv vqm1 = simdv_set1((int)Q - 1);
            const simdv vdq = simdv_set1((int)DQ);
            for (k = 0; k < N; k += SIMD_W) {
                /* t in [0,q) and |y'| < q: t + y' in (-q, 2q) */
                simdv tv =
                    simdv_add(simdv_load(&sec.t.coeffs[k]),
                              simdv_load(&yp[1 + ELL + i].coeffs[k]));
                tv = simdv_add(tv, simdv_and(simdv_srai(tv, 31), vq));
                tv = simdv_sub(
                    tv, simdv_and(_mm256_cmpgt_epi32(tv, vqm1), vq));
                simdv v = simdv_add(tv, tv);
                if (i == 0) {
                    simdv par =
                        simdv_and(simdv_load(&yp[0].coeffs[k]), vone);
                    v = simdv_add(v, simdv_mullo(vq, par));
                }
                simdv neg =
                    simdv_srai(simdv_sub(simdv_sub(vdq, vone), v), 31);
                v = simdv_sub(v, simdv_and(neg, vdq));
                simdv_store(&comY[i].coeffs[k], v);
            }
        }
#else
        for (k = 0; k < N; ++k)
            sec.t.coeffs[k] += yp[1 + ELL + i].coeffs[k];
        for (k = 0; k < N; ++k)
            sec.t.coeffs[k] = freeze(sec.t.coeffs[k]);
        for (k = 0; k < N; ++k) {
            int32_t v = 2 * sec.t.coeffs[k];
            if (i == 0)
                v += (int32_t)Q * (yp[0].coeffs[k] & 1);
            v -= ((DQ - 1 - v) >> 31) & DQ;
            comY[i].coeffs[k] = v;
        }
#endif
    }
    shuttle_zeroize(&sec, sizeof(sec));
}

void mat_mul_2q(poly comY[EM], const poly yp[KVEC], const poly16 bhat[EM],
                const poly16 Ahat[EM * ELL])
{
#ifdef SHUTTLE_ROUNDING_SIMD
    poly16 Ahat_n[EM * ELL];
    int i;
    for (i = 0; i < EM * ELL; ++i)
        import_cached(&Ahat_n[i], &Ahat[i]);
    mat_mul_2q_native(comY, yp, bhat, Ahat_n);
#else
    mat_mul_2q_native(comY, yp, bhat, Ahat);
#endif
}

void mat_mul_z1_2q(poly comY_tilde[EM], const poly z1[Z1LEN],
                   const poly *c, const poly16 bhat[EM],
                   const poly16 Ahat[EM * ELL])
{
    /* Verifier: z1 = (z0, zs), length Z1LEN = 1+ELL; NO e-block (z2 is
     * reconstructed via the hint, so the matrix has only 1+ELL columns and
     * there is no x_e add).  The challenge c carries the -q*c*j term. */
    poly16 z0h, zsh[ELL];
    int i, j;
    unsigned k;
#ifdef SHUTTLE_ROUNDING_SIMD
    /* Same operand layout as mat_mul_2q: bhat is cached backend-native
     * (poly_ntt_cache) and feeds the SIMD pointwise directly; only the
     * canonical Ahat is imported (nttunpack) into native order. */
    const poly16 *bhat_n = bhat;
    poly16 Ahat_n[EM * ELL];
    for (i = 0; i < EM * ELL; ++i)
        import_cached(&Ahat_n[i], &Ahat[i]);
#else
    const poly16 *bhat_n = bhat;
    const poly16 *Ahat_n = Ahat;
#endif

    poly_to_ntt_dom(&z0h, &z1[0]); /* native order (poly_ntt_simd) */
    for (j = 0; j < ELL; ++j)
        poly_to_ntt_dom(&zsh[j], &z1[1 + j]);

    for (i = 0; i < EM; ++i) {
        poly t;
        compute_t(&t, &bhat_n[i], Ahat_n, &z0h, zsh,
                  i); /* t = -bhat_i.z0 + (Ahat.zs)_i, already [0,q) */
#ifdef SHUTTLE_ROUNDING_SIMD
        /* SIMD lift: v = 2*t (+ q*parity(z0) - q*parity(c) when i==0),
         * reduced to [0,2q) by one masked conditional ADD then one masked
         * conditional SUBTRACT.  Bit-exact to the scalar sequence below.
         */
        {
            const simdv vone = simdv_set1(1);
            const simdv vq = simdv_set1((int)Q);
            const simdv vdq = simdv_set1((int)DQ);
            for (k = 0; k < N; k += SIMD_W) {
                simdv tv = simdv_load(&t.coeffs[k]);
                simdv v = simdv_add(tv, tv); /* 2*t */
                if (i == 0) {
                    simdv pz =
                        simdv_and(simdv_load(&z1[0].coeffs[k]), vone);
                    simdv pc = simdv_and(simdv_load(&c->coeffs[k]), vone);
                    v = simdv_add(v, simdv_mullo(vq, pz));
                    v = simdv_sub(v, simdv_mullo(vq, pc));
                }
                /* +DQ if v<0 -> [0,3q) */
                v = simdv_add(v, simdv_and(simdv_srai(v, 31), vdq));
                /* -DQ if v>=DQ -> [0,2q) */
                simdv neg =
                    simdv_srai(simdv_sub(simdv_sub(vdq, vone), v), 31);
                v = simdv_sub(v, simdv_and(neg, vdq));
                simdv_store(&comY_tilde[i].coeffs[k], v);
            }
        }
#else
        for (k = 0; k < N; ++k) {
            int32_t v = 2 * t.coeffs[k];
            if (i == 0) {
                /* RAW parities (z1[0] and c), not freeze()&1.
                 * v += q*(z0 parity) - q*(c parity)  (the -q*c*j of
                 * UseHint step 1 carried into the lift). */
                int32_t ck = c->coeffs[k] & 1;
                v += (int32_t)Q * (z1[0].coeffs[k] & 1);
                v -= (int32_t)Q * ck;
            }
            /* v in [-q,3q): mod-2q via one conditional ADD then one
             * conditional SUBTRACT (matches avx2/avx512; no Barrett). */
            v += (v >> 31) & DQ;            /* +DQ if v<0   -> [0,3q)  */
            v -= ((DQ - 1 - v) >> 31) & DQ; /* -DQ if v>=DQ -> [0,2q)  */
            comY_tilde[i].coeffs[k] = v;
        }
#endif
    }
}

void keygen_bproduct(poly b0[EM], const poly16 agen[EM],
                     const poly16 hAgen[EM * ELL], const poly s[ELL],
                     const poly e[EM])
{
    /* b_0 = agen + iNTT(hAgen o NTT(s)) + e   (mod q).  Same SIMD-NTT
     * machinery as mat_mul_2q: the canonical hAgen is imported ONCE into
     * backend-native slot order (nttunpack, shuffle-only); the fresh
     * secret s is forward-transformed via the SIMD NTT into native order;
     * the pointwise/accumulate/invntt then stay within native order.
     * Byte-exact to the scalar oracle by the same argument as mat_mul_2q
     * (validated by test_ntt_avx). */
    poly16 shat[ELL];
    int i, j;
    unsigned k;
#ifdef SHUTTLE_ROUNDING_SIMD
    /* Import the canonical hAgen into native order ONCE (hoisted out of
     * the EM row loop). */
    poly16 hAgen_n[EM * ELL];
    for (i = 0; i < EM * ELL; ++i)
        import_cached(&hAgen_n[i], &hAgen[i]);
#else
    const poly16 *hAgen_n = hAgen;
#endif

    /* NTT(s_j) ONCE per j, reused across all EM rows (shat widening
     * hoisted out of the i-loop). */
    for (j = 0; j < ELL; ++j)
        poly_to_ntt_dom(&shat[j], &s[j]);

    for (i = 0; i < EM; ++i) {
        poly16 acc, prod, th;
        for (j = 0; j < ELL; ++j) {
#ifdef SHUTTLE_ROUNDING_SIMD
            poly_pointwise_montgomery_simd(&prod, &hAgen_n[i * ELL + j],
                                           &shat[j]);
            simd_pw_canon(&prod); /* signed config: centered -> [0,q) */
#else
            poly_pointwise_montgomery(&prod, &hAgen_n[i * ELL + j],
                                      &shat[j]);
#endif
            if (j == 0)
                acc = prod;
            else
                poly16_add(&acc, &acc, &prod);
        }
        th = acc;
#ifdef SHUTTLE_ROUNDING_SIMD
        poly_invntt_tomont_simd(&th); /* -> [0,q) (canonicalized) */
        /* Vectorized glue: v = agen + th + e, freeze to [0,q). simd_freeze
         * == scalar freeze; the int32 widen of the uint16 th/agen lanes is
         * lossless (both in [0,q) < 2^16). */
        {
            int32_t agw[N], thw[N];
            simd_widen_u16_to_i32(agw, agen[i].coeffs, N);
            simd_widen_u16_to_i32(thw, th.coeffs, N);
            for (k = 0; k < N; k += SIMD_W) {
                simdv v =
                    simdv_add(simdv_load(&agw[k]), simdv_load(&thw[k]));
                v = simdv_add(v, simdv_load(&e[i].coeffs[k]));
                simdv_store(&b0[i].coeffs[k], simd_freeze(v));
            }
            shuttle_zeroize(thw, sizeof(thw));
        }
#else
        poly_invntt_tomont(&th); /* -> (hAgen.s)_i in [0,q) */
        for (k = 0; k < N; ++k) {
            int32_t v = (int32_t)agen[i].coeffs[k] +
                        (int32_t)th.coeffs[k] + e[i].coeffs[k];
            b0[i].coeffs[k] = freeze(v); /* [0,q) */
        }
#endif
        shuttle_zeroize(&acc, sizeof(acc));
        shuttle_zeroize(&prod, sizeof(prod));
        shuttle_zeroize(&th, sizeof(th));
    }
    shuttle_zeroize(shat, sizeof(shat));
}

#ifdef SHUTTLE_ROUNDING_SIMD
#    if SHUTTLE_NTT_SIGNED
_Static_assert(Q == 15361 && (MONT % 2) == 0 &&
                   (int64_t)BS_ENC * (MONT / 2) <= 22506 && BE_ENC < Q &&
                   ELL == 3,
               "signed key_relation_ok_ntt bounds");
static inline __m256i simd_red16_q15361(__m256i a)
{
    const __m256i vq = _mm256_set1_epi16(15361);
    const __m256i vv = _mm256_set1_epi16(273);
    const __m256i vrnd = _mm256_set1_epi16(512);
    __m256i h = _mm256_mulhrs_epi16(_mm256_mulhi_epi16(a, vv), vrnd);
    return _mm256_sub_epi16(a, _mm256_mullo_epi16(h, vq));
}
#    else
#        define KR_INV1 ((uint32_t)1u * (2u - (uint32_t)Q * 1u))
#        define KR_INV2 (KR_INV1 * (2u - (uint32_t)Q * KR_INV1))
#        define KR_INV3 (KR_INV2 * (2u - (uint32_t)Q * KR_INV2))
#        define KR_INV4 (KR_INV3 * (2u - (uint32_t)Q * KR_INV3))
#        define KEYREL_QINV32 (KR_INV4 * (2u - (uint32_t)Q * KR_INV4))
_Static_assert((uint32_t)((uint32_t)Q *KEYREL_QINV32) == 1u,
               "KEYREL_QINV32 == Q^-1 mod 2^32");
_Static_assert((int64_t)BS_ENC *MONT < (int64_t)Q && BE_ENC < Q,
               "unsigned key_relation_ok_ntt bounds");
#    endif

static inline void simd_pack_ep_modq(poly16 *dst, const poly *ep_i)
{
    const __m256i vq16 = _mm256_set1_epi16((int16_t)(uint16_t)Q);
    unsigned k;
    for (k = 0; k < N; k += 16) {
        __m256i a = _mm256_loadu_si256((const __m256i *)&ep_i->coeffs[k]);
        __m256i b =
            _mm256_loadu_si256((const __m256i *)&ep_i->coeffs[k + 8]);
        __m256i x =
            _mm256_permute4x64_epi64(_mm256_packs_epi32(a, b), 0xD8);
        x = _mm256_add_epi16(
            x, _mm256_and_si256(_mm256_srai_epi16(x, 15), vq16));
        _mm256_storeu_si256((__m256i *)&dst->coeffs[k], x);
    }
}

static inline void simd_pack_s_mont(poly16 *dst, const poly *s_j)
{
    const __m256i vq16 = _mm256_set1_epi16((int16_t)(uint16_t)Q);
    unsigned k;
#    if SHUTTLE_NTT_SIGNED
    const __m256i vhm = _mm256_set1_epi16((int16_t)(MONT / 2));
    const __m256i vhi = _mm256_set1_epi16((int16_t)(Q / 2));
    const __m256i vlo = _mm256_set1_epi16(-(int16_t)(Q / 2));
    for (k = 0; k < N; k += 16) {
        __m256i a = _mm256_loadu_si256((const __m256i *)&s_j->coeffs[k]);
        __m256i b =
            _mm256_loadu_si256((const __m256i *)&s_j->coeffs[k + 8]);
        __m256i x =
            _mm256_permute4x64_epi64(_mm256_packs_epi32(a, b), 0xD8);
        __m256i u = _mm256_mullo_epi16(x, vhm);
        u = _mm256_sub_epi16(
            u, _mm256_and_si256(_mm256_cmpgt_epi16(u, vhi), vq16));
        u = _mm256_add_epi16(
            u, _mm256_and_si256(_mm256_cmpgt_epi16(vlo, u), vq16));
        __m256i v = _mm256_add_epi16(u, u);
        v = _mm256_add_epi16(
            v, _mm256_and_si256(_mm256_srai_epi16(v, 15), vq16));
        _mm256_storeu_si256((__m256i *)&dst->coeffs[k], v);
    }
#    else
    const __m256i vmont16 = _mm256_set1_epi16((int16_t)(uint16_t)MONT);
    for (k = 0; k < N; k += 16) {
        __m256i a = _mm256_loadu_si256((const __m256i *)&s_j->coeffs[k]);
        __m256i b =
            _mm256_loadu_si256((const __m256i *)&s_j->coeffs[k + 8]);
        __m256i x =
            _mm256_permute4x64_epi64(_mm256_packs_epi32(a, b), 0xD8);
        __m256i p = _mm256_mullo_epi16(x, vmont16);
        p = _mm256_add_epi16(
            p, _mm256_and_si256(_mm256_srai_epi16(x, 15), vq16));
        _mm256_storeu_si256((__m256i *)&dst->coeffs[k], p);
    }
#    endif
}
#endif

int key_relation_ok_ntt(const poly16 bhat[EM],
                        const poly16 Ahat_native[EM * ELL],
                        const poly s[ELL], const poly ep[EM])
{
    struct {
        poly16 shat[ELL];
        poly16 ehat;
#ifdef SHUTTLE_ROUNDING_SIMD
        poly16 p[ELL];
#else
        poly16 acc;
        poly16 prod;
#endif
    } sec;
    uint32_t diff = 0;
    int i, j;
    unsigned k;

#ifdef SHUTTLE_ROUNDING_SIMD
    __m256i vdiff = _mm256_setzero_si256();
    /* Forward-NTT (MONT * s_j mod q) into backend-native order so that
     * pointwise Montgomery products Ahat_native[i][j] o shat[j] cancel
     * R^-1 and match bhat_i - NTT(e'_i) without any inverse NTT. */
    for (j = 0; j < ELL; ++j) {
        simd_pack_s_mont(&sec.shat[j], &s[j]);
        poly_ntt_simd(&sec.shat[j]);
    }

    for (i = 0; i < EM; ++i) {
        simd_pack_ep_modq(&sec.ehat, &ep[i]);
        poly_ntt_simd(&sec.ehat);

        for (j = 0; j < ELL; ++j)
            poly_pointwise_montgomery_simd(
                &sec.p[j], &Ahat_native[i * ELL + j], &sec.shat[j]);

#    if SHUTTLE_NTT_SIGNED
        /* Each dmul output lies in [-8582, 8582], so p[0]+p[1]+p[2] fits
         * in int16 and red16 reduces any int16 into [-7686, 7686] (< Q).
         */
        for (k = 0; k < N; k += 16) {
            __m256i bv = simd_red16_q15361(
                _mm256_loadu_si256((const __m256i *)&bhat[i].coeffs[k]));
            __m256i ev = simd_red16_q15361(
                _mm256_loadu_si256((const __m256i *)&sec.ehat.coeffs[k]));
            __m256i s012 = _mm256_add_epi16(
                _mm256_loadu_si256((const __m256i *)&sec.p[0].coeffs[k]),
                _mm256_add_epi16(
                    _mm256_loadu_si256(
                        (const __m256i *)&sec.p[1].coeffs[k]),
                    _mm256_loadu_si256(
                        (const __m256i *)&sec.p[2].coeffs[k])));
            __m256i rv = simd_red16_q15361(s012);
            __m256i d = simd_red16_q15361(
                _mm256_sub_epi16(_mm256_sub_epi16(bv, ev), rv));
            vdiff = _mm256_or_si256(vdiff, d);
        }
#    else
        /* Exact divisibility mod odd Q: sum = Q + ehat + sum_j p[j] - bhat
         * lies in (-Q, (2*ELL + 3)*Q), so sum == 0 (mod Q) iff
         * (uint32_t)sum * Q^-1 mod 2^32 <= 2*ELL + 2. */
        {
            const __m256i vz = _mm256_setzero_si256();
            const __m256i vq32 = _mm256_set1_epi32((int)Q);
            const __m256i vqinv = _mm256_set1_epi32((int)KEYREL_QINV32);
            const __m256i vsign = _mm256_set1_epi32((int)0x80000000u);
            const __m256i vmax = _mm256_set1_epi32(
                (int)((uint32_t)(2 * ELL + 2) ^ 0x80000000u));
            for (k = 0; k < N; k += 16) {
                __m256i bv = _mm256_loadu_si256(
                    (const __m256i *)&bhat[i].coeffs[k]);
                __m256i ev = _mm256_loadu_si256(
                    (const __m256i *)&sec.ehat.coeffs[k]);
                __m256i s0 = _mm256_sub_epi32(
                    _mm256_add_epi32(vq32, _mm256_unpacklo_epi16(ev, vz)),
                    _mm256_unpacklo_epi16(bv, vz));
                __m256i s1 = _mm256_sub_epi32(
                    _mm256_add_epi32(vq32, _mm256_unpackhi_epi16(ev, vz)),
                    _mm256_unpackhi_epi16(bv, vz));
                for (j = 0; j < ELL; ++j) {
                    __m256i pj = _mm256_loadu_si256(
                        (const __m256i *)&sec.p[j].coeffs[k]);
                    s0 = _mm256_add_epi32(s0,
                                          _mm256_unpacklo_epi16(pj, vz));
                    s1 = _mm256_add_epi32(s1,
                                          _mm256_unpackhi_epi16(pj, vz));
                }
                __m256i q0 = _mm256_mullo_epi32(s0, vqinv);
                __m256i q1 = _mm256_mullo_epi32(s1, vqinv);
                vdiff = _mm256_or_si256(
                    vdiff, _mm256_or_si256(
                               _mm256_cmpgt_epi32(
                                   _mm256_xor_si256(q0, vsign), vmax),
                               _mm256_cmpgt_epi32(
                                   _mm256_xor_si256(q1, vsign), vmax)));
            }
        }
#    endif
    }
    diff = (uint32_t)(_mm256_movemask_epi8(_mm256_cmpeq_epi8(
                          vdiff, _mm256_setzero_si256())) ^
                      -1);
#else
    for (j = 0; j < ELL; ++j) {
        for (k = 0; k < N; ++k)
            sec.shat[j].coeffs[k] =
                (uint16_t)freeze(s[j].coeffs[k] * (int32_t)MONT);
        poly_ntt(&sec.shat[j]);
    }
    for (i = 0; i < EM; ++i) {
        for (k = 0; k < N; ++k)
            sec.ehat.coeffs[k] = (uint16_t)freeze(ep[i].coeffs[k]);
        poly_ntt(&sec.ehat);
        for (j = 0; j < ELL; ++j) {
            if (j == 0)
                poly_pointwise_montgomery(
                    &sec.acc, &Ahat_native[i * ELL + 0], &sec.shat[0]);
            else {
                poly_pointwise_montgomery(
                    &sec.prod, &Ahat_native[i * ELL + j], &sec.shat[j]);
                poly16_add(&sec.acc, &sec.acc, &sec.prod);
            }
        }
        for (k = 0; k < N; ++k) {
            uint16_t lhs = subm16(bhat[i].coeffs[k], sec.ehat.coeffs[k]);
            diff |= (uint32_t)(lhs ^ sec.acc.coeffs[k]);
        }
    }
#endif
    shuttle_zeroize(&sec, sizeof(sec));
    return (int)(1u ^ (ct_barrier_u32((diff | (0u - diff)) >> 31) & 1u));
}

#if defined(SHUTTLE_ROUNDING_SIMD) && SHUTTLE_MODE == 512
static inline void simd_poly16_rev(poly16 *dst, const poly16 *src)
{
    const __m256i shuf = _mm256_setr_epi8(
        14, 15, 12, 13, 10, 11, 8, 9, 6, 7, 4, 5, 2, 3, 0, 1, 14, 15, 12,
        13, 10, 11, 8, 9, 6, 7, 4, 5, 2, 3, 0, 1);
    unsigned k;
    for (k = 0; k < N; k += 16) {
        __m256i v = _mm256_loadu_si256((const __m256i *)&src->coeffs[k]);
        __m256i t = _mm256_shuffle_epi8(v, shuf);
        __m256i r = _mm256_permute2x128_si256(t, t, 0x01);
        _mm256_storeu_si256((__m256i *)&dst->coeffs[N - 16u - k], r);
    }
}

int key_relation_and_corr_ntt(int32_t sk_corr[N], poly16 shat_out[ELL],
                              poly16 ehat_out[EM], const poly16 bhat[EM],
                              const poly16 Ahat_native[EM * ELL],
                              const poly s[ELL], const poly ep[EM])
{
    union {
        poly16 p[ELL];
        struct {
            poly16 acc;
            poly16 acc_e;
            poly16 rev;
            poly16 prod;
        } c;
    } sec;
    uint32_t diff = 0;
    int rel_ok, norm_ok;
    int64_t S0, E0, V;
    int i, j;
    unsigned k;
    __m256i vdiff = _mm256_setzero_si256();

    for (j = 0; j < ELL; ++j) {
        simd_pack_s_mont(&shat_out[j], &s[j]);
        poly_ntt_simd(&shat_out[j]);
    }

    for (i = 0; i < EM; ++i) {
        const __m256i vz = _mm256_setzero_si256();
        const __m256i vq32 = _mm256_set1_epi32((int)Q);
        const __m256i vqinv = _mm256_set1_epi32((int)KEYREL_QINV32);
        const __m256i vsign = _mm256_set1_epi32((int)0x80000000u);
        const __m256i vmax = _mm256_set1_epi32(
            (int)((uint32_t)(2 * ELL + 2) ^ 0x80000000u));

        simd_pack_ep_modq(&ehat_out[i], &ep[i]);
        poly_ntt_simd(&ehat_out[i]);

        for (j = 0; j < ELL; ++j)
            poly_pointwise_montgomery_simd(
                &sec.p[j], &Ahat_native[i * ELL + j], &shat_out[j]);

        for (k = 0; k < N; k += 16) {
            __m256i bv =
                _mm256_loadu_si256((const __m256i *)&bhat[i].coeffs[k]);
            __m256i ev = _mm256_loadu_si256(
                (const __m256i *)&ehat_out[i].coeffs[k]);
            __m256i s0 = _mm256_sub_epi32(
                _mm256_add_epi32(vq32, _mm256_unpacklo_epi16(ev, vz)),
                _mm256_unpacklo_epi16(bv, vz));
            __m256i s1 = _mm256_sub_epi32(
                _mm256_add_epi32(vq32, _mm256_unpackhi_epi16(ev, vz)),
                _mm256_unpackhi_epi16(bv, vz));
            for (j = 0; j < ELL; ++j) {
                __m256i pj = _mm256_loadu_si256(
                    (const __m256i *)&sec.p[j].coeffs[k]);
                s0 = _mm256_add_epi32(s0, _mm256_unpacklo_epi16(pj, vz));
                s1 = _mm256_add_epi32(s1, _mm256_unpackhi_epi16(pj, vz));
            }
            {
                __m256i q0 = _mm256_mullo_epi32(s0, vqinv);
                __m256i q1 = _mm256_mullo_epi32(s1, vqinv);
                vdiff = _mm256_or_si256(
                    vdiff, _mm256_or_si256(
                               _mm256_cmpgt_epi32(
                                   _mm256_xor_si256(q0, vsign), vmax),
                               _mm256_cmpgt_epi32(
                                   _mm256_xor_si256(q1, vsign), vmax)));
            }
        }
    }
    diff = (uint32_t)(_mm256_movemask_epi8(_mm256_cmpeq_epi8(
                          vdiff, _mm256_setzero_si256())) ^
                      -1);
    rel_ok = (int)(1u ^ (ct_barrier_u32((diff | (0u - diff)) >> 31) & 1u));

    S0 = poly_array_sqnorm(s, (unsigned)ELL);
    E0 = poly_array_sqnorm(ep, (unsigned)EM);
    V = (int64_t)ALPHA_1 * ALPHA_1 + (int64_t)(ALPHA_S * ALPHA_S) * S0 +
        (int64_t)(ALPHA_E * ALPHA_E) * E0;
    norm_ok = (int)(1u ^ ct_lt_u64((uint64_t)(BK_SQ - BK_LOW_SQ),
                                   (uint64_t)V - (uint64_t)BK_LOW_SQ));

    /* Exact autocorrelation C[d] = <sk_tilde, sk_tilde * X^d> via 2 iNTTs,
     * reusing shat and ehat.  53824 == 2^-16 mod 59393, so one pointwise
     * multiply by 53824 scales acc by R^-2 mod Q. */
    {
        enum { MONT_INV_512 = 53824u };
        _Static_assert(((uint64_t)MONT_INV_512 * 65536u) % Q == 1u,
                       "MONT_INV_512 == R^-1 mod Q");
        const __m256i vrinv16 =
            _mm256_set1_epi16((int16_t)(uint16_t)MONT_INV_512);
        const __m256i vq32 = _mm256_set1_epi32((int)Q);
        const __m256i vhalfq = _mm256_set1_epi32((int)(Q / 2));
        const __m256i vas2 = _mm256_set1_epi32((int)(ALPHA_S * ALPHA_S));
        const __m256i vae2 = _mm256_set1_epi32((int)(ALPHA_E * ALPHA_E));

        for (j = 0; j < ELL; ++j) {
            simd_poly16_rev(&sec.c.rev, &shat_out[j]);
            poly_pointwise_montgomery_simd(&sec.c.prod, &shat_out[j],
                                           &sec.c.rev);
            if (j == 0)
                sec.c.acc = sec.c.prod;
            else
                poly16_add(&sec.c.acc, &sec.c.acc, &sec.c.prod);
        }
        for (k = 0; k < N; k += 16)
            _mm256_storeu_si256((__m256i *)&sec.c.rev.coeffs[k], vrinv16);
        poly_pointwise_montgomery_simd(&sec.c.acc, &sec.c.acc, &sec.c.rev);
        poly_invntt_tomont_simd(&sec.c.acc);

        for (i = 0; i < EM; ++i) {
            simd_poly16_rev(&sec.c.rev, &ehat_out[i]);
            poly_pointwise_montgomery_simd(&sec.c.prod, &ehat_out[i],
                                           &sec.c.rev);
            if (i == 0)
                sec.c.acc_e = sec.c.prod;
            else
                poly16_add(&sec.c.acc_e, &sec.c.acc_e, &sec.c.prod);
        }
        poly_invntt_tomont_simd(&sec.c.acc_e);

        for (k = 0; k < N; k += 8) {
            __m256i sv = _mm256_cvtepu16_epi32(
                _mm_loadu_si128((const __m128i *)&sec.c.acc.coeffs[k]));
            __m256i ev = _mm256_cvtepu16_epi32(
                _mm_loadu_si128((const __m128i *)&sec.c.acc_e.coeffs[k]));
            sv = _mm256_sub_epi32(
                sv,
                _mm256_and_si256(_mm256_cmpgt_epi32(sv, vhalfq), vq32));
            ev = _mm256_sub_epi32(
                ev,
                _mm256_and_si256(_mm256_cmpgt_epi32(ev, vhalfq), vq32));
            _mm256_storeu_si256(
                (__m256i *)&sk_corr[k],
                _mm256_add_epi32(_mm256_mullo_epi32(sv, vas2),
                                 _mm256_mullo_epi32(ev, vae2)));
        }
        sk_corr[0] = (int32_t)V;
    }

    shuttle_zeroize(&sec, sizeof(sec));
    return rel_ok & norm_ok;
}

/* Reconstruct compressed z = yp - [1, s, e'] * c' directly in the NTT
 * domain reusing shat (MONT * NTT(s)) and ehat (NTT(e')). */
void irs_finish_z_ntt(poly z[KVEC], const poly yp[KVEC],
                      const unsigned short *jl, const int16_t *ev,
                      unsigned int cnt, const poly16 shat[ELL],
                      const poly16 ehat[EM])
{
    struct {
        poly16 chat;
        poly16 chat_rinv;
        poly16 prod;
        poly16 ones;
    } sec;
    const __m256i vone16 = _mm256_set1_epi16(1);
    const __m256i vq32 = _mm256_set1_epi32((int)Q);
    const __m256i vhalfq = _mm256_set1_epi32((int)(Q / 2));
    unsigned int s, k;
    int i;

    memmove(&z[0], &yp[0], sizeof(poly));
    if (cnt == 0u) {
        memmove(&z[1], &yp[1], (KVEC - 1) * sizeof(poly));
        return;
    }

    memset(&sec.chat, 0, sizeof(sec.chat));
    for (s = 0; s < cnt; ++s) {
        int32_t e = (int32_t)ct_barrier_u32((uint32_t)(int32_t)ev[s]);
        int32_t m = e >> 31; /* ct: no branch; 0 if +1, -1 if -1 */
        z[0].coeffs[jl[s]] -= e;
        sec.chat.coeffs[jl[s]] = (uint16_t)(1 + (m & ((int32_t)Q - 2)));
    }
    poly_ntt_simd(&sec.chat);

    for (k = 0; k < N; k += 16)
        _mm256_storeu_si256((__m256i *)&sec.ones.coeffs[k], vone16);
    poly_pointwise_montgomery_simd(&sec.chat_rinv, &sec.chat, &sec.ones);

    for (i = 0; i < ELL; ++i) {
        poly_pointwise_montgomery_simd(&sec.prod, &sec.chat_rinv,
                                       &shat[i]);
        poly_invntt_tomont_simd(&sec.prod);
        for (k = 0; k < N; k += 8) {
            __m256i pv = _mm256_cvtepu16_epi32(
                _mm_loadu_si128((const __m128i *)&sec.prod.coeffs[k]));
            pv = _mm256_sub_epi32(
                pv,
                _mm256_and_si256(_mm256_cmpgt_epi32(pv, vhalfq), vq32));
            _mm256_storeu_si256(
                (__m256i *)&z[1 + i].coeffs[k],
                _mm256_sub_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&yp[1 + i].coeffs[k]),
                    pv));
        }
    }

    for (i = 0; i < EM; ++i) {
        poly_pointwise_montgomery_simd(&sec.prod, &sec.chat, &ehat[i]);
        poly_invntt_tomont_simd(&sec.prod);
        for (k = 0; k < N; k += 8) {
            __m256i pv = _mm256_cvtepu16_epi32(
                _mm_loadu_si128((const __m128i *)&sec.prod.coeffs[k]));
            pv = _mm256_sub_epi32(
                pv,
                _mm256_and_si256(_mm256_cmpgt_epi32(pv, vhalfq), vq32));
            _mm256_storeu_si256(
                (__m256i *)&z[1 + ELL + i].coeffs[k],
                _mm256_sub_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&yp[1 + ELL + i].coeffs[k]),
                    pv));
        }
    }

    shuttle_zeroize(&sec, sizeof(sec));
}
#endif

/* ====================================================================== *
 *  highbits / hint (alg:makehint, alg:usehint LIVE mod-q) *
 * ======================================================================
 */

int32_t highbits_reduced(int32_t x)
{
    /* x in [0,2q).  round-to-nearest /alpha_h (alpha_h a power of two): a
     * +alpha_h/2 bias then a right shift.  x is non-negative so no sign
     * dance. */
    int32_t b = (x + ((int32_t)ALPHA_H >> 1)) >> LOG2_ALPHA_H;
    /* b can reach H_h (x near 2q-1); ONE masked subtract folds into
     * [0,H_h) (b <= H_h, never >= 2H_h -- a FOLD, not a general mod H_h;
     * range-check). */
    uint32_t mge = ct_ge_i32_mask(b, (int32_t)HH);
    b -= (int32_t)(mge & (uint32_t)HH); /* ct: no branch */
    return b;                           /* [0, H_h) */
}

int32_t hbvalue(int32_t bucket)
{
    return (int32_t)ALPHA_H * bucket;
}

void make_hint(poly h[EM], const poly comY[EM], const poly z2[EM])
{
    int p;
    unsigned i;
    for (p = 0; p < EM; ++p) {
#ifdef SHUTTLE_ROUNDING_SIMD
        /* SIMD over the inner N coeffs (precondition: comY in [0,2q)).
         * Reducing z2 mod q first keeps w - 2*z2r in (-2q, 2q) across all
         * int32 z2 inputs since 2*(z2 mod q) == 2*z2 (mod 2q). */
        for (i = 0; i < N; i += SIMD_W) {
            simdv w = simdv_load(&comY[p].coeffs[i]);
            simdv z2r = simd_freeze(simdv_load(&z2[p].coeffs[i]));
            simdv wt = simd_caddq2(simdv_sub(w, simdv_slli(z2r, 1)));
            simdv hb = simdv_sub(simd_highbits_reduced(w),
                                 simd_highbits_reduced(wt));
            simdv_store(&h[p].coeffs[i], simd_centermod_Hh(hb));
        }
#else
        for (i = 0; i < N; ++i) {
            int32_t w = comY[p].coeffs[i]; /* precondition: in [0,2q) */
            /* Reduce z2 to [0,q) first so w - 2*z2r stays in (-2q, 2q)
             * without signed overflow over any int32 z2. */
            int32_t z2r = freeze(z2[p].coeffs[i]);
            int32_t wt = caddq2(w - 2 * z2r);
            int32_t hb = highbits_reduced(w) - highbits_reduced(wt);
            /* hb in (-H_h, H_h): fold into [0,H_h) with one masked add. */
            h[p].coeffs[i] = centermod_Hh(hb);
        }
#endif
    }
}

void use_hint(poly comY_h[EM], poly z2p[EM], const poly h[EM],
              const poly comY_tilde[EM], const poly *comY0p)
{
    int p;
    unsigned i;
    for (p = 0; p < EM; ++p) {
#ifdef SHUTTLE_ROUNDING_SIMD
        /* SIMD over the inner N coeffs (SIMD_W int32 / vector).  Lane-wise
         * mirror of the scalar body: highbits_reduced + addmod_Hh fold,
         * then alpha_h*cyh + c0, then ((.)-wt)>>1 centered mod q.  c0 =
         * comY0p only for p==0 (j kills the rest), else 0. */
        for (i = 0; i < N; i += SIMD_W) {
            simdv wt = simdv_load(&comY_tilde[p].coeffs[i]);
            simdv c0 = (p == 0) ? simdv_load(&comY0p->coeffs[i])
                                : simdv_setzero();
            simdv hb = simd_highbits_reduced(wt);
            simdv cyh =
                simd_addmod_Hh(simdv_add(simdv_load(&h[p].coeffs[i]), hb));
            simdv_store(&comY_h[p].coeffs[i], cyh);
            simdv app = simdv_add(simdv_slli(cyh, LOG2_ALPHA_H), c0);
            simdv even = simdv_sub(app, wt);
            simdv z2 = simd_bmodpm_q(simdv_srai(even, 1)); /* arith /2 */
            simdv_store(&z2p[p].coeffs[i], z2);
        }
#else
        for (i = 0; i < N; ++i) {
            int32_t wt = comY_tilde[p].coeffs[i]; /* in [0,2q)        */
            /* comY0p is LSB(z0-c)*j: only the FIRST poly slot is nonzero;
             * elsewhere comY0p is 0 (j kills the rest). */
            int32_t c0 = (p == 0) ? comY0p->coeffs[i] : 0;
            /* comY_h = (h + highbits(comY_tilde)) mod H_h.  Both addends
             * are in [0,H_h), so the sum is in [0, 2*H_h): one masked
             * subtract folds it (range-check fold, not a wrap). */
            int32_t cyh = addmod_Hh(h[p].coeffs[i] + highbits_reduced(wt));
            comY_h[p].coeffs[i] = cyh;
            /* comY_app = alpha_h*comY_h + comY0p  (plain, in [0,2q) since
             * comY_h < H_h and comY0p in {0,1}). */
            int32_t app = hbvalue(cyh) + c0;
            /* z2' = ((comY_app - comY_tilde)/2) bmodpm q.  The bracket is
             * EVEN by the commitment-parity lemma, so the /2 is exact (no
             * rounding); an off-by-one in the LSB lift would make it odd.
             */
            int32_t even = app - wt;
            z2p[p].coeffs[i] = bmodpm_q(even >> 1); /* arithmetic /2 */
        }
#endif
    }
}

void recon_comY0p(poly *comY0p, const poly *z0, const poly *c)
{
    unsigned i;
    /* comY0p = LSB(z0 - c) * j: since 2q is even, LSB_{2q}(z0 - c) equals
     * (z0 ^ c) & 1 over Z without signed subtraction. */
#ifdef SHUTTLE_ROUNDING_SIMD
    const simdv vone = simdv_set1(1);
    for (i = 0; i < N; i += SIMD_W) {
        simdv d = simdv_xor(simdv_load(&z0->coeffs[i]),
                            simdv_load(&c->coeffs[i]));
        simdv_store(&comY0p->coeffs[i], simdv_and(d, vone));
    }
#else
    for (i = 0; i < N; ++i)
        comY0p->coeffs[i] =
            (int32_t)(((uint32_t)z0->coeffs[i] ^ (uint32_t)c->coeffs[i]) &
                      1u);
#endif
}

/* ====================================================================== *
 *  norm gates (compare-of-squares, no sqrt, constant-time)               *
 * ======================================================================
 */

int64_t poly_array_sqnorm(const poly *v, unsigned int len)
{
    int64_t acc = 0;
    unsigned int p;
    for (p = 0; p < len; ++p)
        acc += poly_sqnorm(&v[p]); /* centered sum c_k^2 in int64 */
    return acc;
}

int keygen_norm_ok(const poly stretched[KVEC])
{
    int64_t nsq = poly_array_sqnorm(stretched, (unsigned)KVEC);
    /* Closed window, inclusive both ends: accept iff
     * BK_LOW_SQ <= nsq <= BK_SQ.  Branchless comparison; the CALLER
     * branches on the PUBLIC accept/reject outcome (KeyGen-only -> no
     * signing-time leak). */
    int ge_lo = (nsq >= BK_LOW_SQ);
    int le_hi = (nsq <= BK_SQ);
    return ge_lo & le_hi;
}

static uint32_t poly_zero_count(const poly *a)
{
#ifdef SHUTTLE_ROUNDING_SIMD
    return simd_poly_zero_count(a->coeffs, N);
#else
    uint32_t zcnt = 0;
    unsigned int i;
    for (i = 0; i < N; ++i)
        zcnt += 1u ^ ct_is_nonzero_u32((uint32_t)a->coeffs[i]);
    return zcnt;
#endif
}

int mask_zero_ok(const poly y[KVEC])
{
    /* Per-polynomial uncompressed-mask zero-count gate: accept iff
     *   zeros(y[0]) <= BY0_POLY_Z_MAX,
     *   zeros(y[j]) <= BYS_POLY_Z_MAX  for 1 <= j <= ELL,
     *   zeros(y[j]) <= BYE_POLY_Z_MAX  for 1 + ELL <= j < KVEC.
     * Every count lies in [0, N] with N <= 1024, so unsigned subtraction
     * (cap - zcnt) sets bit 31 iff zcnt > cap; ORing the borrow words
     * rejects without branching if any polynomial exceeds its cap. */
    uint32_t bad = (uint32_t)BY0_POLY_Z_MAX - poly_zero_count(&y[0]);
    int j;
    for (j = 1; j < 1 + ELL; ++j)
        bad |= (uint32_t)BYS_POLY_Z_MAX - poly_zero_count(&y[j]);
    for (j = 1 + ELL; j < KVEC; ++j)
        bad |= (uint32_t)BYE_POLY_Z_MAX - poly_zero_count(&y[j]);
    return (int)(1u ^ (ct_barrier_u32(bad >> 31) & 1u));
}

int mask_norm_ok(const poly yp[KVEC])
{
    /* Per-polynomial mask lower-norm gate: accept iff
     *   ||yp[0]||^2 >= BY0_POLY_LOW_SQ,
     *   ||yp[j]||^2 >= BYS_POLY_LOW_SQ  for 1 <= j <= ELL,
     *   ||yp[j]||^2 >= BYE_POLY_LOW_SQ  for 1 + ELL <= j < KVEC.
     * Every polynomial's squared norm is >= 0 and well below 2^62, so
     * unsigned subtraction sets bit 63 iff nsq < threshold; ORing the
     * borrow words rejects without branching if any polynomial falls
     * short.
     */
    uint64_t bad =
        (uint64_t)poly_sqnorm(&yp[0]) - (uint64_t)BY0_POLY_LOW_SQ;
    int j;
    for (j = 1; j < 1 + ELL; ++j)
        bad |= (uint64_t)poly_sqnorm(&yp[j]) - (uint64_t)BYS_POLY_LOW_SQ;
    for (j = 1 + ELL; j < KVEC; ++j)
        bad |= (uint64_t)poly_sqnorm(&yp[j]) - (uint64_t)BYE_POLY_LOW_SQ;
    return (int)(1u ^ (ct_barrier_u32((uint32_t)(bad >> 63)) & 1u));
}

int response_norm_ok(const poly z1[Z1LEN], const poly z2p[EM])
{
    int64_t nsq = poly_array_sqnorm(z1, (unsigned)Z1LEN);
    nsq += poly_array_sqnorm(z2p, (unsigned)EM);
    /* accept iff nsq <= BV_SQ (Sign rejects on strict '>'; Verify accepts
     * on
     * '<='; same boundary). */
    return (nsq <= BV_SQ);
}
