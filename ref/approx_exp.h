/*
 * approx_exp.h -- SHUTTLE SampleY Q63 acceptance threshold, integer-only
 * CT.
 *
 * Wraps the generated constant table in tools/approx_exp_poly.h (emitted
 * and exhaustively certified by tools/gen_approx_exp_poly.py;
 * independently verified against quadmath expq by
 * tools/verify_approx_exp_poly.c).  Shared across all three parameter sets
 * (SHUTTLE-128/256/512), since r = 825 and k = 256 are mode-independent.
 *
 * Pipeline (pure 64-bit unsigned integer arithmetic, bit-identical across
 * scalar and SIMD backends):
 *   num  = y * (y + 512 * x)                      (< 2^23 for x <= 36, y
 * <= 255) a60  = (num * I80) >> 20                      (Q60, I80 =
 * floor(2^80 / (2 r^2))) V    = (a60 >> 32) * (RCP >> 32) (32x32 -> 64
 * reciprocal estimate) m    = ((V + 2^53 - 1) >> 53) + 15            (n =
 * m >> 4 in [0, 6], j = m & 15) X    = (m * LB - (a60 << 8)) >> 4 (Q64
 * residual r in [15/16 ln2, ln2)) p    = Horner over C[6..0] with mulh3
 * (Q63, P(r) ~ exp(r) < 2) W    = mulh3(p, T[j]) (Q62, T[j] = round(2^63 *
 * 2^(-j/16))) thr  = (W << 1) >> n                          (Q63 Bernoulli
 * threshold)
 *
 * Constant time:
 *   - No 128-bit integer extension needed: both (num * I80) >> 20 and X
 * split cleanly into 32x32 -> 64 products matching SIMD vpmuludq.
 *   - T[j] is fetched by a full 16-entry scan masked through
 * ct_barrier_u64, so memory addresses are independent of j.
 *   - Worst-case relative error across all 37 x 256 = 9472 points is
 *     eta = 2^-56.573 (< 2^-56), certified at generation time.
 */
#ifndef SHUTTLE_APPROX_EXP_H
#define SHUTTLE_APPROX_EXP_H

#include <stdint.h>

#include "approx_exp_poly.h"
#include "ct.h"

/* Upper 64 bits of a * b dropping the low 32x32 partial product:
 * ah*bh + ((ah*bl) >> 32) + ((al*bh) >> 32).  Matches three 32x32->64
 * SIMD multiplies (vpmuludq) bit-for-bit and never wraps uint64_t. */
static inline uint64_t shuttle_exp63_mulh3(uint64_t a, uint64_t b)
{
    uint64_t ah = a >> 32;
    uint64_t al = a & UINT64_C(0xFFFFFFFF);
    uint64_t bh = b >> 32;
    uint64_t bl = b & UINT64_C(0xFFFFFFFF);
    return ah * bh + ((ah * bl) >> 32) + ((al * bh) >> 32);
}

/* Exponent argument a = y*(y + 512*x) / (2*r^2) in Q60, exact floor of
 * (num * I80) >> 20 without 128-bit arithmetic (num < 2^23). */
static inline uint64_t shuttle_gauss_a_q60(uint32_t x, uint32_t y)
{
    uint64_t num = (uint64_t)y * ((uint64_t)y + ((uint64_t)x << 9));
    uint64_t i_hi = SHUTTLE_EXP63_I80 >> 32;
    uint64_t i_lo = SHUTTLE_EXP63_I80 & UINT64_C(0xFFFFFFFF);
    return ((num * i_hi) << 12) + ((num * i_lo) >> 20);
}

/* Constant-time full-scan lookup of SHUTTLE_EXP63_T[idx] for idx in 0..15.
 */
static inline uint64_t shuttle_exp63_lookup_t(uint64_t idx)
{
    uint64_t r = 0;
    uint64_t i;
    for (i = 0; i < SHUTTLE_EXP63_B; i++) {
        uint64_t diff = i ^ idx;
        uint64_t eq = 1u ^ (uint32_t)((diff | (0u - diff)) >> 63);
        uint64_t mask = ct_mask_u64(eq); /* ct: no branch */
        r |= SHUTTLE_EXP63_T[i] & mask;  /* ct: no branch */
    }
    return r;
}

/* Q63 threshold ~ 2^63 * exp(-a_q60 / 2^60) for reachable SampleY inputs.
 */
static inline uint64_t shuttle_approx_exp63(uint64_t a_q60)
{
    uint64_t v = (a_q60 >> 32) * (SHUTTLE_EXP63_RCP >> 32);
    uint64_t m =
        ((v + ((UINT64_C(1) << 53) - 1u)) >> 53) + (SHUTTLE_EXP63_B - 1u);
    uint64_t n = m >> SHUTTLE_EXP63_BETA;
    uint64_t j = m & (SHUTTLE_EXP63_B - 1u);

    uint64_t lb_hi = SHUTTLE_EXP63_LB >> 32;
    uint64_t lb_lo = SHUTTLE_EXP63_LB & UINT64_C(0xFFFFFFFF);
    uint64_t x_res = ((m * lb_hi) << (32 - SHUTTLE_EXP63_BETA)) +
                     ((m * lb_lo) >> SHUTTLE_EXP63_BETA) - (a_q60 << 4);

    uint64_t p = SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE];
    int k;
    for (k = SHUTTLE_EXP63_DEGREE - 1; k >= 0; k--) {
        p = shuttle_exp63_mulh3(p, x_res) + SHUTTLE_EXP63_C[k];
    }

    uint64_t s = shuttle_exp63_lookup_t(j);
    uint64_t w = shuttle_exp63_mulh3(p, s);
    return (w << 1) >> (unsigned)n;
}

/* Combined SampleY Q63 acceptance threshold for x in [0, 36], y in [0,
 * 255]. */
static inline uint64_t shuttle_exp63_thr(uint32_t x, uint32_t y)
{
    return shuttle_approx_exp63(shuttle_gauss_a_q60(x, y));
}

_Static_assert(SHUTTLE_EXP63_X_MAX == 36,
               "exp63 X_MAX must equal wide RCDT truncation L=36");
_Static_assert(SHUTTLE_EXP63_Y_MAX == 255,
               "exp63 Y_MAX must equal k-1 = 255 (k=256)");
_Static_assert(SHUTTLE_EXP63_BETA == 4 && SHUTTLE_EXP63_B == 16,
               "exp63 table size must be B=16 (BETA=4)");
_Static_assert(SHUTTLE_EXP63_DEGREE == 6,
               "exp63 polynomial degree must be 6");

#endif /* SHUTTLE_APPROX_EXP_H */
