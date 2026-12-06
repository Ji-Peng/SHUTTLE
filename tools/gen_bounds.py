#!/usr/bin/env python3
"""gen_bounds.py - exact integer squared-norm thresholds for SHUTTLE; patches
the @@AUTOGEN:bounds@@ region of ref/params.h, with a full audit log.

The norm gates compare an EXACT integer squared-norm `norm_sq` against an
integer threshold, never a square root (constant-time + exact).  SHUTTLE's
gates are INCLUSIVE:

  KeyGen : B_k' <= ||StretchS(1,s,e')|| <= B_k
  Sign   : ||y'|| >= B_{y,low}  (mask lower-norm fault gate, before Commit)
           ||(z_1,z_2')|| <= B_v
  Verify : ||(z_1,z_2')|| <= B_v   (SAME bound B_v as Sign)

Since norm_sq is an integer, the canonical inclusive-gate rounding rule is:

  BK_SQ     = floor(B_k^2)    accept upper iff  norm_sq <= BK_SQ
  BK_LOW_SQ = ceil(B_k'^2)    accept lower iff  norm_sq >= BK_LOW_SQ
  BV_SQ     = floor(B_v^2)    accept       iff  norm_sq <= BV_SQ
  BY_LOW_SQ = integer lower bound on ||y'||^2 (accept iff ||y'||^2 >= BY_LOW_SQ)

BY_LOW_SQ derivation (rigorous lower-tail Chernoff bound):
  Each coordinate of y is independent from D_{Z, r} (r = 825) supported on
  |y| <= YMAX = WIDE_RCDT_LEN * WIDE_K + (WIDE_K - 1) = 9471 (truncating the
  upper tail shifts mass inward and is strictly conservative for a lower-tail
  bound).  CompressY maps block b in {1, s, e} by exact round-half-up
  k = floor((2*y + alpha_b) / (2*alpha_b)), giving exact discrete PMFs for
  X_b = k^2 across n_b in {n, ell*n, m*n} coordinates.  For any t > 0:

    Pr[||y'||^2 < T] <= exp(t * T + Lambda(t)),
    Lambda(t) = sum_b n_b * ln E[exp(-t * X_b)].

  Since F(t) = Lambda(t) - t * Lambda'(t) is strictly decreasing on t > 0,
  bisection finds the unique t* with F(t*) = -130 * ln(2), sets
  BY_LOW_SQ = floor(-Lambda'(t*)), and certifies t* * BY_LOW_SQ + Lambda(t*)
  <= -130 * ln(2) in 80-digit Decimal arithmetic.  The 2-bit margin below
  2^-128 absorbs the finite-precision SampleY Renyi divergence (order 1025),
  guaranteeing honest Pr[||y'||^2 < BY_LOW_SQ] <= 2^-128.

Unlike schemes with distinct sign/verify thresholds, SHUTTLE's Sign and Verify
SHARE one bound B_v, so only BV_SQ is emitted for that gate.  B_k' is an
integer in all three sets (290 / 292 / 290), so BK_LOW_SQ = B_k'^2 exactly.

Full-precision reals are taken verbatim from tab:suf-parameters (B_k and B_v
rounded to two decimals, as printed there).  Worst-case
norm_sq ~ B_v^2 ~ 5.3e8 fits int64; no scaling.

Run:  python3 gen_bounds.py
Verified by:  make check-consts  (re-run, cmp the region byte-for-byte)
"""

import math
import os
from decimal import Decimal, getcontext

import autogen

getcontext().prec = 80

# Full-precision (verbatim from tab:suf-parameters): (B_k, B_k', B_v).
BOUNDS = {
    128: (Decimal("295.96"), Decimal("290"), Decimal("7564.99")),
    256: (Decimal("297.34"), Decimal("292"), Decimal("10260.51")),
    512: (Decimal("293.30"), Decimal("290"), Decimal("22939.62")),
}

# Masking distribution parameters (verbatim from ref/params.h):
# (n, ell, em, alpha_1, alpha_s, alpha_e) with y ~ D_{Z, RY} truncated to
# |y| <= YMAX = WIDE_RCDT_LEN * WIDE_K + (WIDE_K - 1) = 9471.
RY = 825
YMAX = 36 * 256 + 255
BY_LOW_TARGET_BITS = 130  # 2-bit margin below 2^-128 for sampler Renyi
MASK_PARAMS = {
    128: (256, 3, 3, 97, 8, 5),
    256: (512, 3, 2, 49, 7, 4),
    512: (1024, 3, 2, 123, 4, 3),
}


def floor_dec(x):
    return int(x.to_integral_value(rounding="ROUND_FLOOR"))


def ceil_dec(x):
    return int(x.to_integral_value(rounding="ROUND_CEILING"))


def _build_y_weights():
    inv2r2_f = 1.0 / (2.0 * RY * RY)
    wy_f = [math.exp(-(y * y) * inv2r2_f) for y in range(YMAX + 1)]
    z_f = wy_f[0] + 2.0 * sum(wy_f[1:])

    inv2r2_d = Decimal(1) / Decimal(2 * RY * RY)
    wy_d = [(-Decimal(y * y) * inv2r2_d).exp() for y in range(YMAX + 1)]
    z_d = wy_d[0] + Decimal(2) * sum(wy_d[1:])
    return wy_f, z_f, wy_d, z_d


def _block_sq_pmf_float(alpha, wy_f, z_f):
    pmf = {}
    two_a = 2 * alpha
    for y in range(-YMAX, YMAX + 1):
        k = (2 * y + alpha) // two_a
        s = k * k
        pmf[s] = pmf.get(s, 0.0) + wy_f[abs(y)]
    return [(s, w / z_f) for s, w in sorted(pmf.items())]


def _block_sq_pmf_dec(alpha, wy_d, z_d):
    pmf = {}
    two_a = 2 * alpha
    for y in range(-YMAX, YMAX + 1):
        k = (2 * y + alpha) // two_a
        s = k * k
        pmf[s] = pmf.get(s, Decimal(0)) + wy_d[abs(y)]
    return [(s, w / z_d) for s, w in sorted(pmf.items())]


def _eval_cgf_float(blocks, t):
    lam = 0.0
    neg_lp = 0.0
    for count, pmf in blocks:
        m0 = 0.0
        m1 = 0.0
        for s, p in pmf:
            e = p * math.exp(-t * s)
            m0 += e
            m1 += s * e
        lam += count * math.log(m0)
        neg_lp += count * (m1 / m0)
    return lam, neg_lp, lam + t * neg_lp


def derive_by_low_sq(mode, weights):
    """Derive BY_LOW_SQ via exact discrete lower-tail Chernoff bound and
    certify Pr[||y'||^2 < BY_LOW_SQ] <= 2^-BY_LOW_TARGET_BITS in Decimal."""
    wy_f, z_f, wy_d, z_d = weights
    n, ell, em, a1, a_s, a_e = MASK_PARAMS[mode]
    blocks_f = [
        (n, _block_sq_pmf_float(a1, wy_f, z_f)),
        (ell * n, _block_sq_pmf_float(a_s, wy_f, z_f)),
        (em * n, _block_sq_pmf_float(a_e, wy_f, z_f)),
    ]
    mean_sq = sum(c * sum(s * p for s, p in pmf) for c, pmf in blocks_f)

    target = -BY_LOW_TARGET_BITS * math.log(2.0)
    lo, hi = 0.0, 1e-4
    while _eval_cgf_float(blocks_f, hi)[2] > target:
        hi *= 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if _eval_cgf_float(blocks_f, mid)[2] > target:
            lo = mid
        else:
            hi = mid
    _, t_thresh, _ = _eval_cgf_float(blocks_f, hi)
    by_low_sq = int(math.floor(t_thresh))

    # Certify the integer threshold BY_LOW_SQ at t* = hi in 80-digit Decimal.
    t_dec = Decimal(str(hi))
    blocks_d = [
        (n, _block_sq_pmf_dec(a1, wy_d, z_d)),
        (ell * n, _block_sq_pmf_dec(a_s, wy_d, z_d)),
        (em * n, _block_sq_pmf_dec(a_e, wy_d, z_d)),
    ]
    lam_d = Decimal(0)
    for count, pmf in blocks_d:
        m0 = sum(p * (-t_dec * Decimal(s)).exp() for s, p in pmf)
        lam_d += Decimal(count) * m0.ln()
    ln2 = Decimal(2).ln()
    log2_bound = (lam_d + t_dec * Decimal(by_low_sq)) / ln2
    assert log2_bound <= Decimal(-BY_LOW_TARGET_BITS), (
        f"SHUTTLE-{mode}: Chernoff bound failed certification: {log2_bound}")
    return by_low_sq, mean_sq, hi, log2_bound


BLOCK = """\
#if SHUTTLE_MODE == {mode}
/* B_k = {bk}  B_k' = {bkp}  B_v = {bv}  BY_LOW_SQ (Chernoff <= 2^-{target_bits}) */
#define BK_SQ INT64_C({bk_sq})     /* floor(B_k^2):  KeyGen upper, accept iff nsq <= BK_SQ */
#define BK_LOW_SQ INT64_C({bkl_sq}) /* ceil(B_k'^2):  KeyGen lower, accept iff nsq >= BK_LOW_SQ */
#define BV_SQ INT64_C({bv_sq}) /* floor(B_v^2):  Sign+Verify, accept iff nsq <= BV_SQ */
#define BY_LOW_SQ INT64_C({by_low_sq}) /* Chernoff lower bound on ||y'||^2 (Pr <= 2^-{target_bits}) */
#endif
"""


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    logdir = os.path.join(here, "log")
    os.makedirs(logdir, exist_ok=True)
    params_h = os.path.normpath(os.path.join(here, "..", "ref", "params.h"))
    logpath = os.path.join(logdir, "bounds_derivation.txt")
    weights = _build_y_weights()

    blocks, summary, log = [], [], []
    log.append("gen_bounds.py -- SHUTTLE exact integer squared-norm thresholds")
    log.append("")
    log.append("Inclusive-gate rounding rule:")
    log.append("  BK_SQ     = floor(B_k^2)    (KeyGen upper, '<='  on B_k)")
    log.append("  BK_LOW_SQ = ceil(B_k'^2)    (KeyGen lower, '>='  on B_k')")
    log.append("  BV_SQ     = floor(B_v^2)    (Sign+Verify, '<='  on B_v, SHARED)")
    log.append(f"  BY_LOW_SQ = Chernoff lower bound on ||y'||^2 (honest Pr <= 2^-{BY_LOW_TARGET_BITS} < 2^-128)")
    log.append("")
    for mode in (128, 256, 512):
        bk, bkp, bv = BOUNDS[mode]
        bk2, bkp2, bv2 = bk * bk, bkp * bkp, bv * bv
        bk_sq = floor_dec(bk2)   # ||.|| <= B_k    -> norm_sq <= bk_sq
        bkl_sq = ceil_dec(bkp2)  # ||.|| >= B_k'   -> norm_sq >= bkl_sq
        bv_sq = floor_dec(bv2)   # ||.|| <= B_v    -> norm_sq <= bv_sq
        by_low_sq, mean_sq, t_star, log2_b = derive_by_low_sq(mode, weights)
        log.append(f"=== SHUTTLE-{mode} ===")
        log.append(f"  B_k  = {bk}    B_k^2  = {bk2}")
        log.append(f"    -> BK_SQ     = floor(B_k^2)  = {bk_sq}   (accept iff nsq <= BK_SQ)")
        log.append(f"  B_k' = {bkp}    B_k'^2 = {bkp2}")
        log.append(f"    -> BK_LOW_SQ = ceil(B_k'^2)  = {bkl_sq}   (accept iff nsq >= BK_LOW_SQ)")
        log.append(f"  B_v  = {bv}    B_v^2  = {bv2}")
        log.append(f"    -> BV_SQ     = floor(B_v^2)  = {bv_sq}   (Sign+Verify, accept iff nsq <= BV_SQ)")
        log.append(f"  Mask y' (r={RY}, |y|<={YMAX}, E[||y'||^2]={mean_sq:.2f}):")
        log.append(f"    -> BY_LOW_SQ = {by_low_sq}   (t*={t_star:.12e}, log2_bound={log2_b:.4f})")
        log.append("")
        summary.append(f" *   SHUTTLE-{mode}: BK_LOW_SQ={bkl_sq} <= ||.||^2 <= BK_SQ={bk_sq}, "
                       f"BV_SQ={bv_sq}, BY_LOW_SQ={by_low_sq}")
        blocks.append(BLOCK.format(mode=mode, bk=bk, bkp=bkp, bv=bv,
                                   bk_sq=bk_sq, bkl_sq=bkl_sq, bv_sq=bv_sq,
                                   by_low_sq=by_low_sq,
                                   target_bits=BY_LOW_TARGET_BITS))

    body = ("/* EXACT integer squared-norm thresholds (see tools/gen_bounds.py +\n"
            " * tools/log/bounds_derivation.txt).  Inclusive-gate rule:\n"
            " *   KeyGen accept iff BK_LOW_SQ <= norm_sq <= BK_SQ  (B_k' <= ||.|| <= B_k)\n"
            " *   Sign mask check iff ||y'||^2 >= BY_LOW_SQ        (Chernoff <= 2^-130)\n"
            " *   Sign/Verify accept iff norm_sq <= BV_SQ          (||.|| <= B_v, SHARED)\n"
            + "\n".join(summary) + "\n */\n"
            + "\n".join(blocks))
    autogen.patch_region(params_h, "bounds", body)

    with open(logpath, "w") as f:
        f.write("\n".join(log) + "\n")
    print("\n".join(log))
    print(f"Patched @@AUTOGEN:bounds@@ in {params_h}")
    print(f"Wrote audit log {logpath}")


if __name__ == "__main__":
    main()
