#!/usr/bin/env python3
"""gen_bounds.py - exact integer squared-norm thresholds for SHUTTLE; patches
the @@AUTOGEN:bounds@@ region of ref/params.h, with a full audit log.

The norm gates compare an EXACT integer squared-norm `norm_sq` against an
integer threshold, never a square root (constant-time + exact).  SHUTTLE's
gates are INCLUSIVE:

  KeyGen : B_k' <= ||StretchS(1,s,e')|| <= B_k
  Sign   : ||y'_0||^2 >= BY0_POLY_LOW_SQ,
           ||y'_{s,i}||^2 >= BYS_POLY_LOW_SQ,
           ||y'_{e,i}||^2 >= BYE_POLY_LOW_SQ  (per-poly mask fault gate)
           ||(z_1,z_2')|| <= B_v
  Verify : ||(z_1,z_2')|| <= B_v   (SAME bound B_v as Sign)

Since norm_sq is an integer, the canonical inclusive-gate rounding rule is:

  BK_SQ           = floor(B_k^2)    accept upper iff  norm_sq <= BK_SQ
  BK_LOW_SQ       = ceil(B_k'^2)    accept lower iff  norm_sq >= BK_LOW_SQ
  BV_SQ           = floor(B_v^2)    accept       iff  norm_sq <= BV_SQ
  BY0_POLY_LOW_SQ = per-poly lower bound on ||y'_0||^2     (alpha_1)
  BYS_POLY_LOW_SQ = per-poly lower bound on ||y'_{s,i}||^2 (alpha_s)
  BYE_POLY_LOW_SQ = per-poly lower bound on ||y'_{e,i}||^2 (alpha_e)

Per-polynomial mask floor derivation (rigorous lower-tail Chernoff bound):
  Each coordinate of y is independent from D_{Z, r} (r = 825) supported on
  |y| <= YMAX = WIDE_RCDT_LEN * WIDE_K + (WIDE_K - 1) = 9471 (truncating the
  upper tail shifts mass inward and is strictly conservative for a lower-tail
  bound).  CompressY maps block b in {1, s, e} by exact round-half-up
  k = floor((2*y + alpha_b) / (2*alpha_b)), giving exact discrete PMFs for
  X_b = k^2 across the n coordinates of one polynomial.  For any t > 0:

    Pr[||y'_{b,i}||^2 < T] <= exp(t * T + Lambda_b(t)),
    Lambda_b(t) = n * ln E[exp(-t * X_b)].

  Since F_b(t) = Lambda_b(t) - t * Lambda_b'(t) is strictly decreasing on
  t > 0, bisection finds the unique t* with F_b(t*) = -133 * ln(2), sets
  T = floor(-Lambda_b'(t*)), and certifies t* * T + Lambda_b(t*) <= -133 * ln(2)
  in 80-digit Decimal arithmetic.  Across at most KVEC <= 7 polynomials, the
  union bound stays <= 7 * 2^-133 < 2^-130, preserving a >= 2-bit margin below
  2^-128 to absorb the finite-precision SampleY Renyi divergence (order 1025).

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
BY_POLY_TARGET_BITS = 133  # per-polynomial Chernoff target
BY_UNION_TARGET_BITS = 130  # union over <= 7 polys stays <= 2^-130 (< 2^-128)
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


def derive_poly_low_sq(n, alpha, weights, label):
    """Derive a single-polynomial squared-norm floor via exact discrete
    lower-tail Chernoff bound and certify Pr[||p||^2 < T] <= 2^-133 in
    80-digit Decimal."""
    wy_f, z_f, wy_d, z_d = weights
    blocks_f = [(n, _block_sq_pmf_float(alpha, wy_f, z_f))]
    mean_sq = sum(c * sum(s * p for s, p in pmf) for c, pmf in blocks_f)

    target = -BY_POLY_TARGET_BITS * math.log(2.0)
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
    poly_low_sq = int(math.floor(t_thresh))

    # Certify the integer threshold at t* = hi in 80-digit Decimal.
    t_dec = Decimal(str(hi))
    pmf_d = _block_sq_pmf_dec(alpha, wy_d, z_d)
    m0 = sum(p * (-t_dec * Decimal(s)).exp() for s, p in pmf_d)
    lam_d = Decimal(n) * m0.ln()
    ln2 = Decimal(2).ln()
    log2_bound = (lam_d + t_dec * Decimal(poly_low_sq)) / ln2
    assert poly_low_sq > 0 and log2_bound <= Decimal(-BY_POLY_TARGET_BITS), (
        f"{label}: Chernoff bound failed certification: "
        f"T={poly_low_sq}, log2={log2_bound}")
    return poly_low_sq, mean_sq, hi, log2_bound


def derive_by_poly_floors(mode, weights):
    """Derive (BY0_POLY_LOW_SQ, BYS_POLY_LOW_SQ, BYE_POLY_LOW_SQ) for `mode`
    and certify each at 2^-133 and their KVEC-union at 2^-130 in Decimal."""
    n, ell, em, a1, a_s, a_e = MASK_PARAMS[mode]
    r0 = derive_poly_low_sq(n, a1, weights, f"SHUTTLE-{mode} y0")
    rs = derive_poly_low_sq(n, a_s, weights, f"SHUTTLE-{mode} ys")
    re = derive_poly_low_sq(n, a_e, weights, f"SHUTTLE-{mode} ye")
    ln2 = Decimal(2).ln()
    union_prob = (
        (ln2 * r0[3]).exp()
        + Decimal(ell) * (ln2 * rs[3]).exp()
        + Decimal(em) * (ln2 * re[3]).exp()
    )
    union_log2 = union_prob.ln() / ln2
    assert union_log2 <= Decimal(-BY_UNION_TARGET_BITS), (
        f"SHUTTLE-{mode}: union bound failed certification: {union_log2}")
    return r0, rs, re, union_log2


BLOCK = """\
#if SHUTTLE_MODE == {mode}
/* B_k = {bk}  B_k' = {bkp}  B_v = {bv}  per-poly mask floors (Chernoff <= 2^-{poly_bits} each, union <= 2^-{union_bits}) */
#define BK_SQ INT64_C({bk_sq})     /* floor(B_k^2):  KeyGen upper, accept iff nsq <= BK_SQ */
#define BK_LOW_SQ INT64_C({bkl_sq}) /* ceil(B_k'^2):  KeyGen lower, accept iff nsq >= BK_LOW_SQ */
#define BV_SQ INT64_C({bv_sq}) /* floor(B_v^2):  Sign+Verify, accept iff nsq <= BV_SQ */
#define BY0_POLY_LOW_SQ INT64_C({by0_sq}) /* Chernoff lower bound on ||y'_0||^2 (Pr <= 2^-{poly_bits}) */
#define BYS_POLY_LOW_SQ INT64_C({bys_sq}) /* Chernoff lower bound on each ||y'_{{s,i}}||^2 (Pr <= 2^-{poly_bits}) */
#define BYE_POLY_LOW_SQ INT64_C({bye_sq}) /* Chernoff lower bound on each ||y'_{{e,i}}||^2 (Pr <= 2^-{poly_bits}) */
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
    log.append("  BK_SQ           = floor(B_k^2)    (KeyGen upper, '<='  on B_k)")
    log.append("  BK_LOW_SQ       = ceil(B_k'^2)    (KeyGen lower, '>='  on B_k')")
    log.append("  BV_SQ           = floor(B_v^2)    (Sign+Verify, '<='  on B_v, SHARED)")
    log.append(f"  BY0_POLY_LOW_SQ = Chernoff floor on ||y'_0||^2       (Pr <= 2^-{BY_POLY_TARGET_BITS})")
    log.append(f"  BYS_POLY_LOW_SQ = Chernoff floor on ||y'_{{s,i}}||^2   (Pr <= 2^-{BY_POLY_TARGET_BITS})")
    log.append(f"  BYE_POLY_LOW_SQ = Chernoff floor on ||y'_{{e,i}}||^2   (Pr <= 2^-{BY_POLY_TARGET_BITS})")
    log.append(f"  (union over KVEC <= 7 polys <= 2^-{BY_UNION_TARGET_BITS} < 2^-128)")
    log.append("")
    for mode in (128, 256, 512):
        bk, bkp, bv = BOUNDS[mode]
        bk2, bkp2, bv2 = bk * bk, bkp * bkp, bv * bv
        bk_sq = floor_dec(bk2)   # ||.|| <= B_k    -> norm_sq <= bk_sq
        bkl_sq = ceil_dec(bkp2)  # ||.|| >= B_k'   -> norm_sq >= bkl_sq
        bv_sq = floor_dec(bv2)   # ||.|| <= B_v    -> norm_sq <= bv_sq
        r0, rs, re, union_log2 = derive_by_poly_floors(mode, weights)
        by0_sq, m0_sq, t0, l0 = r0
        bys_sq, ms_sq, ts, ls = rs
        bye_sq, me_sq, te, le = re
        n, ell, em, a1, a_s, a_e = MASK_PARAMS[mode]
        log.append(f"=== SHUTTLE-{mode} ===")
        log.append(f"  B_k  = {bk}    B_k^2  = {bk2}")
        log.append(f"    -> BK_SQ     = floor(B_k^2)  = {bk_sq}   (accept iff nsq <= BK_SQ)")
        log.append(f"  B_k' = {bkp}    B_k'^2 = {bkp2}")
        log.append(f"    -> BK_LOW_SQ = ceil(B_k'^2)  = {bkl_sq}   (accept iff nsq >= BK_LOW_SQ)")
        log.append(f"  B_v  = {bv}    B_v^2  = {bv2}")
        log.append(f"    -> BV_SQ     = floor(B_v^2)  = {bv_sq}   (Sign+Verify, accept iff nsq <= BV_SQ)")
        log.append(f"  Per-poly mask floors (r={RY}, |y|<={YMAX}, n={n}, ell={ell}, m={em}):")
        log.append(f"    y'_0   (alpha_1={a1}, E={m0_sq:.2f}) -> BY0_POLY_LOW_SQ = {by0_sq}   (t*={t0:.12e}, log2_bound={l0:.6f})")
        log.append(f"    y'_s,i (alpha_s={a_s}, E={ms_sq:.2f}) -> BYS_POLY_LOW_SQ = {bys_sq}   (t*={ts:.12e}, log2_bound={ls:.6f})")
        log.append(f"    y'_e,i (alpha_e={a_e}, E={me_sq:.2f}) -> BYE_POLY_LOW_SQ = {bye_sq}   (t*={te:.12e}, log2_bound={le:.6f})")
        log.append(f"    union over {1 + ell + em} polys: log2_bound = {union_log2:.6f} (<= -{BY_UNION_TARGET_BITS})")
        log.append("")
        summary.append(
            f" *   SHUTTLE-{mode}: BK_LOW_SQ={bkl_sq} <= ||.||^2 <= BK_SQ={bk_sq}, "
            f"BV_SQ={bv_sq}, BY_POLY=({by0_sq}, {bys_sq}, {bye_sq})")
        blocks.append(BLOCK.format(
            mode=mode, bk=bk, bkp=bkp, bv=bv,
            bk_sq=bk_sq, bkl_sq=bkl_sq, bv_sq=bv_sq,
            by0_sq=by0_sq, bys_sq=bys_sq, bye_sq=bye_sq,
            poly_bits=BY_POLY_TARGET_BITS,
            union_bits=BY_UNION_TARGET_BITS))

    body = ("/* EXACT integer squared-norm thresholds (see tools/gen_bounds.py +\n"
            " * tools/log/bounds_derivation.txt).  Inclusive-gate rule:\n"
            " *   KeyGen accept iff BK_LOW_SQ <= norm_sq <= BK_SQ  (B_k' <= ||.|| <= B_k)\n"
            " *   Sign mask check iff per-poly ||y'_j||^2 >= BY{0,S,E}_POLY_LOW_SQ (<= 2^-133 each, union <= 2^-130)\n"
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
