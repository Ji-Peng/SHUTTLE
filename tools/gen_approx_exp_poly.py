#!/usr/bin/env python3
"""Generate and exhaustively certify the SHUTTLE SampleY exp63 constants.

Computes the integer range-reduction constants (I80, RCP, LB), the 16-entry
2^{-j/16} table T[0..15] in Q63, and the degree-6 minimax Q63 polynomial
C[0..6] for exp(r) on [15/16 ln 2 - 2^-30, ln 2] used by the SampleY
acceptance threshold:

    thr63(x, y) ~ 2^63 * exp(-y * (y + 2 * k * x) / (2 * r^2)),
    r = 825, k = 256, x in {0..36}, y in {0..255}.

Re-runs the exhaustive certification across all 37 x 256 = 9472 (x, y) pairs,
verifies bit-exact equivalence between the wide integer reference and the
32x32-split uint64_t expressions used in C/SIMD, fails if worst-case relative
error eta > 2^-56, patches the @@AUTOGEN:exp63@@ region of
tools/approx_exp_poly.h, and writes tools/log/approx_exp_poly_generation.txt.
"""
import argparse
from pathlib import Path

import mpmath as mp

import autogen

mp.mp.dps = 80

R = 825
K = 256
X_MAX = 36
Y_MAX = 255
TWO_R2 = 2 * R * R
BETA = 4
B = 1 << BETA
DEG = 6
ETA_MAX_EXP = -56  # mandatory gate: exhaustive eta <= 2^-56

M32 = (1 << 32) - 1
M64 = (1 << 64) - 1


def mulh3(a: int, b: int) -> int:
    ah, al = (a >> 32) & M32, a & M32
    bh, bl = (b >> 32) & M32, b & M32
    return (ah * bh + ((ah * bl) >> 32) + ((al * bh) >> 32)) & M64


def fit_remez_rel_exp(lo: mp.mpf, hi: mp.mpf, deg: int):
    """Remez iteration minimizing relative error (P(t) - exp(t)) / exp(t) on [lo, hi]."""
    f = lambda t: mp.e ** t
    nodes = [
        (lo + hi) / 2 + (hi - lo) / 2 * mp.cos(mp.pi * (2 * i + 1) / (2 * (deg + 2)))
        for i in range(deg + 2)
    ]
    nodes.sort()
    es = []
    c = []
    for _ in range(12):
        mat = mp.matrix(deg + 2, deg + 2)
        bvec = mp.matrix(deg + 2, 1)
        for i, t in enumerate(nodes):
            for k in range(deg + 1):
                mat[i, k] = t ** k
            mat[i, deg + 1] = ((-1) ** i) * f(t)
            bvec[i] = f(t)
        sol = mp.lu_solve(mat, bvec)
        c = [sol[k] for k in range(deg + 1)]
        err = lambda t: (sum(c[k] * (t ** k) for k in range(deg + 1)) - f(t)) / f(t)
        grid = 4000
        xs = [lo + (hi - lo) * i / grid for i in range(grid + 1)]
        es = [err(t) for t in xs]
        ext = [0]
        for i in range(1, grid):
            if (es[i] - es[i - 1]) * (es[i + 1] - es[i]) <= 0:
                ext.append(i)
        ext.append(grid)
        cand = [(xs[i], es[i]) for i in ext]
        alt = []
        for t, e in cand:
            if alt and mp.sign(alt[-1][1]) == mp.sign(e):
                if abs(e) > abs(alt[-1][1]):
                    alt[-1] = (t, e)
            else:
                alt.append((t, e))
        while len(alt) > deg + 2:
            if abs(alt[0][1]) < abs(alt[-1][1]):
                alt.pop(0)
            else:
                alt.pop()
        if len(alt) < deg + 2:
            break
        nodes = [t for t, _ in alt]
    return c, max(abs(e) for e in es)


def derive_constants(deg: int = DEG):
    ln2 = mp.log(2)
    i80 = (1 << 80) // TWO_R2
    rcp = int(mp.nint((mp.mpf(2) ** 57) * B / ln2))
    lb = int(mp.nint(ln2 * (mp.mpf(2) ** 64)))
    tab_t = [
        int(mp.nint((mp.mpf(2) ** 63) * (mp.mpf(2) ** (-mp.mpf(j) / B))))
        for j in range(B)
    ]
    lo = ln2 * (B - 1) / B - mp.mpf(2) ** -30
    hi = ln2
    c_real, merr = fit_remez_rel_exp(lo, hi, deg)
    coeffs = [int(mp.nint(ck * (mp.mpf(2) ** 63))) for ck in c_real]
    if not all(0 < v < (1 << 64) for v in coeffs):
        raise SystemExit(f"exp63 coefficients out of uint64 range: {coeffs}")
    return i80, rcp, lb, tab_t, coeffs, merr


def eval_thr63_ref(x: int, y: int, i80: int, rcp: int, lb: int, tab_t, coeffs):
    deg = len(coeffs) - 1
    num = y * (y + 2 * K * x)
    a60 = (num * i80) >> 20
    v = (a60 >> 32) * (rcp >> 32)
    m = ((v + (1 << 53) - 1) >> 53) + (B - 1)
    n, j = m >> BETA, m & (B - 1)
    x_res = (m * lb - (a60 << (BETA + 4))) >> BETA
    if not (0 <= x_res < (1 << 64)):
        raise SystemExit(f"residual X out of Q64 range at ({x},{y}): {x_res}")
    p = coeffs[deg]
    for k in range(deg - 1, -1, -1):
        p = mulh3(p, x_res) + coeffs[k]
        if not (0 <= p < (1 << 64)):
            raise SystemExit(f"Horner accumulator overflow at ({x},{y}), k={k}")
    w = mulh3(p, tab_t[j])
    if not ((w << 1) < (1 << 64)):
        raise SystemExit(f"W << 1 overflow at ({x},{y})")
    thr = (w << 1) >> n

    # Cross-check exact 64-bit / 32x32-split C99 formulas (no 128-bit integer needed).
    i80_h, i80_l = i80 >> 32, i80 & M32
    a60_u64 = (((num * i80_h) << 12) + ((num * i80_l) >> 20)) & M64
    if a60_u64 != a60:
        raise SystemExit(f"a60 u64 split mismatch at ({x},{y})")
    lb_h, lb_l = lb >> 32, lb & M32
    x_u64 = (
        (((m * lb_h) & M64) << (32 - BETA))
        + ((m * lb_l) >> BETA)
        - ((a60_u64 << 4) & M64)
    ) & M64
    if x_u64 != x_res:
        raise SystemExit(f"X u64 split mismatch at ({x},{y})")
    if not (0 <= n <= 6):
        raise SystemExit(f"shift n={n} out of expected [0, 6] at ({x},{y})")
    return thr, x_res, n


def certify_exhaustive(i80: int, rcp: int, lb: int, tab_t, coeffs):
    worst = mp.mpf(0)
    worst_pt = (0, 0)
    xmin = 1 << 64
    xmax = 0
    nmax = 0
    for x in range(X_MAX + 1):
        for y in range(Y_MAX + 1):
            thr, x_res, n = eval_thr63_ref(x, y, i80, rcp, lb, tab_t, coeffs)
            xmin = min(xmin, x_res)
            xmax = max(xmax, x_res)
            nmax = max(nmax, n)
            exact = mp.e ** (-mp.mpf(y * (y + 2 * K * x)) / TWO_R2)
            rel = abs(mp.mpf(thr) / (mp.mpf(2) ** 63) - exact) / exact
            if rel > worst:
                worst = rel
                worst_pt = (x, y)
    eta_log2 = float(mp.log(worst, 2))
    if worst > mp.mpf(2) ** ETA_MAX_EXP:
        raise SystemExit(
            f"CERTIFICATION FAILED: exhaustive eta = 2^{eta_log2:.4f} "
            f"> 2^{ETA_MAX_EXP} at {worst_pt}"
        )
    return worst, eta_log2, worst_pt, xmin, xmax, nmax


def build_autogen_body(i80: int, rcp: int, lb: int, tab_t, coeffs, deg: int) -> str:
    lines = [
        f"#define SHUTTLE_EXP63_X_MAX {X_MAX}",
        f"#define SHUTTLE_EXP63_Y_MAX {Y_MAX}",
        f"#define SHUTTLE_EXP63_BETA {BETA}",
        f"#define SHUTTLE_EXP63_B {B}",
        f"#define SHUTTLE_EXP63_DEGREE {deg}",
        f"#define SHUTTLE_EXP63_I80 UINT64_C(0x{i80:016X})",
        f"#define SHUTTLE_EXP63_RCP UINT64_C(0x{rcp:016X})",
        f"#define SHUTTLE_EXP63_LB UINT64_C(0x{lb:016X})",
        "",
        f"static const uint64_t SHUTTLE_EXP63_T[{B}] = {{",
    ]
    for v in tab_t:
        lines.append(f"    UINT64_C(0x{v:016X}),")
    lines.append("};")
    lines.append("")
    lines.append(f"static const uint64_t SHUTTLE_EXP63_C[{deg + 1}] = {{")
    for v in coeffs:
        lines.append(f"    UINT64_C(0x{v:016X}),")
    lines.append("};")
    return "\n".join(lines) + "\n"


def write_log(
    path: Path,
    i80: int,
    rcp: int,
    lb: int,
    tab_t,
    coeffs,
    merr,
    worst,
    eta_log2: float,
    worst_pt,
    xmin: int,
    xmax: int,
    nmax: int,
) -> None:
    ln2 = float(mp.log(2))
    lines = [
        "SHUTTLE SampleY exp63 acceptance-threshold constants (reproducible)",
        f"r = {R}, k = {K}, 2*r^2 = {TWO_R2}",
        f"domain: x in [0, {X_MAX}], y in [0, {Y_MAX}] ({(X_MAX + 1) * (Y_MAX + 1)} points)",
        f"table bits BETA = {BETA} (B = {B}), polynomial degree = {len(coeffs) - 1}",
        f"minimax real-coeff relative error = 2^{float(mp.log(merr, 2)):.4f}",
        f"exhaustive integer relative error eta = {mp.nstr(worst, 30)} (2^{eta_log2:.4f}) at x={worst_pt[0]}, y={worst_pt[1]}",
        f"certification gate: eta <= 2^{ETA_MAX_EXP} -> PASS ({-eta_log2 + ETA_MAX_EXP:.3f} bits margin)",
        f"residual X/2^64 range = [{xmin / 2**64:.8f}, {xmax / 2**64:.8f}] vs [{ln2 * 15 / 16:.8f}, {ln2:.8f})",
        f"shift count n range = [0, {nmax}]",
        "",
        f"I80 = {i80} (0x{i80:016X})",
        f"RCP = {rcp} (0x{rcp:016X})",
        f"LB  = {lb} (0x{lb:016X})",
        "T[0..15] =",
    ]
    for j, v in enumerate(tab_t):
        lines.append(f"  T[{j:2d}] = 0x{v:016X} ({v})")
    lines.append("C[0..6] =")
    for k, v in enumerate(coeffs):
        lines.append(f"  C[{k}]  = 0x{v:016X} ({v})")
    text = "\n".join(lines) + "\n"
    path.write_text(text)
    print(text, end="")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out-dir", type=Path, default=Path(__file__).resolve().parent
    )
    parser.add_argument("--degree", type=int, default=DEG)
    args = parser.parse_args()

    i80, rcp, lb, tab_t, coeffs, merr = derive_constants(args.degree)
    worst, eta_log2, worst_pt, xmin, xmax, nmax = certify_exhaustive(
        i80, rcp, lb, tab_t, coeffs
    )
    body = build_autogen_body(i80, rcp, lb, tab_t, coeffs, args.degree)
    hdr_path = args.out_dir / "approx_exp_poly.h"
    autogen.patch_region(str(hdr_path), "exp63", body)

    log_dir = args.out_dir / "log"
    log_dir.mkdir(parents=True, exist_ok=True)
    write_log(
        log_dir / "approx_exp_poly_generation.txt",
        i80,
        rcp,
        lb,
        tab_t,
        coeffs,
        merr,
        worst,
        eta_log2,
        worst_pt,
        xmin,
        xmax,
        nmax,
    )


if __name__ == "__main__":
    main()
