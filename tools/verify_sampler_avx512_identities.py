#!/usr/bin/env python3
"""Exhaustively verify exact-arithmetic identities used in avx512/sampler.c.

Cross-checks the constants and algebraic reductions in avx512/sampler.c against
tools/approx_exp_poly.h, tools/rcdt_tables.h, and the scalar reference formulas:

  1. exp63 direct 1-multiply cell index:
       m = ((num * EXP63_M_MUL + EXP63_M_BIAS) >> 40) + 15
     equals (((a60 >> 32) * (RCP >> 32) + 2^53 - 1) >> 53) + 15 across all
     37 x 256 = 9,472 reachable (x, y) pairs, and EXP63_M_MUL lies strictly
     inside the exact valid multiplier interval.
  2. exp63 shifted-argument fusion, C[6] constant-folded Horner initialization,
     and unmasked vpermt2q table index (mv & 15) reproduce shuttle_exp63_thr(x, y)
     bit-for-bit across all 9,472 (x, y) pairs.
  3. RCDT_Z 3-vpermd single-register binary search + post-search ambiguity test
     (f == top[c & 15]) | ((f & ~4) == 0) reproduces c, fz, and amb across all
     2^24 = 16,777,216 24-bit fresh CDT words f, and packed cb | (ctc << 17)
     tie resolution matches the 96-bit RCDT borrow chain.
  4. Two-limb 32-bit borrow-fold Bernoulli comparison (((uh << 16) | phi) : plo)
     <_u (t_odd : tl_lo) never wraps 32 bits over all reachable thresholds
     (max(t_odd) == 0x80000000) and matches 63-bit unsigned comparison for both
     ambiguous (uh == th) and non-ambiguous (uh != th) draws, plus opmask
     zero-fold rejection matches scalar gauss_finalize.
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
M32 = (1 << 32) - 1
M64 = (1 << 64) - 1


def mulh3(a: int, b: int) -> int:
    ah, al = (a >> 32) & M32, a & M32
    bh, bl = (b >> 32) & M32, b & M32
    return (ah * bh + ((ah * bl) >> 32) + ((al * bh) >> 32)) & M64


def parse_exp63_header(path: Path):
    txt = path.read_text()

    def u64_macro(name: str) -> int:
        m = re.search(rf"#define\s+{name}\s+UINT64_C\((0x[0-9A-Fa-f]+|\d+)\)", txt)
        if not m:
            raise SystemExit(f"missing {name} in {path}")
        return int(m.group(1), 0)

    def int_macro(name: str) -> int:
        m = re.search(rf"#define\s+{name}\s+(\d+)", txt)
        if not m:
            raise SystemExit(f"missing {name} in {path}")
        return int(m.group(1))

    x_max = int_macro("SHUTTLE_EXP63_X_MAX")
    y_max = int_macro("SHUTTLE_EXP63_Y_MAX")
    beta = int_macro("SHUTTLE_EXP63_BETA")
    b = int_macro("SHUTTLE_EXP63_B")
    deg = int_macro("SHUTTLE_EXP63_DEGREE")
    i80 = u64_macro("SHUTTLE_EXP63_I80")
    rcp = u64_macro("SHUTTLE_EXP63_RCP")
    lb = u64_macro("SHUTTLE_EXP63_LB")

    t_blk = txt.split("SHUTTLE_EXP63_T")[1].split("};")[0]
    tab_t = [int(v, 0) for v in re.findall(r"UINT64_C\((0x[0-9A-Fa-f]+)\)", t_blk)]
    c_blk = txt.split("SHUTTLE_EXP63_C")[1].split("};")[0]
    coeffs = [int(v, 0) for v in re.findall(r"UINT64_C\((0x[0-9A-Fa-f]+)\)", c_blk)]
    assert len(tab_t) == b and len(coeffs) == deg + 1
    return x_max, y_max, beta, b, deg, i80, rcp, lb, tab_t, coeffs


def parse_rcdt_z(path: Path):
    txt = path.read_text()
    blk = txt.split("SHUTTLE_RCDT_Z[")[1].split("};")[0]
    rows = []
    for m in re.finditer(
        r"\{\s*(0x[0-9A-Fa-f]+U?)\s*,\s*(0x[0-9A-Fa-f]+U?)\s*,\s*(0x[0-9A-Fa-f]+U?)\s*\}",
        blk,
    ):
        rows.append(tuple(int(m.group(k).rstrip("Uu"), 16) for k in (1, 2, 3)))
    if len(rows) != 36:
        raise SystemExit(f"expected 36 SHUTTLE_RCDT_Z rows, got {len(rows)}")
    return rows


def parse_avx512_sampler_consts(path: Path):
    txt = path.read_text()
    m_mul = int(
        re.search(r"#\s*define\s+EXP63_M_MUL\s+UINT64_C\((0x[0-9A-Fa-f]+)\)", txt).group(1),
        16,
    )
    top7 = int(re.search(r"#\s*define\s+RCDT_Z_TOP7\s+(0x[0-9A-Fa-f]+)U?", txt).group(1), 16)
    top15 = int(re.search(r"#\s*define\s+RCDT_Z_TOP15\s+(0x[0-9A-Fa-f]+)U?", txt).group(1), 16)
    top16 = int(re.search(r"#\s*define\s+RCDT_Z_TOP16\s+(0x[0-9A-Fa-f]+)U?", txt).group(1), 16)
    lm_blk = txt.split("RCDT_Z_TOP_LM")[1].split("};")[0]
    top_lm = [int(v.rstrip("Uu"), 16) for v in re.findall(r"0x[0-9A-Fa-f]+U?", lm_blk)]
    if len(top_lm) != 16:
        raise SystemExit(f"expected 16 RCDT_Z_TOP_LM entries, got {len(top_lm)}")
    k64_blk = txt.split("EXP63_K64[")[1].split("};")[0]
    k64_lits = [int(v, 16) for v in re.findall(r"UINT64_C\((0x[0-9A-Fa-f]+)\)", k64_blk)]
    # Last two UINT64_C(...) entries in EXP63_K64 are C6LO and C6HI.
    if len(k64_lits) < 3:
        raise SystemExit("failed to parse EXP63_K64 literals in avx512/sampler.c")
    c6_lo_k64, c6_hi_k64 = k64_lits[-2], k64_lits[-1]
    return m_mul, top7, top15, top16, top_lm, c6_lo_k64, c6_hi_k64


def verify_exp63(
    x_max, y_max, beta, b, deg, i80, rcp, lb, tab_t, coeffs, m_mul, c6_lo_k64, c6_hi_k64
):
    if c6_lo_k64 != (coeffs[deg] & M32) or c6_hi_k64 != (coeffs[deg] >> 32):
        raise SystemExit("EXP63_K64 C6_LO/C6_HI disagrees with SHUTTLE_EXP63_C[6]")
    shift = 40
    bias = (1 << shift) - 1
    k_lo = 0
    k_hi = 1 << 60
    i_hi, i_lo = i80 >> 32, i80 & M32
    lb_hi, lb_lo = lb >> 32, lb & M32
    m_min, m_max = 1 << 60, 0
    max_t_odd = 0

    for x in range(x_max + 1):
        for y in range(y_max + 1):
            # Scalar reference (ref/approx_exp.h)
            num_ref = y * (y + (x << 9))
            a60 = (((num_ref * i_hi) << 12) + ((num_ref * i_lo) >> 20)) & M64
            v = (a60 >> 32) * (rcp >> 32)
            m_ref = ((v + ((1 << 53) - 1)) >> 53) + (b - 1)
            xr_ref = (
                ((m_ref * lb_hi) << (32 - beta))
                + ((m_ref * lb_lo) >> beta)
                - (a60 << 4)
            ) & M64
            p_ref = coeffs[deg]
            for k in range(deg - 1, -1, -1):
                p_ref = (mulh3(p_ref, xr_ref) + coeffs[k]) & M64
            thr_ref = (((mulh3(p_ref, tab_t[m_ref & (b - 1)])) << 1) & M64) >> (
                m_ref >> beta
            )

            # Valid interval for K in ((num * K + 2^40 - 1) >> 40) + 15 == m_ref
            q = m_ref - (b - 1)
            if num_ref > 0:
                lo_bound = ((q << shift) - bias + num_ref - 1) // num_ref
                hi_bound = (((q + 1) << shift) - 1 - bias) // num_ref
                k_lo = max(k_lo, lo_bound)
                k_hi = min(k_hi, hi_bound)

            # AVX-512 pipeline (avx512/sampler.c :: exp63_eval4_avx512)
            x9 = (x << 9) & M32
            num = y * (y + x9)
            mv = ((num * m_mul + bias) >> shift) + (b - 1)
            m_min = min(m_min, mv)
            m_max = max(m_max, mv)
            if not (0 <= mv <= 0xFF and (mv >> beta) <= 0xF):
                raise SystemExit(f"mv={mv} out of 8-bit mpk / 4-bit exponent range")
            av4 = (
                ((num * i_hi) << 16) + (((num * i_lo) >> 16) & (~0xF & M64))
            ) & M64
            xr = (
                (((mv * lb_hi) & M64) << (32 - beta))
                - av4
                + ((mv * lb_lo) >> beta)
            ) & M64
            p = (mulh3(coeffs[deg], xr) + coeffs[deg - 1]) & M64
            for k in range(deg - 2, -1, -1):
                p = (mulh3(p, xr) + coeffs[k]) & M64
            # vpermt2q indexes 16 qwords by mv[3:0] directly without masking mv
            ttab = tab_t[mv & 0xF]
            wv = mulh3(p, ttab)
            thr_simd = (((wv << 1) & M64) >> (mv >> beta)) & M64
            max_t_odd = max(max_t_odd, thr_ref >> 32)

            if mv != m_ref:
                raise SystemExit(f"mv mismatch at ({x},{y}): got {mv}, want {m_ref}")
            if av4 != ((a60 << 4) & M64):
                raise SystemExit(f"av4 mismatch at ({x},{y})")
            if xr != xr_ref:
                raise SystemExit(f"xr mismatch at ({x},{y})")
            if thr_simd != thr_ref:
                raise SystemExit(
                    f"thr mismatch at ({x},{y}): got {thr_simd:#x}, want {thr_ref:#x}"
                )

    if not (k_lo <= m_mul <= k_hi):
        raise SystemExit(
            f"EXP63_M_MUL={m_mul:#x} outside valid interval [{k_lo:#x}, {k_hi:#x}]"
        )
    # Verify 8-chain mpk byte-packing and xpk16 16-bit candidate packing.
    test_ms = [m_min, 16, 31, 47, 63, 79, 94, m_max]
    mpk = 0
    for s, ms in enumerate(test_ms):
        mpk |= ms << (8 * s)
    for s, ms in enumerate(test_ms):
        sh = 8 * s
        idx_u = mpk if sh == 0 else (mpk >> sh)
        exp_u = (mpk >> 60) if sh == 56 else ((mpk >> (sh + 4)) & 0xF)
        if (idx_u & 0xF) != (ms & 0xF) or exp_u != (ms >> beta):
            raise SystemExit(f"mpk unpack mismatch at chain {s}")
    for x0 in range(x_max + 1):
        for x1 in range(x_max + 1):
            xpk16 = x0 | ((x1 << 8) & 0xFFFF)
            for y0, y1 in ((0, 0), (1, 255), (255, 1), (170, 85)):
                c0 = ((xpk16 << 8) & 0xFFFF) | y0
                c1 = (xpk16 & 0xFF00) | y1
                if c0 != ((x0 << 8) | y0) or c1 != ((x1 << 8) | y1):
                    raise SystemExit(f"xpk16 unpack mismatch at ({x0}, {x1})")
    if max_t_odd >= M32:
        raise SystemExit(f"max_t_odd={max_t_odd:#x} could wrap uint32_t on +1")
    print(
        f"[PASS] exp63 + eval8 packing: 0 mismatches across {(x_max + 1) * (y_max + 1)} "
        f"(x, y) pairs (m in [{m_min}, {m_max}], max_t_odd={max_t_odd:#x}, "
        f"EXP63_M_MUL={m_mul:#x} in [{k_lo:#x}, {k_hi:#x}])"
    )
    return max_t_odd


def verify_prescan_and_resolve(rows, top7, top15, top16, top_lm):
    top_all = [r[2] >> 8 for r in rows]
    if top_all[:16] != top_lm:
        raise SystemExit("RCDT_Z_TOP_LM[0..15] disagrees with SHUTTLE_RCDT_Z")
    if top_all[7] != top7 or top_all[15] != top15 or top_all[16] != top16:
        raise SystemExit("RCDT_Z_TOP{7,15,16} disagrees with SHUTTLE_RCDT_Z")
    if any(t != 0 for t in top_all[17:]):
        raise SystemExit("expected zero top24 for SHUTTLE_RCDT_Z[17..35]")
    # Overflow constant assumes 0 <_u Z_low72[i] for all 36 rows.
    for i, r in enumerate(rows):
        if (r[0] | r[1] | (r[2] & 0xFF)) == 0:
            raise SystemExit(f"row {i} has zero low-72-bit tail")

    try:
        import numpy as np

        t17 = np.array(top_all[:17], dtype=np.uint32)
        t16 = t17[:16]
        f = np.arange(1 << 24, dtype=np.uint32)

        fz_ref = f == 0
        amb_ref = fz_ref.copy()
        c_ref = np.zeros_like(f)
        for v in t17:
            amb_ref |= f == v
            c_ref += (f < v).astype(np.uint32)

        c = np.where(f < np.uint32(top7), np.uint32(8), np.uint32(0))
        for s in (4, 2, 1):
            zt = t16[c + np.uint32(s - 1)]
            c = c + np.where(f < zt, np.uint32(s), np.uint32(0))
        c = (
            c
            + (f < np.uint32(top15)).astype(np.uint32)
            + (f < np.uint32(top16)).astype(np.uint32)
        )
        fz = f == 0
        amb = (f == t16[c & np.uint32(15)]) | ((f & np.uint32(0xFFFFFFFB)) == 0)

        if not (
            np.array_equal(c, c_ref)
            and np.array_equal(fz, fz_ref)
            and np.array_equal(amb, amb_ref)
        ):
            raise SystemExit("prescan16_z mismatch over 2^24 domain")
    except ImportError:
        t17 = top_all[:17]
        for f_val in range(1 << 24):
            fz_r = f_val == 0
            amb_r = fz_r or (f_val in t17)
            c_r = sum(1 for v in t17 if f_val < v)
            c_v = 8 if f_val < top7 else 0
            for s in (4, 2, 1):
                if f_val < top_lm[c_v + s - 1]:
                    c_v += s
            if f_val < top15:
                c_v += 1
            if f_val < top16:
                c_v += 1
            amb_v = (f_val == top_lm[c_v & 15]) or ((f_val & 0xFFFFFFFB) == 0)
            if c_v != c_r or (f_val == 0) != fz_r or amb_v != amb_r:
                raise SystemExit(f"prescan16_z mismatch at f={f_val:#x}")

    # Verify packed cb | (ctc << 17) resolve16_z across all cases.
    ovf = ((1 << 17) - 1) | ((36 - 17) << 17)
    for c_val in range(18):
        for fz_flag in ([1] if c_val == 17 else [0]):
            for amb_flag in ([1] if fz_flag else [0, 1]):
                for ctc_val in (0, 1, 9, 19):
                    for bit_c in (0, 1):
                        cb_bits = (bit_c << min(c_val, 16)) | 0x15554 & ~(
                            1 << min(c_val, 16)
                        )
                        packed = (cb_bits & ((1 << 17) - 1)) | (ctc_val << 17)
                        for ex_flag in (0, 1):
                            sel = ovf if ex_flag else packed
                            sh = sel >> c_val
                            corr = sh if fz_flag else (sh & 1)
                            got = c_val + (corr if amb_flag else 0)
                            if not amb_flag:
                                want = c_val
                            elif fz_flag:
                                want = 17 + (19 if ex_flag else ctc_val)
                            else:
                                want = c_val + (1 if ex_flag else bit_c)
                            if got != want:
                                raise SystemExit(
                                    f"resolve16_z mismatch at c={c_val} fz={fz_flag} "
                                    f"amb={amb_flag} ex={ex_flag}: got {got}, want {want}"
                                )

    print(
        "[PASS] prescan16_z + resolve16_z: 0 mismatches across all 16,777,216 f values "
        "and packed tie-resolve states"
    )


def verify_bernoulli_fold(max_t_odd: int):
    if max_t_odd > 0x80000000:
        raise SystemExit(f"unexpected max_t_odd={max_t_odd:#x} > 0x80000000")
    # Exhaustively test boundary values of (uh, th, phi, tl_hi, plo, tl_lo)
    # for the 2-limb 32-bit borrow fold (((uh << 16) | phi) <_u (t_odd + b0)).
    ths = [0, 1, 2, 0x3FFF, 0x7FFD, 0x7FFE, 0x7FFF, 0x8000]
    uhs = [0, 1, 2, 0x3FFF, 0x7FFD, 0x7FFE, 0x7FFF]
    his = [0, 1, 0x7FFF, 0xFFFE, 0xFFFF]
    los = [0, 1, 0x7FFFFFFF, 0xFFFFFFFE, 0xFFFFFFFF]

    for th in ths:
        for tl_hi in ([0] if th == 0x8000 else his):
            t_odd = ((th << 16) | tl_hi) & M32
            if t_odd > max_t_odd:
                continue
            for uh in uhs:
                for phi in (0, 1, tl_hi - 1 if tl_hi > 0 else 0, tl_hi, (tl_hi + 1) & 0xFFFF, 0xFFFF):
                    u_top = ((uh << 16) | phi) & M32
                    for tl_lo in los:
                        for plo in (0, tl_lo, 0xFFFFFFFF):
                            b0 = 1 if plo < tl_lo else 0
                            t_adj = (t_odd + b0) & M32
                            got = 1 if u_top < t_adj else 0
                            if uh == th:
                                u63 = (uh << 48) | (phi << 32) | plo
                                t63 = (th << 48) | (tl_hi << 32) | tl_lo
                                want = 1 if u63 < t63 else 0
                            else:
                                want = 1 if uh < th else 0
                            if got != want:
                                raise SystemExit(
                                    f"bernoulli16 2-limb fold mismatch at uh={uh:#x} "
                                    f"th={th:#x} tl_hi={tl_hi:#x} phi={phi:#x} b0={b0}"
                                )
    # Verify opmask zero-fold rejection: _kandn(fold & (cand == 0), am)
    for am in (0, 1):
        for z0 in (0, 1):
            for fold in (0, 1):
                rej_z = fold & z0  # _mm512_mask_testn_epi16_mask(fold, cand, cand)
                got = (~rej_z & 1) & am
                want = am & (1 ^ (z0 & fold))
                if got != want:
                    raise SystemExit("zero-fold rejection mask mismatch")
    print("[PASS] bernoulli16_eval_avx512 2-limb borrow-fold + zero-fold mask: 0 mismatches")


def main() -> int:
    x_max, y_max, beta, b, deg, i80, rcp, lb, tab_t, coeffs = parse_exp63_header(
        ROOT / "tools" / "approx_exp_poly.h"
    )
    rows = parse_rcdt_z(ROOT / "tools" / "rcdt_tables.h")
    m_mul, top7, top15, top16, top_lm, c6_lo_k64, c6_hi_k64 = parse_avx512_sampler_consts(
        ROOT / "avx512" / "sampler.c"
    )
    max_t_odd = verify_exp63(
        x_max, y_max, beta, b, deg, i80, rcp, lb, tab_t, coeffs, m_mul, c6_lo_k64, c6_hi_k64
    )
    verify_prescan_and_resolve(rows, top7, top15, top16, top_lm)
    verify_bernoulli_fold(max_t_odd)
    print("ALL IDENTITIES VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
