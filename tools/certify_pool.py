#!/usr/bin/env python3
"""certify_pool.py -- exact rational certification of the SampleY single-stream
pool format and mini-batch caps (ref/sampler.h).

SampleY draws all T = KVEC * N wide-Gaussian coefficients of an attempt from
one continuous candidate stream backed by one CDT pool (W_s = 16 x 72-bit
words) and one Bernoulli pool (W_t = 32 x 48-bit words), stopping after at
most c = SAMPLE_Y_BATCH_CAP (73 / 120 / 231) 32-candidate mini-batches:

  - CDT fresh word f (24 bits): ambiguous iff f == 0 or f == (Z_i >> 72) for
    some row i of SHUTTLE_RCDT_Z (17 distinct nonzero values + 0 = 18 values),
    so p_s = 18 / 2^24 exactly.
  - Bernoulli fresh word u_h (15 bits): ambiguous iff u_h == thr63(x, y) >> 48.
    When y == 0, thr63(x, 0) >= 2^63 so thr63 >> 48 >= 2^15 > u_h (ambiguity
    probability 0); when y > 0, thr63 < 2^63 so thr63 >> 48 in [0, 2^15 - 1]
    and independent uniform u_h matches with probability 2^-15.  Thus every
    candidate is Bernoulli-ambiguous with probability <= p_t = 2^-15,
    independently across candidates.
  - Candidate acceptance probability `acc`: evaluated in exact rational
    arithmetic over all 37 x 256 (x, y) pairs from the committed SHUTTLE_RCDT_Z
    masses and exact min(thr63(x, y), 2^63) / 2^63 Bernoulli acceptance, with
    1/2 zero-fold at (x, y) = (0, 0), then rounded down to acc_lo =
    floor(acc * 2^40) / 2^40 so the binomial lower tail is an exact upper bound.

For cap c mini-batches (n = 32 * c candidates), an attempt restarts iff fewer
than T candidates accept within n trials, or > W_s CDT ties occur, or > W_t
Bernoulli ties occur:

    P[exhaust] <= P[Bin(32c, acc_lo) < T]
                + C(32c, W_s + 1) * p_s^(W_s + 1)
                + C(32c, W_t + 1) * p_t^(W_t + 1).

All terms are evaluated in exact Python integer / rational arithmetic.  Exits
non-zero if any header macro mismatches or if P[exhaust] > 2^-150 per attempt.
"""
import argparse
import math
import os
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "pyref"))
from gauss_ref import shuttle_exp63_thr  # noqa: E402
from sampler_ref import rcdt_tables  # noqa: E402

ROOT = os.path.normpath(os.path.join(HERE, ".."))
SAMPLER_H = os.path.join(ROOT, "ref", "sampler.h")

MODES = {
    128: dict(KVEC=7, N=256),
    256: dict(KVEC=6, N=512),
    512: dict(KVEC=6, N=1024),
}
BATCH = 32
TARGET_LOG2 = -150.0
QS_LOG2 = 80


def macro(path, name):
    m = re.search(r"#\s*define\s+%s\s+\(?(\d+)" % name, open(path).read())
    if not m:
        raise SystemExit("macro %s not found in %s" % (name, path))
    return int(m.group(1))


def mode_macro(path, name, mode):
    txt = open(path).read()
    m = re.search(
        r"SHUTTLE_MODE == %d\s*\n#\s*define\s+%s\s+(\d+)" % (mode, name), txt
    )
    if not m:
        raise SystemExit("macro %s (mode %d) not found" % (name, mode))
    return int(m.group(1))


def sample_y_unit_macros(path):
    txt = open(path).read()
    m = re.search(
        r"#if defined\(SHA3_MODE\)\s*"
        r"#\s*define\s+SAMPLE_Y_LANES\s+(\d+)\s*"
        r"#\s*if\s+SHUTTLE_MODE\s*==\s*128\s*"
        r"#\s*define\s+SAMPLE_Y_LANE_UNIT_BYTES\s+(\d+)\s*"
        r"#\s*else\s*"
        r"#\s*define\s+SAMPLE_Y_LANE_UNIT_BYTES\s+(\d+)\s*"
        r"#\s*endif\s*"
        r"#else\s*"
        r"#\s*define\s+SAMPLE_Y_LANES\s+(\d+)\s*"
        r"#\s*define\s+SAMPLE_Y_LANE_UNIT_BYTES\s+(\d+)\s*"
        r"#endif",
        txt,
    )
    if not m:
        raise SystemExit("SAMPLE_Y_LANES / SAMPLE_Y_LANE_UNIT_BYTES block not found in %s" % path)
    vals = tuple(int(g) for g in m.groups())
    if vals != (8, 168, 136, 16, 128):
        raise SystemExit("unexpected SAMPLE_Y unit macros in %s: %r" % (path, vals))
    sha3_lanes, sha3_u128, sha3_u256, ngcc_lanes, ngcc_u = vals
    return {
        128: (sha3_lanes * sha3_u128, ngcc_lanes * ngcc_u),
        256: (sha3_lanes * sha3_u256, ngcc_lanes * ngcc_u),
        512: (sha3_lanes * sha3_u256, ngcc_lanes * ngcc_u),
    }


def log2(x):
    x = Fraction(x)
    if x <= 0:
        return -math.inf
    return math.log2(x.numerator) - math.log2(x.denominator)


def upper_tail(n, p, k):
    """Exact union-bound upper tail C(n, k) * p^k >= P[Bin(n, p) >= k]."""
    return math.comb(n, k) * (p ** k) if k <= n else Fraction(0)


def lower_tail(n, p, k):
    """Exact P[Bin(n, p) < k] in rational arithmetic via division-free Horner."""
    p = Fraction(p)
    if k <= 0:
        return Fraction(0)
    if k > n:
        return Fraction(1)
    P, D = p.numerator, p.denominator
    Q = D - P
    m = n - k
    # S_m = sum_{r=0}^m C(n, r) Q^r P^{m - r}; then sum_{j=k}^n = P^k * S_m.
    acc_h = 1
    c = 1
    q_pow = 1
    for r in range(1, m + 1):
        c = c * (n - r + 1) // r
        q_pow *= Q
        acc_h = acc_h * P + c * q_pow
    dn = D ** n
    geq_num = (P ** k) * acc_h
    return Fraction(dn - geq_num, dn)


def _selfcheck_lower_tail():
    p = Fraction(3, 7)
    q = 1 - p
    for n, k in [(0, 0), (10, 4), (17, 11), (12, 13)]:
        ref = sum(math.comb(n, j) * (p ** j) * (q ** (n - j))
                  for j in range(min(k, n + 1)))
        assert lower_tail(n, p, k) == ref


def main():
    _selfcheck_lower_tail()
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--log", default=os.path.join(HERE, "log", "pool_certify.txt")
    )
    args = ap.parse_args()

    unit_bytes = sample_y_unit_macros(SAMPLER_H)
    ws = macro(SAMPLER_H, "SAMPLE_Y_POOL_S_WORDS")
    ws_bytes = macro(SAMPLER_H, "SAMPLE_Y_POOL_S_WORD_BYTES")
    wt = macro(SAMPLER_H, "SAMPLE_Y_POOL_T_WORDS")
    wt_bytes = macro(SAMPLER_H, "SAMPLE_Y_POOL_T_WORD_BYTES")
    sfresh = macro(SAMPLER_H, "SAMPLE_Y_CDT_FRESH_BITS")
    tfresh = macro(SAMPLER_H, "SAMPLE_Y_TAIL_FRESH_BITS")
    tpool = macro(SAMPLER_H, "SAMPLE_Y_TAIL_POOL_BITS")
    tbits = tfresh + tpool

    pool_bytes = ws * ws_bytes + wt * wt_bytes
    batch_bytes = BATCH * (sfresh // 8 + 1 + (tfresh + 1) // 8)
    if (ws, ws_bytes, wt, wt_bytes, sfresh, tfresh, tpool, pool_bytes, batch_bytes) != (
        16, 9, 32, 6, 24, 15, 48, 336, 192
    ):
        raise SystemExit(
            f"unexpected sampler.h layout constants: "
            f"ws={ws}x{ws_bytes}B wt={wt}x{wt_bytes}B sfresh={sfresh} "
            f"tfresh={tfresh} tpool={tpool}"
        )

    Z = rcdt_tables()["Z"]
    vals = [r[0] | (r[1] << 32) | (r[2] << 64) for r in Z]
    assert vals == sorted(vals, reverse=True)
    nz_tops = [v >> (96 - sfresh) for v in vals if (v >> (96 - sfresh)) != 0]
    if len(nz_tops) != len(set(nz_tops)):
        raise SystemExit("nonzero top24 prefixes of SHUTTLE_RCDT_Z are not distinct")
    tops = sorted(set(nz_tops) | {0})
    p_s = Fraction(len(tops), 1 << sfresh)
    p_t = Fraction(1, 1 << tfresh)

    # Exact acceptance probability of one candidate under min(thr63, 2^63) / 2^63.
    px = []
    prev = 1 << 96
    for v in vals + [0]:
        px.append(prev - v)
        prev = v

    scale_u = 1 << tbits  # 2^63
    num = Fraction(0)
    for x in range(len(px)):
        s = Fraction(0)
        for y in range(256):
            thr = min(shuttle_exp63_thr(x, y), scale_u)
            s += Fraction(thr, 2) if (x == 0 and y == 0) else thr
        num += px[x] * s
    acc = num / ((1 << 96) * 256 * scale_u)
    acc_lo = Fraction(math.floor(acc * (1 << 40)), 1 << 40)

    out = []
    out.append("=== SHUTTLE SampleY single-stream pool-format certification ===")
    out.append(
        "pool: W_s = %d CDT words (%d bit, %d B), W_t = %d Bernoulli words "
        "(%d bit, %d B); %d B total"
        % (ws, 96 - sfresh, ws_bytes, wt, tpool, wt_bytes, pool_bytes)
    )
    out.append(
        "mini-batch: %d candidates, %d B ([32x3B f:%d] [32x1B y:8] [32x2B fold|u_h:%d])"
        % (BATCH, batch_bytes, sfresh, tfresh)
    )
    out.append(
        "RCDT_Z: %d rows, %d distinct nonzero top24 + zero -> %d distinct values"
        % (len(vals), len(nz_tops), len(tops))
    )
    out.append(
        "p_s = %d/2^%d = 2^%.3f, p_t = 2^-%d"
        % (len(tops), sfresh, log2(p_s), tfresh)
    )
    out.append(
        "acceptance acc = %.12f (certified lower bound: %d/2^40)"
        % (float(acc), acc_lo.numerator)
    )

    rc = 0
    for mode, d in MODES.items():
        T = d["KVEC"] * d["N"]
        c_hdr = mode_macro(SAMPLER_H, "SAMPLE_Y_BATCH_CAP", mode)
        c_min = math.ceil(T / (BATCH * float(acc)))
        best = None
        for c in range(max(c_hdr - 4, c_min), c_hdr + 6):
            n_cand = BATCH * c
            ecap = lower_tail(n_cand, acc_lo, T)
            es = upper_tail(n_cand, p_s, ws + 1)
            et = upper_tail(n_cand, p_t, wt + 1)
            tot = ecap + es + et
            if c == c_hdr:
                hdr_eval = (tot, c, ecap, es, et)
            if best is None or tot < best[0]:
                best = (tot, c, ecap, es, et)

        att, c, ecap, es, et = hdr_eval
        opt_att, opt_c, _, _, _ = best
        sign_bytes = (T + 7) // 8
        mean_batches = T / (BATCH * float(acc))
        mean_stream_bytes = sign_bytes + pool_bytes + batch_bytes * mean_batches

        out.append("")
        out.append("SHUTTLE-%d: T = %d total outputs (single stream)" % (mode, T))
        out.append(
            "  SAMPLE_Y_BATCH_CAP = %d mini-batches (%d candidates; "
            "unconstrained optimum c = %d, log2 eps = %.2f)"
            % (c, BATCH * c, opt_c, log2(opt_att))
        )
        out.append("  log2 P[Bin(%d, acc_lo) < %d]   = %.2f" % (BATCH * c, T, log2(ecap)))
        out.append("  log2 P[>%d CDT-ambiguous]       = %.2f" % (ws, log2(es)))
        out.append("  log2 P[>%d Bernoulli-ambiguous] = %.2f" % (wt, log2(et)))
        out.append("  log2 eps_pool per attempt       = %.2f" % log2(att))
        out.append(
            "  log2 (2^%d queries * 2 eps / (1/2)) = %.2f   "
            "(joint pointwise factor - 1 over Q_s)"
            % (QS_LOG2, QS_LOG2 + 2 + log2(att))
        )
        sha3_unit, ngcc_unit = unit_bytes[mode]
        out.append(
            "  expected stream consumption     = %.1f mini-batches, %.0f B "
            "(%.2f SHA3 %dB units / %.2f NGCC %dB units)"
            % (mean_batches, mean_stream_bytes,
               mean_stream_bytes / float(sha3_unit), sha3_unit,
               mean_stream_bytes / float(ngcc_unit), ngcc_unit)
        )
        if log2(att) > TARGET_LOG2:
            out.append("  FAIL: above 2^%.0f per attempt" % TARGET_LOG2)
            rc = 1
        if abs(c - opt_c) > 1:
            out.append("  FAIL: SAMPLE_Y_BATCH_CAP=%d far from optimum %d" % (c, opt_c))
            rc = 1

    out.append("")
    out.append("VERDICT: %s" % ("PASS" if rc == 0 else "FAIL"))
    text = "\n".join(out) + "\n"
    sys.stdout.write(text)
    os.makedirs(os.path.dirname(args.log), exist_ok=True)
    open(args.log, "w").write(text)
    return rc


if __name__ == "__main__":
    sys.exit(main())
