#!/usr/bin/env python3
"""certify_pool.py -- exhaustion bound and block sizing of the pool-format
SampleY (ref/sampler.h, ref/polyvec.h).

Pool format: a wide candidate reads 32 fresh bits f of its 96-bit CDT word V
and 23 fresh bits u_h of its 64-bit Bernoulli word U; the low bits of V (U)
come from the lane's CDT (Bernoulli) pool, one word per ambiguous candidate in
candidate order.  A candidate is CDT-ambiguous iff f equals the high limb of
an RCDT_Z row, and Bernoulli-ambiguous iff u_h == p_hat >> 41.  Up to the first
exhaustion the emitted values equal those of the full-width sampler
(coupling), so with restart the emitted law is the full-width law conditioned
on "no exhaustion": pointwise at most 1 / (1 - eps) times it, eps the
per-attempt exhaustion probability bounded here.

Bound (per lane; union over the XOF_STREAMS = 16 lanes of an attempt).  In
the full-width experiment the ambiguity indicators of the lane's infinite
candidate sequence are i.i.d. Bernoulli(p_s), p_s = #{distinct high limbs} /
2^32 (f is uniform), and i.i.d. Bernoulli(2^-23) (u_h is uniform and
independent of p_hat).  Let J be the number of mini-batches the lane
processes (every candidate of a processed mini-batch is counted) and c >= 1:

  P[exhaust] <= P[J > c] + P[Bin(32c, p_s) >= W_s + 1]
                         + P[Bin(32c, 2^-23) >= W_t + 1],
  P[J > c] = P[Bin(32c, acc) < T],  P[Bin(n, p) >= k] <= C(n, k) p^k,

T = KVEC*n/16 outputs per lane and acc the exact acceptance probability of a
candidate (from the RCDT rows and the exact Q64 ApproxExp value of every
(x, y), zero-fold included), rounded down to a multiple of 2^-40 (a lower
bound makes the lower tail an upper bound).  All tails are evaluated in
exact rational arithmetic; c is chosen to minimize the bound.

Block sizing: SAMPLE_Y_FIRST_BATCHES (K0) minimizes the expected SM3
compressions of a lane, ceil(L/32) + 2 per squeeze of L bytes (one first
block of signs + pool + K0 batches, one squeeze per further batch).

Usage: python3 tools/certify_pool.py [--log tools/log/pool_certify.txt]
Checks the constants it certifies against ref/sampler.h and ref/polyvec.h and
exits non-zero on a mismatch or if a bound exceeds 2^-150 per attempt.
"""
import argparse
import math
import os
import re
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "pyref"))
from gauss_ref import approx_exp_accept_q64  # noqa: E402
from sampler_ref import rcdt_tables  # noqa: E402

ROOT = os.path.normpath(os.path.join(HERE, ".."))
SAMPLER_H = os.path.join(ROOT, "ref", "sampler.h")
POLYVEC_H = os.path.join(ROOT, "ref", "polyvec.h")

MODES = {128: dict(KVEC=7, N=256), 256: dict(KVEC=6, N=512),
         512: dict(KVEC=6, N=1024)}
LANES = 16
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
    m = re.search(r"SHUTTLE_MODE == %d\s*\n#\s*define\s+%s\s+(\d+)"
                  % (mode, name), txt)
    if not m:
        raise SystemExit("macro %s (mode %d) not found" % (name, mode))
    return int(m.group(1))


def log2(x):
    x = Fraction(x)
    if x == 0:
        return -math.inf
    return math.log2(x.numerator) - math.log2(x.denominator)


def upper_tail(n, p, k):
    """C(n, k) p^k >= P[Bin(n, p) >= k] (union over k-subsets)."""
    return math.comb(n, k) * p ** k if k <= n else Fraction(0)


def lower_tail(n, p, k):
    """P[Bin(n, p) < k], exact."""
    q = 1 - p
    return sum(math.comb(n, j) * p ** j * q ** (n - j) for j in range(k))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", default=os.path.join(HERE, "log",
                                                  "pool_certify.txt"))
    args = ap.parse_args()

    ws = macro(SAMPLER_H, "SAMPLE_Y_POOL_S_WORDS")
    wt = macro(SAMPLER_H, "SAMPLE_Y_POOL_T_WORDS")
    tfresh = macro(SAMPLER_H, "SAMPLE_Y_EXP_FRESH_BITS")
    cand_bytes = macro(SAMPLER_H, "SAMPLE_Y_CAND_BYTES")
    pool_bytes = 8 * ws + 6 * wt
    batch_bytes = BATCH * cand_bytes

    Z = rcdt_tables()["Z"]
    vals = [r[0] | (r[1] << 32) | (r[2] << 64) for r in Z]
    assert vals == sorted(vals, reverse=True)
    tops = sorted({v >> 64 for v in vals})
    p_s = Fraction(len(tops), 1 << 32)
    p_t = Fraction(1, 1 << tfresh)

    # exact acceptance probability of one candidate
    px = []
    prev = 1 << 96
    for v in vals + [0]:
        px.append(prev - v)
        prev = v
    num = Fraction(0)
    for x in range(len(px)):
        s = Fraction(0)
        for y in range(256):
            ph = approx_exp_accept_q64(x, y)
            s += Fraction(ph, 2) if (x == 0 and y == 0) else ph
        num += px[x] * s
    acc = num / ((1 << 96) * 256 * (1 << 64))
    acc_lo = Fraction(math.floor(acc * (1 << 40)), 1 << 40)

    out = []
    out.append("=== SHUTTLE SampleY pool-format certification ===")
    out.append("pool: W_s = %d CDT words (64 bit), W_t = %d Bernoulli words "
               "(%d bit); %d B" % (ws, wt, 64 - tfresh, pool_bytes))
    out.append("candidate word: %d B (fold | u_h:%d | y:8 | f:32); "
               "mini-batch %d B" % (cand_bytes, tfresh, batch_bytes))
    out.append("RCDT_Z: %d rows, %d distinct high limbs (0 included: %s)"
               % (len(vals), len(tops), 0 in tops))
    out.append("p_s = %d/2^32 = 2^%.3f, p_t = 2^-%d"
               % (len(tops), log2(p_s), tfresh))
    out.append("acceptance acc = %.12f (lower bound used: %s/2^40)"
               % (float(acc), acc_lo.numerator))
    rc = 0
    for mode, d in MODES.items():
        T = d["KVEC"] * d["N"] // LANES
        best = None
        for c in range(-(-T // BATCH), 60):
            ecap = lower_tail(BATCH * c, acc_lo, T)
            es = upper_tail(BATCH * c, p_s, ws + 1)
            et = upper_tail(BATCH * c, p_t, wt + 1)
            lane = ecap + es + et
            if best is None or lane < best[0]:
                best = (lane, c, ecap, es, et)
            if log2(ecap) < -400:
                break
        lane, c, ecap, es, et = best
        att = LANES * lane
        out.append("")
        out.append("SHUTTLE-%d: T = %d outputs/lane" % (mode, T))
        out.append("  cap c = %d mini-batches (%d candidates)"
                   % (c, BATCH * c))
        out.append("  log2 P[J > c]                 = %.1f" % log2(ecap))
        out.append("  log2 P[>%d CDT-ambiguous]      = %.1f" % (ws, log2(es)))
        out.append("  log2 P[>%d Bernoulli-ambiguous] = %.1f"
                   % (wt, log2(et)))
        out.append("  log2 eps per lane             = %.1f" % log2(lane))
        out.append("  log2 eps per attempt (16 lanes) = %.1f" % log2(att))
        out.append("  log2 (2^%d queries * 2 eps / (1/2)) = %.1f   "
                   "(joint pointwise factor - 1 over Q_s)"
                   % (QS_LOG2, QS_LOG2 + 2 + log2(att)))
        if log2(att) > TARGET_LOG2:
            out.append("  FAIL: above 2^%d per attempt" % TARGET_LOG2)
            rc = 1

        # block sizing
        a = float(acc)
        signb = (T + 7) // 8

        def p_j_gt(b):
            n = BATCH * b
            if n == 0:
                return 1.0
            return sum(math.exp(math.lgamma(n + 1) - math.lgamma(j + 1) -
                                math.lgamma(n - j + 1) + j * math.log(a) +
                                (n - j) * math.log1p(-a))
                       for j in range(min(T, n + 1)))
        pj = [p_j_gt(b) for b in range(0, c + 2)]
        costs = {}
        for k0 in range(max(1, -(-T // BATCH)), -(-T // BATCH) + 4):
            first = signb + pool_bytes + k0 * batch_bytes
            extra = sum(pj[b] for b in range(k0, len(pj)))
            costs[k0] = (-(-first // 32) + 2 + extra * (batch_bytes // 32 + 2),
                         first, extra)
        k0 = min(costs, key=lambda k: costs[k][0])
        have = mode_macro(POLYVEC_H, "SAMPLE_Y_FIRST_BATCHES", mode)
        ej = sum(pj[b] for b in range(0, len(pj)))  # E[J] = sum P[J > b]
        old_bytes = signb + 8 + 676 * ej
        new_bytes = signb + pool_bytes + batch_bytes * (
            k0 + sum(pj[b] for b in range(k0, len(pj))))
        out.append("  E[J] = %.3f mini-batches (%.1f candidates, "
                   "%.2f per output)" % (ej, BATCH * ej, BATCH * ej / T))
        for k, (cost, first, extra) in sorted(costs.items()):
            out.append("  K0 = %d: first block %d B, E[extra squeezes] "
                       "%.3f, E[compressions] %.2f%s"
                       % (k, first, extra, cost, "  <- min" if k == k0
                          else ""))
        out.append("  P[J <= K0] = %.4f, P[J < K0] = %.4f"
                   % (1 - pj[k0], max(0.0, 1 - pj[k0 - 1])))
        out.append("  SAMPLE_Y_FIRST_BATCHES: derived %d, polyvec.h %d %s"
                   % (k0, have, "OK" if k0 == have else "MISMATCH"))
        if k0 != have:
            rc = 1
        out.append("  SampleY bytes/lane: old %.0f, new %.0f (%.1f%%); "
                   "per signature old %.0f, new %.0f"
                   % (old_bytes, new_bytes, 100 * (new_bytes / old_bytes - 1),
                      LANES * old_bytes, LANES * new_bytes))
    out.append("")
    out.append("VERDICT: %s" % ("PASS" if rc == 0 else "FAIL"))
    text = "\n".join(out) + "\n"
    sys.stdout.write(text)
    os.makedirs(os.path.dirname(args.log), exist_ok=True)
    open(args.log, "w").write(text)
    return rc


if __name__ == "__main__":
    sys.exit(main())
