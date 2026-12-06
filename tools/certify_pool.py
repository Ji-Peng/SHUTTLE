#!/usr/bin/env python3
"""certify_pool.py -- exact rational certification of the SampleY single-stream
pool format and mini-batch caps (ref/sampler.h).

SampleY draws all T = KVEC * N wide-Gaussian coefficients of an attempt from
one continuous candidate stream backed by one CDT pool and one Bernoulli pool,
stopping after at most c = SAMPLE_Y_BATCH_CAP (73 / 120 / 231) 32-candidate
mini-batches:

  - CDT fresh word f (sfresh bits): ambiguous iff f == 0 or f ==
    (Z_i >> (96 - sfresh)) for some row i of SHUTTLE_RCDT_Z, so
    p_s = |H_sfresh| / 2^sfresh exactly, independently across all 32*c
    candidates.
  - Bernoulli fresh word u_h (tfresh bits): conditional on (x, y), ambiguous
    iff u_h == thr63(x, y) >> tpool.  When y == 0, thr63(x, 0) >= 2^63 so
    thr63 >> tpool >= 2^tfresh > u_h (ambiguity probability 0); when y > 0,
    thr63 < 2^63 so thr63 >> tpool in [0, 2^tfresh - 1] and independent
    uniform u_h matches with probability 2^-tfresh.  Conditional on all (x, y),
    the tie indicators are independent with probability <= p_t = 2^-tfresh, so
    their sum over <= 32*c consumed candidates is stochastically dominated by
    Bin(32*c, p_t).
  - Candidate acceptance probability `acc`: evaluated in exact rational
    arithmetic over all 37 x 256 (x, y) pairs from the committed SHUTTLE_RCDT_Z
    masses and exact min(thr63(x, y), 2^63) / 2^63 Bernoulli acceptance, with
    1/2 zero-fold at (x, y) = (0, 0), then rounded down to acc_lo =
    floor(acc * 2^40) / 2^40 so the binomial lower tail is an exact upper bound.
  - Zero fold: a candidate with (x, y) = (0, 0) consumes one bit of the
    zero-fold pool; these events are independent across candidates with
    probability p_{z=0} = (2^96 - Z[0]) / 2^104, so their count is
    Bin(32*c, p_{z=0}) and the fold pool fails with its upper tail.

For cap c mini-batches (n = 32 * c candidates) and worst-case attempt budget
B per signature (B = 24 / 38 / 66 for modes 128 / 256 / 512), an attempt
restarts iff fewer than T candidates accept within n trials, or > W_s CDT ties
occur, or > W_t Bernoulli ties occur:

    eps_attempt <= P[Bin(32c, acc_lo) < T]
                 + P[Bin(32c, p_s) >= W_s + 1]
                 + P[Bin(32c, p_t) >= W_t + 1],
    eps_sig     <= B * eps_attempt.

All binomial tails are evaluated in exact Python integer / rational arithmetic
(no union-bound approximation).  Exits non-zero if any header macro mismatches
or if eps_sig >= 2^-150 per signature.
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
    128: dict(KVEC=7, N=256, B=24),
    256: dict(KVEC=6, N=512, B=38),
    512: dict(KVEC=6, N=1024, B=66),
}
BATCH = 32
TARGET_LOG2 = -150
TARGET_EPS = Fraction(1, 1 << (-TARGET_LOG2))
QS_LOG2 = 80


def macro(path, name):
    m = re.search(r"#\s*define\s+%s\s+\(?(\d+)" % name, open(path).read())
    if not m:
        raise SystemExit("macro %s not found in %s" % (name, path))
    return int(m.group(1))


def mode_macros_block(path, name):
    txt = open(path).read()
    out = {}
    for blk in re.split(r"#(?:if|elif)\s+SHUTTLE_MODE\s*==\s*", txt)[1:]:
        m_id = re.match(r"(\d+)", blk)
        if not m_id:
            continue
        mode = int(m_id.group(1))
        body = blk.split("#else")[0].split("#endif")[0]
        m = re.search(r"#\s*define\s+%s\s+(\d+)" % name, body)
        if m:
            out[mode] = int(m.group(1))
    if set(out) != set(MODES):
        raise SystemExit("macro %s not found for all modes in %s: %r" % (name, path, out))
    return out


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


def lower_tail(n, p, k):
    """Exact P[Bin(n, p) < k] in rational arithmetic via division-free Horner."""
    p = Fraction(p)
    if k <= 0:
        return Fraction(0)
    if k > n:
        return Fraction(1)
    P, D = p.numerator, p.denominator
    Q = D - P
    dn = D ** n
    if k <= n - k + 1:
        # Sum the k lower terms j = 0 .. k-1:
        # sum_{j=0}^{k-1} C(n, j) P^j Q^{n-j} = Q^{n-(k-1)} * sum_{j=0}^{k-1} C(n, j) P^j Q^{(k-1)-j}.
        acc_l = 1
        c = 1
        p_pow = 1
        for j in range(1, k):
            c = c * (n - j + 1) // j
            p_pow *= P
            acc_l = acc_l * Q + c * p_pow
        lt_num = (Q ** (n - k + 1)) * acc_l
        return Fraction(lt_num, dn)
    m = n - k
    # S_m = sum_{r=0}^m C(n, r) Q^r P^{m - r}; then sum_{j=k}^n = P^k * S_m.
    acc_h = 1
    c = 1
    q_pow = 1
    for r in range(1, m + 1):
        c = c * (n - r + 1) // r
        q_pow *= Q
        acc_h = acc_h * P + c * q_pow
    geq_num = (P ** k) * acc_h
    return Fraction(dn - geq_num, dn)


def upper_tail(n, p, k):
    """Exact binomial upper tail P[Bin(n, p) >= k] = 1 - P[Bin(n, p) < k]."""
    if k <= 0:
        return Fraction(1)
    if k > n:
        return Fraction(0)
    return Fraction(1) - lower_tail(n, p, k)


def _selfcheck_tails():
    p = Fraction(3, 7)
    q = 1 - p
    for n, k in [(0, 0), (10, 0), (10, 1), (10, 4), (17, 11), (12, 12), (12, 13)]:
        ref_lt = sum(math.comb(n, j) * (p ** j) * (q ** (n - j))
                     for j in range(min(k, n + 1)))
        ref_ut = sum(math.comb(n, j) * (p ** j) * (q ** (n - j))
                     for j in range(max(k, 0), n + 1))
        assert lower_tail(n, p, k) == ref_lt
        assert upper_tail(n, p, k) == ref_ut
        assert lower_tail(n, p, k) + upper_tail(n, p, k) == 1


def main():
    _selfcheck_tails()
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--log", default=os.path.join(HERE, "log", "pool_certify.txt")
    )
    args = ap.parse_args()

    unit_bytes = sample_y_unit_macros(SAMPLER_H)
    ws_by_mode = mode_macros_block(SAMPLER_H, "SAMPLE_Y_POOL_S_WORDS")
    wt_by_mode = mode_macros_block(SAMPLER_H, "SAMPLE_Y_POOL_T_WORDS")
    wf_words_by_mode = mode_macros_block(SAMPLER_H, "SAMPLE_Y_POOL_F_WORDS")
    cap_by_mode = mode_macros_block(SAMPLER_H, "SAMPLE_Y_BATCH_CAP")
    ws_bytes = macro(SAMPLER_H, "SAMPLE_Y_POOL_S_WORD_BYTES")
    wt_bytes = macro(SAMPLER_H, "SAMPLE_Y_POOL_T_WORD_BYTES")
    wf_word_bytes = macro(SAMPLER_H, "SAMPLE_Y_POOL_F_WORD_BYTES")
    sfresh = macro(SAMPLER_H, "SAMPLE_Y_CDT_FRESH_BITS")
    tfresh = macro(SAMPLER_H, "SAMPLE_Y_TAIL_FRESH_BITS")
    tpool = macro(SAMPLER_H, "SAMPLE_Y_TAIL_POOL_BITS")
    tbits = tfresh + tpool

    batch_bytes = BATCH * (sfresh // 8 + 1 + tfresh // 8)
    if (
        ws_by_mode[128],
        ws_by_mode[256],
        ws_by_mode[512],
        ws_bytes,
        wt_by_mode[128],
        wt_by_mode[256],
        wt_by_mode[512],
        wt_bytes,
        wf_words_by_mode[128],
        wf_words_by_mode[256],
        wf_words_by_mode[512],
        wf_word_bytes,
        sfresh,
        tfresh,
        tpool,
        batch_bytes,
    ) != (33, 37, 45, 10, 80, 99, 136, 7, 1, 1, 2, 8, 16, 8, 55, 128):
        raise SystemExit(
            f"unexpected sampler.h layout constants: "
            f"ws={ws_by_mode}x{ws_bytes}B wt={wt_by_mode}x{wt_bytes}B "
            f"wf={wf_words_by_mode}x{wf_word_bytes}B sfresh={sfresh} "
            f"tfresh={tfresh} tpool={tpool} batch={batch_bytes}"
        )

    Z = rcdt_tables()["Z"]
    vals = [r[0] | (r[1] << 32) | (r[2] << 64) for r in Z]
    assert vals == sorted(vals, reverse=True)
    nz_tops = [v >> (96 - sfresh) for v in vals if (v >> (96 - sfresh)) != 0]
    if len(nz_tops) != len(set(nz_tops)):
        raise SystemExit(
            f"nonzero top{sfresh} prefixes of SHUTTLE_RCDT_Z are not distinct"
        )
    tops = sorted(set(nz_tops) | {0})
    p_s = Fraction(len(tops), 1 << sfresh)
    p_t = Fraction(1, 1 << tfresh)

    # Exact acceptance probability of one candidate under min(thr63, 2^63) / 2^63
    # and exact zero-candidate probability p_z0 = P(x=0, y=0) = (2^96 - Z[0]) / 2^104,
    # bounded above by p_z0_hi = ceil(p_z0 * 2^40) / 2^40 for fast rational Horner.
    px = []
    prev = 1 << 96
    for v in vals + [0]:
        px.append(prev - v)
        prev = v

    p_z0 = Fraction(px[0], (1 << 96) * 256)
    p_z0_hi = Fraction((p_z0.numerator * (1 << 40) + p_z0.denominator - 1) // p_z0.denominator, 1 << 40)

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

    wf_bits_by_mode = {m: 8 * wf_word_bytes * wf_words_by_mode[m] for m in MODES}
    pool_bytes_by_mode = {
        m: ws_by_mode[m] * ws_bytes
        + wt_by_mode[m] * wt_bytes
        + wf_words_by_mode[m] * wf_word_bytes
        for m in MODES
    }

    out = []
    out.append("=== SHUTTLE SampleY single-stream pool-format certification ===")
    out.append(
        "pool: W_s = %d/%d/%d CDT words (%d bit, %d B), "
        "W_t = %d/%d/%d Bernoulli words (%d bit in %d B), "
        "W_f = %d/%d/%d zero-fold bits (%d/%d/%d B); %d/%d/%d B total"
        % (
            ws_by_mode[128],
            ws_by_mode[256],
            ws_by_mode[512],
            96 - sfresh,
            ws_bytes,
            wt_by_mode[128],
            wt_by_mode[256],
            wt_by_mode[512],
            tpool,
            wt_bytes,
            wf_bits_by_mode[128],
            wf_bits_by_mode[256],
            wf_bits_by_mode[512],
            wf_words_by_mode[128] * wf_word_bytes,
            wf_words_by_mode[256] * wf_word_bytes,
            wf_words_by_mode[512] * wf_word_bytes,
            pool_bytes_by_mode[128],
            pool_bytes_by_mode[256],
            pool_bytes_by_mode[512],
        )
    )
    out.append(
        "mini-batch: %d candidates, %d B ([32x%dB f:%d] [32x1B y:8] [32x%dB u_h:%d])"
        % (BATCH, batch_bytes, sfresh // 8, sfresh, tfresh // 8, tfresh)
    )
    out.append(
        "RCDT_Z: %d rows, %d distinct nonzero top%d + zero -> %d distinct values"
        % (len(vals), len(nz_tops), sfresh, len(tops))
    )
    out.append(
        "p_s = %d/2^%d = 2^%.3f, p_t = 2^-%d, p_{z=0} = 2^%.3f (certified upper: %d/2^%d)"
        % (len(tops), sfresh, log2(p_s), tfresh, log2(p_z0), p_z0_hi.numerator,
           p_z0_hi.denominator.bit_length() - 1)
    )
    out.append(
        "acceptance acc = %.12f (certified lower bound: %d/2^40)"
        % (float(acc), acc_lo.numerator)
    )

    rc = 0
    for mode, d in MODES.items():
        T = d["KVEC"] * d["N"]
        B = d["B"]
        ws = ws_by_mode[mode]
        wt = wt_by_mode[mode]
        wf = wf_bits_by_mode[mode]
        pool_bytes = pool_bytes_by_mode[mode]
        c_hdr = cap_by_mode[mode]
        c_min = math.ceil(T / (BATCH * float(acc)))
        best = None
        for c in range(max(c_hdr - 4, c_min), c_hdr + 6):
            n_cand = BATCH * c
            ecap = lower_tail(n_cand, acc_lo, T)
            es = upper_tail(n_cand, p_s, ws + 1)
            et = upper_tail(n_cand, p_t, wt + 1)
            ef = upper_tail(n_cand, p_z0_hi, wf + 1)
            tot = ecap + es + et + ef
            if c == c_hdr:
                hdr_eval = (tot, c, ecap, es, et, ef)
            if best is None or tot < best[0]:
                best = (tot, c, ecap, es, et, ef)

        att, c, ecap, es, et, ef = hdr_eval
        sig_eps = B * att
        opt_att, opt_c, _, _, _, _ = best
        opt_sig = B * opt_att
        sign_bytes = (T + 7) // 8
        mean_batches = T / (BATCH * float(acc))
        mean_stream_bytes = sign_bytes + pool_bytes + batch_bytes * mean_batches
        sha3_unit, ngcc_unit = unit_bytes[mode]

        out.append("")
        out.append(
            "SHUTTLE-%d: T = %d total outputs, B = %d worst-case attempts/sig"
            % (mode, T, B)
        )
        out.append(
            "  SAMPLE_Y_BATCH_CAP = %d mini-batches (%d candidates; "
            "unconstrained optimum c = %d, log2 eps_attempt = %.2f, log2 eps_sig = %.2f)"
            % (c, BATCH * c, opt_c, log2(opt_att), log2(opt_sig))
        )
        out.append("  log2 P[Bin(%d, acc_lo) < %d]    = %.2f" % (BATCH * c, T, log2(ecap)))
        out.append("  log2 P[Bin(%d, p_s) > %d]        = %.2f" % (BATCH * c, ws, log2(es)))
        out.append("  log2 P[Bin(%d, p_t) > %d]       = %.2f" % (BATCH * c, wt, log2(et)))
        out.append("  log2 P[Bin(%d, p_{z=0}) > %d]   = %.2f" % (BATCH * c, wf, log2(ef)))
        out.append("  log2 eps_pool per attempt        = %.2f" % log2(att))
        out.append(
            "  log2 eps_pool per sig (xB=%d)    = %.2f   (gate: < %d)"
            % (B, log2(sig_eps), TARGET_LOG2)
        )
        out.append(
            "  log2 (2^%d queries * 2 eps_att / (1/2)) = %.2f   "
            "(joint pointwise factor - 1 over Q_s)"
            % (QS_LOG2, QS_LOG2 + 2 + log2(att))
        )
        out.append(
            "  expected stream consumption     = %.1f mini-batches, %.0f B "
            "(%.2f SHA3 %dB units / %.2f NGCC %dB units)"
            % (mean_batches, mean_stream_bytes,
               mean_stream_bytes / float(sha3_unit), sha3_unit,
               mean_stream_bytes / float(ngcc_unit), ngcc_unit)
        )
        if sig_eps >= TARGET_EPS:
            out.append("  FAIL: eps_sig >= 2^%d per signature" % TARGET_LOG2)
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
