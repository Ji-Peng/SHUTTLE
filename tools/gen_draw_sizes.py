#!/usr/bin/env python3
"""gen_draw_sizes.py -- derive ExpandA UNIFORM_DRAW and SampleC SAMPLEC_DRAW.

Computes the exact per-lane mean byte need from SHUTTLE's primary parameters
(N, Q, ELL, EM, TAU, DQ_BITS, BQ, DN_BITS, BN) and prints reproducible
squeeze-block constants for both XOF backends:

  - NGCC_MODE: XOF_SQUEEZE_GRANULARITY_BYTES = 128 (4 x 32-byte SM3 DRBG)
  - SHA3_MODE: XOF_SQUEEZE_GRANULARITY_BYTES = 168 (SHAKE128_RATE)

Sizing rules (exact integer arithmetic mirrored by ref/polyvec.h and
tools/pyref/xof_ref.py):

  UNIFORM_DRAW:
      lane_coeffs = EM * N * (1 + ELL) / 16
      mean_bytes  = lane_coeffs * BQ * (2^DQ_BITS / Q)
      raw         = ceil(1.2 * mean_bytes)
                  = ceil(6 * lane_coeffs * BQ * 2^DQ_BITS / (5 * Q))
      UNIFORM_DRAW = ceil_to(raw, granularity)

  SAMPLEC_DRAW:
      raw          = ceil(1.25 * TAU * BN)
                   = ceil(5 * TAU * BN / 4)
      SAMPLEC_DRAW = ceil_to(raw, granularity)          (NGCC_MODE)
      SAMPLEC_DRAW = SHAKE256_RATE = 136               (SHA3_MODE)
      (Note: ceil(1.25 * exact_mean_bytes) rounds identically for all modes.
      Under SHA3_MODE the SHAKE squeeze is one continuous stream, so the draw
      size never changes the bytes; one SHAKE256 block per draw computes no
      block the Fisher-Yates loop does not read.)

Also reports exact Binomial (ExpandA) and dynamic-programming (SampleC)
shortfall probabilities so the safety margin of the first squeeze is verified.
"""

import math
import os
import re
import sys

XOF_STREAMS = 16
GRANULARITIES = {
    "NGCC": 128,
    "SHA3": 168,
}
SHAKE256_RATE = 136

# Primary parameters verbatim from ref/params.h (cross-checked below).
SETS = {
    128: dict(N=256, Q=15361, ELL=3, EM=3, TAU=42),
    256: dict(N=512, Q=61441, ELL=3, EM=2, TAU=58),
    512: dict(N=1024, Q=59393, ELL=3, EM=2, TAU=115),
}


def ceil_to(n, gran):
    return ((n + gran - 1) // gran) * gran


def uniform_shortfall_prob(lane_coeffs, num_cands, p):
    """Exact P(Binomial(num_cands, p) < lane_coeffs)."""
    if num_cands < lane_coeffs:
        return 1.0
    log_p = math.log(p)
    log_1mp = math.log(1.0 - p)
    total = 0.0
    for k in range(lane_coeffs):
        log_term = (
            math.lgamma(num_cands + 1)
            - math.lgamma(k + 1)
            - math.lgamma(num_cands - k + 1)
            + k * log_p
            + (num_cands - k) * log_1mp
        )
        total += math.exp(log_term)
    return total


def samplec_shortfall_prob(n, tau, dn_bits, num_cands):
    """Exact P(sum_{i=n-tau}^{n-1} Geometric((i+1)/2^dn_bits) > num_cands).

    Tracks the overflow tail probability directly to avoid float64
    cancellation near 1.0.
    """
    dp = [0.0] * (num_cands + 1)
    dp[0] = 1.0
    tail = 0.0
    denom = float(1 << dn_bits)
    for i in range(n - tau, n):
        p = (i + 1) / denom
        q = 1.0 - p
        new_dp = [0.0] * (num_cands + 1)
        # Probability of transitioning past num_cands from each prefix state:
        # from state s <= num_cands, Geometric(p) exceeds (num_cands - s)
        # with probability q^(num_cands - s).
        new_tail = tail
        for s in range(num_cands + 1):
            if dp[s] != 0.0:
                new_tail += dp[s] * (q ** (num_cands - s))
        for k in range(1, num_cands + 1):
            new_dp[k] = p * dp[k - 1] + q * new_dp[k - 1]
        dp = new_dp
        tail = new_tail
    return tail


def verify_against_params_h():
    """Cross-check SETS against ref/params.h so constants cannot drift."""
    params_path = os.path.normpath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ref", "params.h")
    )
    if not os.path.isfile(params_path):
        return
    with open(params_path, encoding="utf-8") as f:
        text = f.read()
    for mode, p in SETS.items():
        m = re.search(
            rf"#(?:if|elif)\s+SHUTTLE_MODE\s*==\s*{mode}\b(.*?)(?=#elif\s+SHUTTLE_MODE|#else|#endif)",
            text,
            re.DOTALL,
        )
        if not m:
            raise SystemExit(f"gen_draw_sizes: SHUTTLE_MODE == {mode} block not found in params.h")
        block = m.group(1)
        for key in ("N", "Q", "ELL", "EM", "TAU"):
            km = re.search(rf"#\s*define\s+{key}\s+(\d+)\b", block)
            if not km:
                raise SystemExit(f"gen_draw_sizes: {key} not found for mode {mode} in params.h")
            val = int(km.group(1))
            if val != p[key]:
                raise SystemExit(
                    f"gen_draw_sizes: mode {mode} {key} mismatch: script={p[key]} params.h={val}"
                )


def derive_mode(mode, p):
    n, q, ell, em, tau = p["N"], p["Q"], p["ELL"], p["EM"], p["TAU"]
    dq_bits = math.ceil(math.log2(q))
    bq = math.ceil(dq_bits / 8)
    dn_bits = math.ceil(math.log2(n))
    bn = math.ceil(dn_bits / 8)

    assert (em * n * (1 + ell)) % XOF_STREAMS == 0
    lane_coeffs = em * n * (1 + ell) // XOF_STREAMS
    cand_space = 1 << dq_bits
    p_acc = q / cand_space

    # ExpandA: 1.2x exact mean lane byte need.
    mean_u_cands = lane_coeffs / p_acc
    mean_u_bytes = mean_u_cands * bq
    old_u_raw = lane_coeffs * bq * 2
    new_u_raw = (6 * lane_coeffs * bq * cand_space + 5 * q - 1) // (5 * q)

    # SampleC: 1.25 * TAU * BN (and exact mean check).
    mean_c_cands = sum((1 << dn_bits) / (i + 1) for i in range(n - tau, n))
    mean_c_bytes = mean_c_cands * bn
    old_c_raw = tau * bn * 2
    new_c_raw = (5 * tau * bn + 3) // 4
    new_c_mean_raw = math.ceil(1.25 * mean_c_bytes)

    res = dict(
        mode=mode,
        N=n,
        Q=q,
        ELL=ell,
        EM=em,
        TAU=tau,
        DQ_BITS=dq_bits,
        BQ=bq,
        DN_BITS=dn_bits,
        BN=bn,
        lane_coeffs=lane_coeffs,
        p_acc=p_acc,
        mean_u_bytes=mean_u_bytes,
        old_u_raw=old_u_raw,
        new_u_raw=new_u_raw,
        mean_c_bytes=mean_c_bytes,
        old_c_raw=old_c_raw,
        new_c_raw=new_c_raw,
        uniform={},
        samplec={},
    )
    for xof, gran in GRANULARITIES.items():
        u_old = ceil_to(old_u_raw, gran)
        u_new = ceil_to(new_u_raw, gran)
        u_p1 = uniform_shortfall_prob(lane_coeffs, u_new // bq, p_acc)
        u_p16 = -math.expm1(XOF_STREAMS * math.log1p(-u_p1))
        res["uniform"][xof] = dict(old=u_old, new=u_new, p1=u_p1, p16=u_p16)

        c_old = ceil_to(old_c_raw, gran)
        c_new = ceil_to(new_c_raw, gran)
        c_new_from_mean = ceil_to(new_c_mean_raw, gran)
        assert c_new == c_new_from_mean, (
            f"SampleC mismatch for mode {mode} {xof}: {c_new} != {c_new_from_mean}"
        )
        if xof == "SHA3":
            c_new = SHAKE256_RATE
        c_p = samplec_shortfall_prob(n, tau, dn_bits, c_new // bn)
        res["samplec"][xof] = dict(old=c_old, new=c_new, p=c_p)
    return res


def main():
    verify_against_params_h()
    rows = [derive_mode(m, SETS[m]) for m in (128, 256, 512)]

    print("=== ExpandA (UNIFORM_DRAW): 1.2x exact mean lane byte need ===")
    for r in rows:
        print(
            f"SHUTTLE-{r['mode']}: n={r['N']} q={r['Q']} DQ={r['DQ_BITS']} BQ={r['BQ']} "
            f"lane_coeffs={r['lane_coeffs']} p_acc={r['p_acc']:.6f} "
            f"mean_bytes={r['mean_u_bytes']:.2f} raw_1.2x={r['new_u_raw']}"
        )
        for xof in ("NGCC", "SHA3"):
            u = r["uniform"][xof]
            print(
                f"  {xof} (gran={GRANULARITIES[xof]}): "
                f"UNIFORM_DRAW {u['old']} -> {u['new']} "
                f"({u['new']/r['mean_u_bytes']:.3f}x mean, "
                f"P_shortfall_1lane={u['p1']:.2e}, P_any16={u['p16']:.2e})"
            )

    print()
    print("=== SampleC (SAMPLEC_DRAW): 1.25 * TAU * BN ===")
    for r in rows:
        print(
            f"SHUTTLE-{r['mode']}: n={r['N']} TAU={r['TAU']} DN={r['DN_BITS']} BN={r['BN']} "
            f"mean_bytes={r['mean_c_bytes']:.2f} raw_1.25x={r['new_c_raw']}"
        )
        for xof in ("NGCC", "SHA3"):
            c = r["samplec"][xof]
            print(
                f"  {xof} (gran={GRANULARITIES[xof]}): "
                f"SAMPLEC_DRAW {c['old']} -> {c['new']} "
                f"(P_shortfall={c['p']:.2e})"
            )

    print()
    print("=== C macro verification table ===")
    for xof in ("NGCC", "SHA3"):
        u_vals = "/".join(str(r["uniform"][xof]["new"]) for r in rows)
        c_vals = "/".join(str(r["samplec"][xof]["new"]) for r in rows)
        print(f"  {xof:4s}: UNIFORM_DRAW = {u_vals}   SAMPLEC_DRAW = {c_vals}")


if __name__ == "__main__":
    sys.exit(main())
