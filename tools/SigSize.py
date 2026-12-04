#!/usr/bin/env python3
"""SigSize.py -- rANS reservation + signature-size model for SHUTTLE.

Emits, per param set, into @@AUTOGEN:rans_meta@@ of ref/rans.h:
  * RANS_B0, RANS_BS  -- the low-bit split widths (size-optimization sweep)
  * RANS_RESERVED_BYTES -- the per-stream overflow reserve

Supports both:
  1. Legacy defaults (no args): prob_bits=10, 2^-35 Bernstein bound, 2-byte
     rlen header -- byte-identical to the committed 10-bit ref/rans.h.
  2. Parameterized b3 mode, e.g.:
       python3 SigSize.py --prob-bits 12 --overflow-exp 10 \
                          --tail-method exact --no-rlen --dry-run
     Computes the exact per-attempt overflow quantile via Fourier-domain
     convolution of the per-coefficient code-length distributions (Gil-Pelaez
     inversion, cross-checked against Lugannani-Rice saddlepoint) and sweeps
     (b0, bs) per mode.
"""
import argparse
import math
import os
import re

import autogen
import rans_model

PROB_BITS = rans_model.PROB_BITS
PROB_SCALE = rans_model.PROB_SCALE
RANS_N = rans_model.RANS_N
FLUSH = rans_model.RANS_FLUSH_BYTES

# Phi^{-1}(1 - 2^-35): legacy CLT quantile for a 2^-35 per-stream overflow.
PHI_INV = 6.86


def parse_tables(path):
    """Read the FREQ arrays out of the generated @@AUTOGEN:rans_tables@@
    region (single source of truth)."""
    txt = autogen.read_region(path, "rans_tables")
    out = {}
    for sec in rans_model.SETS:
        m = re.search(r"#if SHUTTLE_MODE == %s\b(.*?)#endif" % sec, txt, re.S)
        blk = m.group(1)

        def get(name):
            fr = [int(x) for x in
                  re.search(r"%s_FREQ\[\d+\] = \{([^}]*)\}" % name,
                            blk).group(1).split(",") if x.strip()]
            lo = int(re.search(r"%s_LO\s+\((-?\d+)\)" % name, blk).group(1))
            return fr, lo
        zf, zlo = get("RANS_Q0")
        sf, slo = get("RANS_QS")
        hf, hlo = get("RANS_HINT")
        out[sec] = dict(zf=zf, zlo=zlo, sf=sf, slo=slo, hf=hf, hlo=hlo)
    return out


def bernstein_delta(V, p=2.0 ** -35, ell_max=PROB_BITS):
    return rans_model.bernstein_delta(V, p=p, ell_max=ell_max)


def model_for(P, b0, bs, prob_bits=PROB_BITS):
    return rans_model.model_for(P, b0, bs, prob_bits=prob_bits)


def size_model(P, b0, bs, m, prob_bits=PROB_BITS, overflow_exp=35.0,
               tail_method="bernstein", with_rlen=True,
               include_renorm_drift=False):
    return rans_model.size_model(
        P, b0, bs, m, prob_bits=prob_bits, overflow_exp=overflow_exp,
        tail_method=tail_method, with_rlen=with_rlen,
        include_renorm_drift=include_renorm_drift)


def sweep(P, prob_bits=PROB_BITS, overflow_exp=35.0,
          tail_method="bernstein", with_rlen=True,
          include_renorm_drift=False, tie_break="exp"):
    b0, bs, sm = rans_model.sweep(
        P, prob_bits=prob_bits, overflow_exp=overflow_exp,
        tail_method=tail_method, with_rlen=with_rlen,
        include_renorm_drift=include_renorm_drift, tie_break=tie_break)
    return (b0, bs, sm["sig"])


LEGACY_BODY_HEAD = (
    "/* Per-set rANS low-bit split widths + overflow reserve "
    "(tools/SigSize.py).\n"
    " * RANS_RESERVED_BYTES sized for a 2^-35 per-stream overflow over the "
    "TRUE\n"
    " * emission PMFs (Phi^{-1}(1-2^-35)~6.86); RANS_B0/RANS_BS are the "
    "size-sweep\n"
    " * optimum.  Symbol costs come from the quantized rANS tables.\n"
    "%s"
    " */\n")


def _build_parser():
    ap = argparse.ArgumentParser(
        description="SHUTTLE rANS overflow reserve and CRYPTO_BYTES model.")
    ap.add_argument("--prob-bits", type=int, default=rans_model.PROB_BITS,
                    help="Frequency quantization precision in bits (default: 12).")
    ap.add_argument("--overflow-exp", type=float,
                    default=rans_model.DEFAULT_OVERFLOW_EXP,
                    help="Target overflow exponent k for p=2^-k (default: 10).")
    ap.add_argument("--tail-method", choices=("bernstein", "exact"),
                    default=rans_model.DEFAULT_TAIL_METHOD,
                    help="Tail sizing method: 'exact' (Fourier convolution, "
                         "default) or 'bernstein'.")
    rlen_grp = ap.add_mutually_exclusive_group()
    rlen_grp.add_argument("--with-rlen", dest="with_rlen", action="store_true",
                          help="Include 2-byte rlen field.")
    rlen_grp.add_argument("--no-rlen", dest="with_rlen", action="store_false",
                          help="Omit 2-byte rlen field (self-delimiting rANS, "
                               "default).")
    ap.set_defaults(with_rlen=rans_model.DEFAULT_WITH_RLEN)
    ap.add_argument("--include-renorm-drift", action="store_true",
                    help="Add worst-case deterministic renorm drift "
                         "T*log2(1+M/L) bits when sizing R.")
    ap.add_argument("--split", action="append", default=[],
                    help="Override split for a mode as MODE:b0,bs (repeatable).")
    ap.add_argument("--tie-break", choices=("exp", "first"), default="exp",
                    help="Sweep tie-break on equal CRYPTO_BYTES: 'exp' (smaller "
                         "expected size / lower tail prob, default) or 'first'.")
    ap.add_argument("--dry-run", action="store_true",
                    help="Print sizing report without patching ref/rans.h or "
                         "tools/log/sigsize.txt.")
    ap.add_argument("--skip-table-check", action="store_true",
                    help="Skip cross-checking against committed ref/rans.h "
                         "tables (implied by --dry-run).")
    return ap


def _is_legacy(args):
    return (args.prob_bits == 10
            and abs(args.overflow_exp - 35.0) < 1e-12
            and args.tail_method == "bernstein"
            and args.with_rlen
            and not args.include_renorm_drift
            and not args.split)


def main(argv=None):
    args = _build_parser().parse_args(argv)
    legacy = _is_legacy(args)
    overrides = rans_model.parse_split_overrides(args.split)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.normpath(os.path.join(here, "..", "ref", "rans.h"))
    check_tables = (not args.dry_run) and (not args.skip_table_check)
    tabs = parse_tables(path) if check_tables else None

    exp_str = ("%d" % int(args.overflow_exp)
               if args.overflow_exp == int(args.overflow_exp)
               else "%.2f" % args.overflow_exp)
    rlen_str = "with 2B rlen" if args.with_rlen else "no rlen (self-delimiting)"
    print("SigSize.py -- SHUTTLE rANS reservation (prob_bits=%d, 2^-%s %s, "
          "%s, true PMFs)\n" % (args.prob_bits, exp_str, args.tail_method,
                                rlen_str))

    log = []
    log.append("SigSize.py -- SHUTTLE rANS reserve + sig-size model "
               "(reproducible)")
    log.append("")
    if legacy:
        log.append("Reserve R sized for 2^-35 per-stream overflow "
                   "(Phi^{-1}(1-2^-35)~6.86,")
        log.append("Bernstein p=2^-35).  Sizes are APPROXIMATE (theoretical "
                   "PMFs); re-validated empirically")
        log.append("against empirical Sign output and re-pinned.")
    else:
        log.append("Config: prob_bits=%d (M=%d), target p=2^-%s, "
                   "tail_method=%s, %s, include_renorm_drift=%s, tie_break=%s" %
                   (args.prob_bits, 1 << args.prob_bits, exp_str,
                    args.tail_method, rlen_str, args.include_renorm_drift,
                    args.tie_break))
    log.append("")

    blocks = []
    summary = []
    for sec, P in rans_model.SETS.items():
        sb0, sbs, ssig = sweep(
            P, prob_bits=args.prob_bits, overflow_exp=args.overflow_exp,
            tail_method=args.tail_method, with_rlen=args.with_rlen,
            include_renorm_drift=args.include_renorm_drift,
            tie_break=args.tie_break)
        if sec in overrides:
            b0 = overrides[sec]["b0"]
            bs = overrides[sec]["bs"]
        elif legacy:
            b0 = rans_model.LEGACY_PINNED_SPLIT[sec]["b0"]
            bs = rans_model.LEGACY_PINNED_SPLIT[sec]["bs"]
            assert (sb0, sbs) == (b0, bs), (
                "SHUTTLE-%s sweep optimum (b0=%d,bs=%d) != LEGACY_PINNED_SPLIT "
                "(b0=%d,bs=%d)" % (sec, sb0, sbs, b0, bs))
        else:
            b0, bs = sb0, sbs
            if (args.prob_bits == rans_model.PROB_BITS
                    and abs(args.overflow_exp - rans_model.DEFAULT_OVERFLOW_EXP) < 1e-12
                    and args.tail_method == rans_model.DEFAULT_TAIL_METHOD
                    and args.with_rlen == rans_model.DEFAULT_WITH_RLEN
                    and not args.include_renorm_drift
                    and args.tie_break == "exp"):
                assert (b0, bs) == (rans_model.PINNED_SPLIT[sec]["b0"],
                                    rans_model.PINNED_SPLIT[sec]["bs"]), (
                    "SHUTTLE-%s sweep (%d,%d) != PINNED_SPLIT (%d,%d)" %
                    (sec, b0, bs, rans_model.PINNED_SPLIT[sec]["b0"],
                     rans_model.PINNED_SPLIT[sec]["bs"]))

        m = model_for(P, b0, bs, prob_bits=args.prob_bits)
        assert m is not None, "invalid split (%d,%d) for SHUTTLE-%s" % (
            b0, bs, sec)
        if check_tables:
            T = tabs[sec]
            assert m["q0syms"][0] == T["zlo"] and m["q0freq"] == T["zf"], sec
            assert m["qssyms"][0] == T["slo"] and m["qsfreq"] == T["sf"], sec
            assert m["hsyms"][0] == T["hlo"] and m["hfreq"] == T["hf"], sec

        sm = size_model(
            P, b0, bs, m, prob_bits=args.prob_bits,
            overflow_exp=args.overflow_exp, tail_method=args.tail_method,
            with_rlen=args.with_rlen,
            include_renorm_drift=args.include_renorm_drift)
        tgt = P["target"]
        nb = P["n"] * (1 + P["lenS"] + P["lenE"])

        # Coding-support injectivity check (matches _Static_assert in rans.h).
        assert len(m["q0syms"]) * (1 << b0) < P["q"], (sec, "Q0 support")
        assert len(m["qssyms"]) * (1 << bs) < P["q"], (sec, "Qs support")

        print("--- SHUTTLE-%s (b0=%d bs=%d)%s ---" %
              (sec, b0, bs,
               "" if (b0, bs) == (sb0, sbs)
               else " [override; sweep=(%d,%d)]" % (sb0, sbs)))
        if args.tail_method == "exact":
            p_log2 = math.log2(sm["tail_p"]) if sm["tail_p"] > 0 else -999.0
            sp_log2 = (math.log2(sm["tail_p_saddle"])
                       if sm["tail_p_saddle"] and sm["tail_p_saddle"] > 0
                       else -999.0)
            print("  n_b=%d  mu_b=%.2fB sigma_b=%.3fB  q_exact=%.2fb (%.2fB+8)"
                  "  drift=%.2fb -> R=%d (w/drift=%d)" %
                  (nb, sm["mu_b"], sm["sigma_b"], sm["q_bits"],
                   sm["q_bits"] / 8.0, sm["drift_bits"], sm["R"],
                   sm["R_with_drift"]))
            print("  exact tail at R: Pr[sum ell > (R-8)*8] = %.5e (2^%.2f) "
                  "[saddlepoint %.5e (2^%.2f)]" %
                  (sm["tail_p"], p_log2, sm["tail_p_saddle"], sp_log2))
            print("  cseed=%dB  rlen=%dB  R=%dB  Rlow=%dB -> CRYPTO_BYTES=%dB "
                  "(w/drift=%dB, expected=%.1fB, entropy floor=%.1fB)" %
                  (sm["cseed"], sm["rlen_bytes"], sm["R"], sm["Rlow"],
                   sm["sig"], sm["sig_with_drift"], sm["exp_sig"],
                   sm["ent_floor"]))
            print("  alphabets: |Q0|=%d [%d,%d] (span %d<%d), "
                  "|Qs|=%d [%d,%d] (span %d<%d), |H|=%d" %
                  (len(m["q0syms"]), m["q0syms"][0], m["q0syms"][-1],
                   len(m["q0syms"]) << b0, P["q"],
                   len(m["qssyms"]), m["qssyms"][0], m["qssyms"][-1],
                   len(m["qssyms"]) << bs, P["q"],
                   len(m["hsyms"])))
        else:
            p_log2 = math.log2(sm["tail_p"]) if sm["tail_p"] > 0 else -999.0
            print("  n_b=%d  mu_b=%.1fB sigma_b=%.2fB  Delta_CLT=%.1f "
                  "Delta_Bern=%.1f -> R=%d" %
                  (nb, sm["mu_b"], sm["sigma_b"], sm["d_clt"], sm["d_bern"],
                   sm["R"]))
            print("  overflow at R: Pr[len > R] <= 2^%.1f" % p_log2)
            print("  Rlow=%dB  est sig=%dB (target %d, delta %+d)" %
                  (sm["Rlow"], sm["sig"], tgt, sm["sig"] - tgt))
            print("  [expected sig ~%.0fB (mu_b); entropy floor ~%.0fB; both "
                  "exceed the target -> targets are aspirational]" %
                  (sm["exp_sig"], sm["ent_floor"]))

        log.append("=== SHUTTLE-%s (b0=%d bs=%d) ===" % (sec, b0, bs))
        if legacy:
            log.append("  sweep optimum == PINNED_SPLIT (b0=%d,bs=%d): OK" %
                       (b0, bs))
            log.append("  mu_b=%.2fB sigma_b=%.3fB Delta_CLT=%.2f "
                       "Delta_Bern=%.2f -> R=%d" %
                       (sm["mu_b"], sm["sigma_b"], sm["d_clt"], sm["d_bern"],
                        sm["R"]))
            log.append("  Pr[com_len > R] <= 2^%.1f  (target 2^-35)" %
                       math.log2(sm["tail_p"]))
            log.append("  Rlow=%dB  realized sig=%dB (target %d, delta %+d)" %
                       (sm["Rlow"], sm["sig"], tgt, sm["sig"] - tgt))
            log.append("  expected sig ~%.0fB (mu_b), entropy floor ~%.0fB; "
                       "floor alone exceeds target by %.0fB" %
                       (sm["exp_sig"], sm["ent_floor"], sm["ent_floor"] - tgt))
        else:
            log.append("  mu_b=%.2fB sigma_b=%.3fB q_exact=%.3fb drift=%.3fb "
                       "-> R=%d (w/drift=%d)" %
                       (sm["mu_b"], sm["sigma_b"], sm["q_bits"],
                        sm["drift_bits"], sm["R"], sm["R_with_drift"]))
            log.append("  Pr[sum ell > (R-8)*8] = %.6e (2^%.2f, target 2^-%s)" %
                       (sm["tail_p"], math.log2(sm["tail_p"]), exp_str))
            log.append("  cseed=%dB rlen=%dB R=%dB Rlow=%dB -> CRYPTO_BYTES=%dB" %
                       (sm["cseed"], sm["rlen_bytes"], sm["R"], sm["Rlow"],
                        sm["sig"]))
        log.append("")

        if legacy:
            summary.append(" *   SHUTTLE-%s: b0=%d bs=%d R=%d (mu_b=%.0f, "
                           "sigma_b=%.1f); est sig=%dB (target %d, %+d)" %
                           (sec, b0, bs, sm["R"], sm["mu_b"], sm["sigma_b"],
                            sm["sig"], tgt, sm["sig"] - tgt))
        else:
            summary.append(" *   SHUTTLE-%s: b0=%d bs=%d R=%d (mu_b=%.1f, "
                           "sigma_b=%.2f, p=2^%.2f); CRYPTO_BYTES=%dB" %
                           (sec, b0, bs, sm["R"], sm["mu_b"], sm["sigma_b"],
                            math.log2(sm["tail_p"]), sm["sig"]))
        blocks.append("#if SHUTTLE_MODE == %s\n"
                      "#define RANS_B0 %d\n"
                      "#define RANS_BS %d\n"
                      "#define RANS_RESERVED_BYTES %d\n"
                      "#endif" % (sec, b0, bs, sm["R"]))

    if legacy:
        body = (LEGACY_BODY_HEAD % ("\n".join(summary) + "\n")
                + "\n".join(blocks))
    else:
        head = (
            "/* Per-set rANS low-bit split widths + overflow reserve "
            "(tools/SigSize.py).\n"
            " * prob_bits=%d (M=%d); RANS_RESERVED_BYTES sized for 2^-%s "
            "per-attempt\n"
            " * overflow (%s tail, %s).\n"
            "%s"
            " */\n" % (args.prob_bits, 1 << args.prob_bits, exp_str,
                       args.tail_method, rlen_str, "\n".join(summary) + "\n"))
        body = head + "\n".join(blocks)

    if args.dry_run:
        print("\n[dry-run] Generated @@AUTOGEN:rans_meta@@ (not written):\n")
        print(body)
        return 0

    autogen.patch_region(path, "rans_meta", body)
    logdir = os.path.join(here, "log")
    os.makedirs(logdir, exist_ok=True)
    with open(os.path.join(logdir, "sigsize.txt"), "w") as f:
        f.write("\n".join(log) + "\n")
    print("\nPatched @@AUTOGEN:rans_meta@@ in %s" % path)
    if legacy:
        print("  NOTE: sizes are approximate (theoretical PMFs); the entropy "
              "floor exceeds")
        print("  the spec targets -> targets flagged aspirational "
              "(re-validated empirically).")
    print("  audit log: tools/log/sigsize.txt")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
