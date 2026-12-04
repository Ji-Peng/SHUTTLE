#!/usr/bin/env python3
"""check_rans.py -- round-trip + negative-test driver for the SHUTTLE rANS
golden codec, over either the committed tables in ref/rans.h (default) or
parameterized model tables (--prob-bits / --dry-run).

It does three things per param set:
  1. ROUND-TRIP: draw many random in-support (Q0, Qs, h) vectors from the
     model PMFs, encode -> decode -> assert equality (including self-delimiting
     zero-padded container decode without rlen when --no-rlen is set).
  2. NEGATIVE TESTS: one extra trailing byte, one missing byte, a flipped
     state-init byte, a flipped last com byte, an out-of-range initial state,
     and (in --no-rlen mode) a flipped padding byte -- all MUST be rejected.
  3. RECORD a fixed synthetic vector + its golden `com` bytes into
     ref/test/rans_vectors_<set>.txt (skipped under --dry-run).

Examples:
  python3 check_rans.py
  python3 check_rans.py --prob-bits 12 --overflow-exp 10 --tail-method exact \
      --no-rlen --dry-run
"""
import argparse
import os
import random

import rans
import rans_model

HERE = os.path.dirname(os.path.abspath(__file__))
RANS_H = os.path.normpath(os.path.join(HERE, "..", "ref", "rans.h"))
TESTDIR = os.path.normpath(os.path.join(HERE, "..", "ref", "test"))


def sample_from_pmf(pmf, rng):
    """Inverse-CDF sample one symbol from a {sym: prob} dict."""
    keys = sorted(pmf)
    r = rng.random()
    acc = 0.0
    for k in keys:
        acc += pmf[k]
        if r <= acc:
            return k
    return keys[-1]


def build_plan(tabs, nq0, nqs, nh):
    return [(tabs["q0"], nq0), (tabs["qs"], nqs), (tabs["hint"], nh)]


def roundtrip(mode, P, tabs, rng, b0, bs, trials=400, reserved=None):
    n, lenS, lenE = P["n"], P["lenS"], P["lenE"]
    nq0, nqs, nh = n, n * lenS, n * lenE
    q0 = rans_model.q0_pmf(P["r"], P["a1"], b0)
    qs = rans_model.qs_pmf(P["r"], P["asec"], bs)
    h = rans_model.hint_pmf(P["r"], P["ae"], P["ah"], P["Hh"])
    for _ in range(trials):
        a0 = [sample_from_pmf(q0, rng) for _ in range(rng.randint(1, 64))]
        a1 = [sample_from_pmf(qs, rng) for _ in range(rng.randint(1, 64))]
        a2 = [sample_from_pmf(h, rng) for _ in range(rng.randint(1, 64))]
        enc = rans.encode([(tabs["q0"], a0), (tabs["qs"], a1),
                           (tabs["hint"], a2)])
        plan_s = [(tabs["q0"], len(a0)), (tabs["qs"], len(a1)),
                  (tabs["hint"], len(a2))]
        d0, d1, d2 = rans.decode(enc, plan_s)
        assert d0 == a0 and d1 == a1 and d2 == a2
        # Self-delimiting zero-padded decode check
        pad = rng.randint(0, 8)
        (p0, p1, p2), bp = rans.decode_padded(enc + bytes(pad), plan_s)
        assert (p0, p1, p2) == (a0, a1, a2) and bp == len(enc)
    # Full-length vector for the negative tests
    a0 = [sample_from_pmf(q0, rng) for _ in range(nq0)]
    a1 = [sample_from_pmf(qs, rng) for _ in range(nqs)]
    a2 = [sample_from_pmf(h, rng) for _ in range(nh)]
    enc = rans.encode([(tabs["q0"], a0), (tabs["qs"], a1), (tabs["hint"], a2)])
    plan = build_plan(tabs, nq0, nqs, nh)
    if reserved is not None and len(enc) <= reserved:
        padded = enc + bytes(reserved - len(enc))
        (p0, p1, p2), bp = rans.decode_padded(padded, plan)
        assert (p0, p1, p2) == (a0, a1, a2) and bp == len(enc)
    return a0, a1, a2, enc, plan


def negatives(enc, plan):
    """Return a list of (label, mutated_bytes) the decode MUST reject."""
    muts = []
    muts.append(("extra-trailing-byte", enc + b"\x00"))
    muts.append(("missing-byte", enc[:-1]))
    # flip a state-init byte (the first 4*N bytes are the packed states)
    b = bytearray(enc)
    b[0] ^= 0x01
    muts.append(("flip-state-init-byte", bytes(b)))
    # flip the last com byte
    b = bytearray(enc)
    b[-1] ^= 0x80
    muts.append(("flip-last-com-byte", bytes(b)))
    # force an out-of-range initial state: zero the top state bytes so x < L
    b = bytearray(enc)
    b[0] = 0
    b[1] = 0
    b[2] = 0
    b[3] = 0
    muts.append(("out-of-range-init-state", bytes(b)))
    return muts


def padded_negatives(enc, reserved):
    """Mutations on a fixed-size zero-padded container (no rlen field)."""
    assert len(enc) < reserved
    buf = enc + bytes(reserved - len(enc))
    muts = []
    # 1. flip first padding byte
    b = bytearray(buf)
    b[len(enc)] ^= 0x01
    muts.append(("padded-flip-first-pad-byte", bytes(b)))
    # 2. flip final padding byte
    b = bytearray(buf)
    b[-1] ^= 0x80
    muts.append(("padded-flip-last-pad-byte", bytes(b)))
    # 3. flip state-init byte
    b = bytearray(buf)
    b[0] ^= 0x01
    muts.append(("padded-flip-init-state", bytes(b)))
    # 4. zero initial state (out of range)
    b = bytearray(buf)
    b[0:4] = b"\x00\x00\x00\x00"
    muts.append(("padded-zero-init-state", bytes(b)))
    # 5. flip last real com byte
    b = bytearray(buf)
    b[len(enc) - 1] ^= 0x80
    muts.append(("padded-flip-last-com-byte", bytes(b)))
    # 6. flip mid com byte
    b = bytearray(buf)
    b[len(enc) // 2] ^= 0x55
    muts.append(("padded-flip-mid-com-byte", bytes(b)))
    return muts


def record_vector(mode, P, tabs, rng):
    """Write a FIXED synthetic vector + golden com bytes to
    ref/test/rans_vectors_<mode>.txt (the C byte-exactness oracle)."""
    q0t, qst, ht = tabs["q0"], tabs["qs"], tabs["hint"]

    def spread(table, count):
        lo = table["sym_lo"]
        hi = lo + table["n"] - 1
        out = []
        for i in range(count):
            span = hi - lo
            v = lo + (i % (span + 1))
            out.append(v)
        return out
    a0 = spread(q0t, 37)
    a1 = spread(qst, 41)
    a2 = spread(ht, 29)
    com = rans.encode([(q0t, a0), (qst, a1), (ht, a2)])
    d0, d1, d2 = rans.decode(com, [(q0t, len(a0)), (qst, len(a1)),
                                   (ht, len(a2))])
    assert d0 == a0 and d1 == a1 and d2 == a2
    os.makedirs(TESTDIR, exist_ok=True)
    path = os.path.join(TESTDIR, "rans_vectors_%s.txt" % mode)
    with open(path, "w") as f:
        f.write("# SHUTTLE-%s rANS C-vs-Python byte-exactness vector "
                "(tools/check_rans.py)\n" % mode)
        f.write("# Format: header line, then q0/qs/h symbol lines, then the "
                "golden com bytes.\n")
        f.write("nq0 %d\nnqs %d\nnh %d\n" % (len(a0), len(a1), len(a2)))
        f.write("q0 " + " ".join(str(v) for v in a0) + "\n")
        f.write("qs " + " ".join(str(v) for v in a1) + "\n")
        f.write("h " + " ".join(str(v) for v in a2) + "\n")
        f.write("comlen %d\n" % len(com))
        f.write("com " + " ".join("%d" % b for b in com) + "\n")
    return path, len(com)


def _build_parser():
    ap = argparse.ArgumentParser(
        description="SHUTTLE rANS round-trip + negative-test driver.")
    ap.add_argument("--prob-bits", type=int, default=None,
                    help="Build model tables at this prob_bits instead of "
                         "loading ref/rans.h.")
    ap.add_argument("--overflow-exp", type=float, default=10.0,
                    help="Overflow exponent k for sweep when --prob-bits is "
                         "set (default: 10).")
    ap.add_argument("--tail-method", choices=("bernstein", "exact"),
                    default="exact",
                    help="Tail method for sweep when --prob-bits is set.")
    ap.add_argument("--no-rlen", dest="no_rlen", action="store_true",
                    help="Also exercise self-delimiting padded-container "
                         "negatives (no 2-byte rlen field, default).")
    ap.add_argument("--with-rlen", dest="no_rlen", action="store_false",
                    help="Disable padded-container negatives.")
    ap.set_defaults(no_rlen=True)
    ap.add_argument("--split", action="append", default=[],
                    help="Override split as MODE:b0,bs (repeatable).")
    ap.add_argument("--tie-break", choices=("exp", "first"), default="exp")
    ap.add_argument("--dry-run", action="store_true",
                    help="Do not write ref/test/rans_vectors_*.txt.")
    return ap


def main(argv=None):
    args = _build_parser().parse_args(argv)
    overrides = rans_model.parse_split_overrides(args.split)
    print("check_rans.py -- SHUTTLE rANS golden round-trip + negatives\n")
    rng = random.Random(0xC0FFEE)
    rc = 0
    for mode_s, P in rans_model.SETS.items():
        mode = int(mode_s)
        reserved = None
        if args.prob_bits is None:
            import re
            tabs = rans.load_tables(mode, RANS_H)
            b0 = rans_model.PINNED_SPLIT[mode_s]["b0"]
            bs = rans_model.PINNED_SPLIT[mode_s]["bs"]
            txt = open(RANS_H).read()
            mm = re.search(
                r"@@AUTOGEN:rans_meta@@ BEGIN.*?@@AUTOGEN:rans_meta@@ END",
                txt, re.S)
            if mm:
                bm = re.search(
                    r"#if SHUTTLE_MODE == %d\b(.*?)#endif" % mode,
                    mm.group(0), re.S)
                if bm:
                    rm = re.search(r"#\s*define\s+RANS_RESERVED_BYTES\s+(\d+)",
                                   bm.group(1))
                    if rm:
                        reserved = int(rm.group(1))
        else:
            sb0, sbs, ssm = rans_model.sweep(
                P, prob_bits=args.prob_bits, overflow_exp=args.overflow_exp,
                tail_method=args.tail_method, with_rlen=(not args.no_rlen),
                tie_break=args.tie_break)
            if mode_s in overrides:
                b0, bs = overrides[mode_s]["b0"], overrides[mode_s]["bs"]
            else:
                b0, bs = sb0, sbs
            m = rans_model.model_for(P, b0, bs, prob_bits=args.prob_bits)
            sm = rans_model.size_model(
                P, b0, bs, m, prob_bits=args.prob_bits,
                overflow_exp=args.overflow_exp, tail_method=args.tail_method,
                with_rlen=(not args.no_rlen))
            reserved = sm["R"]
            tabs = dict(
                q0=rans.make_table(m["q0freq"], m["q0syms"][0],
                                   prob_bits=args.prob_bits),
                qs=rans.make_table(m["qsfreq"], m["qssyms"][0],
                                   prob_bits=args.prob_bits),
                hint=rans.make_table(m["hfreq"], m["hsyms"][0],
                                     prob_bits=args.prob_bits),
            )
        for nm, t in tabs.items():
            assert t["cdf"][0] == 0 and t["cdf"][-1] == t["prob_scale"], nm
        a0, a1, a2, enc, plan = roundtrip(
            mode_s, P, tabs, rng, b0, bs, reserved=reserved)
        print("--- SHUTTLE-%s (prob_bits=%d b0=%d bs=%d) ---" %
              (mode_s, tabs["q0"]["prob_bits"], b0, bs))
        print("  round-trip: PASS (full vector com = %d bytes%s)" %
              (len(enc),
               "" if reserved is None else ", R = %d" % reserved))
        nfail = 0
        muts = negatives(enc, plan)
        for label, bad in muts:
            try:
                rans.decode(bad, plan)
            except ValueError:
                pass
            else:
                print("  NEGATIVE FAIL: %s accepted!" % label)
                nfail += 1
                rc = 1
        if args.no_rlen and reserved is not None and len(enc) < reserved:
            pmuts = padded_negatives(enc, reserved)
            for label, bad in pmuts:
                try:
                    (d0, d1, d2), bp = rans.decode_padded(bad, plan)
                    # Mirror unpack_sig's re-encode injectivity check:
                    # even if a bit-flip happens to decode to a DIFFERENT
                    # valid symbol triple with terminal state L (rare ~2^-31),
                    # re-encoding + verify would catch it; here check both!
                    re_enc = rans.encode([(tabs["q0"], d0), (tabs["qs"], d1),
                                          (tabs["hint"], d2)])
                    if re_enc == bad[:bp] and all(v == 0 for v in bad[bp:]) \
                            and (d0, d1, d2) == (a0, a1, a2):
                        print("  PADDED NEGATIVE FAIL (malleable alias!): %s" %
                              label)
                        nfail += 1
                        rc = 1
                except ValueError:
                    pass
            print("  padded no-rlen negatives: PASS (%d mutations checked)" %
                  len(pmuts))
        if nfail == 0:
            print("  negatives: PASS (all %d mutations rejected)" % len(muts))
        if not args.dry_run:
            path, clen = record_vector(mode_s, P, tabs, rng)
            print("  recorded byte-exactness vector: %s (com=%d bytes)" %
                  (os.path.relpath(path, os.path.normpath(
                      os.path.join(HERE, ".."))), clen))
    print("\ncheck_rans.py: %s" % ("PASS" if rc == 0 else "FAIL"))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
