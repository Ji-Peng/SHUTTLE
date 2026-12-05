#!/usr/bin/env python3
"""gen_rans_tables.py -- emit the THREE rANS frequency tables per SHUTTLE set
into @@AUTOGEN:rans_tables@@ of ref/rans.h and the compile-time static const
packed encoder/decoder tables into @@AUTOGEN:rans_esym@@ and
@@AUTOGEN:rans_dsym@@ of ref/rans.c.

Three tables per set (each FREQ sums to M = 2^prob_bits):
  * RANS_Q0   : retained quotient Q0 = floor(z0 / 2^b0), z0 = round(y/alpha_1)
  * RANS_QS   : retained quotient Qs = floor(z_s / 2^bs), z_s = round(y/alpha_s)
  * RANS_HINT : the whole hint h in [0, H_h) (no split), bucket-crossing law

Quantization (deterministic): f(s) = max(1, round(PMF(s)*M)); the single
largest-`raw` bucket (lowest index on a tie) is adjusted so each table sums
to exactly M.  Per slot we also emit the Granlund-Montgomery
multiply-by-reciprocal (RCP/RSH/BIAS) for the division-free encoder and an
M-entry val->slot SLOT lookup for the O(1) decoder; verify_sym checks
RCP == plain divide over the encoder's x range.

Mandatory canonicity gate: because sigDecode relies on the rANS table
properties for container canonicity without a runtime re-encode check,
regenerating the tables (any non-`--dry-run` invocation) runs
`make -C ref check-rans-canon` and fails on error.  `ref/Makefile`'s
`tables` and `check-consts` targets set `RANS_CANON_DEFERRED=1` while
running `SigSize.py` immediately afterward, then run `check-rans-canon`
on the final `ref/rans.{h,c}`.

Examples:
  # Legacy 10-bit (byte-identical to committed ref/rans.{h,c}):
  python3 gen_rans_tables.py

  # 12-bit + exact-tail 2^-10 + no-rlen (dry-run + print frequency tables):
  python3 gen_rans_tables.py --prob-bits 12 --overflow-exp 10 \
      --tail-method exact --no-rlen --dry-run --print-tables
"""
import argparse
import os
import random
import subprocess
import sys

import autogen
import rans_model

PROB_BITS = rans_model.PROB_BITS
PROB_SCALE = rans_model.PROB_SCALE
RANS_L = rans_model.RANS_L       # encoder lower bound 2^23 (matches rans.h)


# ---- Granlund-Montgomery reciprocal for the encoder's x/freq -------------
# The encoder replaces  x_new = (x // freq) << PB + x % freq + start  with
#   q = (x*RCP >> 32) >> RSH ;  x_new = x + BIAS + q*(PSCALE - freq).
# With shift = ceil(log2 freq), RCP = ceil(2^(shift+31)/freq), RSH = shift-1,
# q == floor(x/freq) EXACTLY for all x in [0, 2^31).  The encoder's x is
# always < x_max = (RANS_L>>PB<<8)*freq <= 2^31 (for PB <= 15 and freq <= M),
# so the byte stream is unchanged.  freq==1 is the special case (RCP=~0,
# RSH=0, BIAS=start+M-1).  Verified per slot by verify_sym below.
def rans_sym_init(start, freq, prob_scale=PROB_SCALE):
    assert 1 <= freq <= prob_scale
    if freq < 2:
        return 0xFFFFFFFF, 0, start + prob_scale - 1
    shift = 0
    while freq > (1 << shift):
        shift += 1                                  # ceil(log2 freq)
    rcp = ((1 << (shift + 31)) + freq - 1) // freq  # ceil(2^(shift+31)/freq)
    assert 0 <= rcp <= 0xFFFFFFFF
    return rcp, shift - 1, start


def _enc_ref(x, start, freq, prob_bits=PROB_BITS):  # plain-division reference
    return ((x // freq) << prob_bits) + (x % freq) + start


def _enc_rcp(x, start, freq, rcp, rsh, bias, prob_scale=PROB_SCALE):
    q = (((x * rcp) >> 32) & 0xFFFFFFFF) >> rsh
    return (x + bias + q * (prob_scale - freq)) & 0xFFFFFFFF


def verify_sym(start, freq, rcp, rsh, bias, prob_bits=PROB_BITS):
    """Double-check the reciprocal state-update equals the plain divide over a
    thorough sample of the encoder's x range [1, x_max).  GM proves
    exactness; this guards against any transcription/formula error."""
    prob_scale = 1 << prob_bits
    assert prob_scale * 256 <= RANS_L, "byte-renorm invariant M*256 <= L"
    x_max = ((RANS_L >> prob_bits) << 8) * freq
    assert x_max <= (1 << 31), "x_max exceeds GM 31-bit bound"
    kmax = x_max // freq
    rng = random.Random(0x9E3779B9 ^ (freq << 8) ^ (start & 0xFFFF))
    ks = set(range(0, min(kmax, 512) + 1)) | {kmax}
    ks |= {rng.randrange(0, kmax + 1) for _ in range(500)}
    xs = {1, 2, x_max - 1}
    for k in ks:
        for x in (k * freq - 1, k * freq, k * freq + 1):
            if 1 <= x < x_max:
                xs.add(x)
    xs |= {rng.randrange(1, x_max) for _ in range(500)}
    for x in xs:
        if (_enc_rcp(x, start, freq, rcp, rsh, bias, prob_scale)
                != _enc_ref(x, start, freq, prob_bits)):
            raise SystemExit("rcp verify FAIL: freq=%d start=%d x=%d" %
                             (freq, start, x))


def _fmt_rows(vals, per=32):
    lines = []
    for i in range(0, len(vals), per):
        lines.append("    " + ", ".join(str(v) for v in vals[i:i + per]) + ",")
    return "\n".join(lines)


def emit_table(name, syms, freqs, prob_bits=PROB_BITS):
    """Render the C declarations for one table.  syms is the contiguous
    alphabet (syms[0] = LO); freqs sum to 2^prob_bits."""
    prob_scale = 1 << prob_bits
    lo = syms[0]
    n = len(syms)
    cdf = [0]
    for f in freqs:
        cdf.append(cdf[-1] + f)
    assert cdf[-1] == prob_scale, "%s: freqs sum %d != %d" % (name, cdf[-1],
                                                              prob_scale)
    rcp, rsh, bias = [], [], []
    for start, f in zip(cdf, freqs):                # start[slot] = cdf[slot]
        rc, sh, bi = rans_sym_init(start, f, prob_scale=prob_scale)
        verify_sym(start, f, rc, sh, bi, prob_bits=prob_bits)
        rcp.append(rc)
        rsh.append(sh)
        bias.append(bi)
    # Decoder slot lookup: SLOT[v] = the slot s with CDF[s] <= v < CDF[s+1],
    # for every v in [0, M).  n <= 256 so uint8 suffices.
    assert n <= 256, "%s: alphabet %d > 256, SLOT needs a wider type" % (name, n)
    slot = []
    s = 0
    for v in range(prob_scale):
        while not (cdf[s] <= v < cdf[s + 1]):
            s += 1
        slot.append(s)
    assert slot[0] == 0 and slot[-1] == n - 1
    fb = ", ".join(str(f) for f in freqs)
    cb = ", ".join(str(c) for c in cdf)
    rb = ", ".join("%uu" % v for v in rcp)
    sb = ", ".join(str(v) for v in rsh)
    bb = ", ".join("%uu" % v for v in bias)
    return ("#define %s_LO   (%d)\n"
            "#define %s_N    (%d)\n"
            "static const uint16_t %s_FREQ[%d] = { %s };\n"
            "static const uint16_t %s_CDF[%d] = { %s };\n"
            "/* encoder x/freq via multiply-by-reciprocal (ryg rANS; exact, "
            "see gen_rans_tables.py) */\n"
            "static const uint32_t %s_RCP[%d] = { %s };\n"
            "static const uint8_t %s_RSH[%d] = { %s };\n"
            "static const uint32_t %s_BIAS[%d] = { %s };\n"
            "/* decoder val->slot direct lookup (%d entries; O(1), replaces "
            "linear CDF scan) */\n"
            "static const uint8_t %s_SLOT[%d] = {\n%s\n};\n" %
            (name, lo, name, n,
             name, n, fb,
             name, n + 1, cb,
             name, n, rb,
             name, n, sb,
             name, n, bb,
             prob_scale,
             name, prob_scale, _fmt_rows(slot)))


def emit_esym_entries(syms, freqs, prob_bits=PROB_BITS):
    """Build packed rans_esym initializer strings for one model."""
    prob_scale = 1 << prob_bits
    assert prob_bits == 12 and RANS_L == (1 << 23), (
        "q-lookahead f7m1 layout requires prob_bits=12 and L=2^23")
    cdf = [0]
    for f in freqs:
        cdf.append(cdf[-1] + f)
    assert cdf[-1] == prob_scale
    entries = []
    for start, f in zip(cdf, freqs):
        rc, sh, bi = rans_sym_init(start, f, prob_scale=prob_scale)
        verify_sym(start, f, rc, sh, bi, prob_bits=prob_bits)
        f7m1 = (f << 7) - 1
        m_freq = prob_scale - f
        if f == 1:
            rc_e = 0x80000000
            rsh32 = 31
            bi_e = start
        else:
            assert bi == start
            rc_e = rc
            rsh32 = 32 + sh
            bi_e = bi
        assert 0 <= f7m1 <= 0xFFFFFFFF
        assert 0 <= bi_e <= 0xFFFFFFFF
        assert 0 <= m_freq <= 0xFFFF
        assert 31 <= rsh32 <= 63
        entries.append(
            "{%uu, %uu, %uu, %uu, %uu}" % (f7m1, rc_e, bi_e, m_freq, rsh32))
    return entries


def emit_esym_unified(q0syms, q0freq, qssyms, qsfreq, hsyms, hfreq,
                      prob_bits=PROB_BITS):
    """Render unified static const rans_all_esym[Q0+Qs+H] for ref/rans.c."""
    entries = (emit_esym_entries(q0syms, q0freq, prob_bits=prob_bits)
               + emit_esym_entries(qssyms, qsfreq, prob_bits=prob_bits)
               + emit_esym_entries(hsyms, hfreq, prob_bits=prob_bits))
    assert len(entries) <= 256, "unified slot index must fit in uint8_t"
    rows = []
    for i in range(0, len(entries), 2):
        rows.append("    " + ", ".join(entries[i:i + 2]) + ",")
    return ("static const rans_esym rans_all_esym[%d] = {\n%s\n};\n" %
            (len(entries), "\n".join(rows)))


def emit_dsym(var_name, syms, freqs, prob_bits=PROB_BITS):
    """Render compile-time static const 32-bit packed rans_dsym[M] for ref/rans.c.
    Bit layout: (freq << 20) | (bias << 8) | (uint8_t)(int8_t)sym."""
    prob_scale = 1 << prob_bits
    assert prob_bits <= 12, "12-bit freq/bias pack requires prob_bits <= 12"
    lo = syms[0]
    cdf = [0]
    for f in freqs:
        cdf.append(cdf[-1] + f)
    assert cdf[-1] == prob_scale
    entries = []
    s = 0
    for v in range(prob_scale):
        while not (cdf[s] <= v < cdf[s + 1]):
            s += 1
        f = freqs[s]
        bias = v - cdf[s]
        sym = lo + s
        assert 1 <= f < 4096, "freq %d exceeds 12 bits" % f
        assert 0 <= bias < 4096, "bias %d exceeds 12 bits" % bias
        assert -128 <= sym <= 127, "sym %d exceeds int8_t" % sym
        packed = (f << 20) | (bias << 8) | (sym & 0xFF)
        entries.append("0x%08xu" % packed)
    rows = []
    for i in range(0, len(entries), 6):
        rows.append("    " + ", ".join(entries[i:i + 6]) + ",")
    return ("static const rans_dsym %s[%d] = {\n%s\n};\n" %
            (var_name, prob_scale, "\n".join(rows)))


def _body_head(prob_bits, summary_lines):
    prob_scale = 1 << prob_bits
    return (
        "/* THREE rANS frequency tables per set (prob_bits=%d, FREQ sum=%d; "
        "see tools/gen_rans_tables.py):\n"
        " *   RANS_Q0_*  : retained quotient Q0 = floor(z0/2^b0), "
        "z0=round(y/a1)\n"
        " *   RANS_QS_*  : retained quotient Qs = floor(z_s/2^bs), "
        "z_s=round(y/as)\n"
        " *   RANS_HINT_*: the whole hint h in [0,H_h) (no split)\n"
        " * Q0/Qs alphabets are contiguous [LO, LO+N-1]; the hint alphabet is "
        "the\n"
        " * full [0,H_h) (mod-wrap makes it bimodal near 0 and H_h).  CDF has "
        "N+1\n"
        " * prefix sums (CDF[0]=0, CDF[N]=%d).\n"
        "%s"
        " */\n" % (prob_bits, prob_scale, prob_scale,
                   "\n".join(summary_lines) + "\n"))


def _build_parser():
    ap = argparse.ArgumentParser(
        description="Emit SHUTTLE three-table rANS frequency/decode tables.")
    ap.add_argument("--prob-bits", type=int, default=rans_model.PROB_BITS,
                    help="Frequency quantization precision in bits (default: 12).")
    ap.add_argument("--overflow-exp", type=float,
                    default=rans_model.DEFAULT_OVERFLOW_EXP,
                    help="Target overflow exponent k for p=2^-k when sweeping "
                         "splits (default: 10).")
    ap.add_argument("--tail-method", choices=("bernstein", "exact"),
                    default=rans_model.DEFAULT_TAIL_METHOD,
                    help="Tail sizing method used to select (b0, bs) "
                         "(default: exact).")
    rlen_grp = ap.add_mutually_exclusive_group()
    rlen_grp.add_argument("--with-rlen", dest="with_rlen", action="store_true",
                          help="Include 2-byte rlen field in sweep.")
    rlen_grp.add_argument("--no-rlen", dest="with_rlen", action="store_false",
                          help="Omit 2-byte rlen field in sweep (default).")
    ap.set_defaults(with_rlen=rans_model.DEFAULT_WITH_RLEN)
    ap.add_argument("--include-renorm-drift", action="store_true",
                    help="Include worst-case renorm drift in sweep.")
    ap.add_argument("--split", action="append", default=[],
                    help="Override split for a mode as MODE:b0,bs (repeatable).")
    ap.add_argument("--tie-break", choices=("exp", "first"), default="exp",
                    help="Sweep tie-break on equal CRYPTO_BYTES (default: exp).")
    ap.add_argument("--dry-run", action="store_true",
                    help="Compute and verify tables without patching ref/rans.{h,c} "
                         "or tools/log/rans_tables.txt.")
    ap.add_argument("--print-tables", action="store_true",
                    help="Print the full LO/N/FREQ arrays per mode to stdout.")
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
    prob_bits = args.prob_bits
    prob_scale = 1 << prob_bits
    legacy = _is_legacy(args)
    overrides = rans_model.parse_split_overrides(args.split)

    print("gen_rans_tables.py -- SHUTTLE three-table rANS frequency tables "
          "(prob_bits=%d, M=%d)\n" % (prob_bits, prob_scale))
    log = []
    log.append("gen_rans_tables.py -- SHUTTLE rANS frequency tables "
               "(reproducible)")
    log.append("")
    log.append("Three static models per set (prob_bits=%d, M=%d), quantized "
               "with the" % (prob_bits, prob_scale))
    log.append("deterministic largest-`raw` (lowest-index) tie-break so each "
               "FREQ sums to M.")
    log.append("Q0/Qs are the retained quotients floor(z/2^b) of the rounded "
               "Gaussian z;")
    log.append("hint is the whole [0,H_h) bucket-crossing law.  Per slot the "
               "GM reciprocal")
    log.append("RCP/RSH/BIAS is verify_sym-checked == plain divide over the "
               "encoder x range.")
    log.append("")
    blocks = []
    esym_blocks = []
    dsym_blocks = []
    summary = []
    for sec, P in rans_model.SETS.items():
        if sec in overrides:
            b0 = overrides[sec]["b0"]
            bs = overrides[sec]["bs"]
        elif legacy:
            b0 = rans_model.LEGACY_PINNED_SPLIT[sec]["b0"]
            bs = rans_model.LEGACY_PINNED_SPLIT[sec]["bs"]
        else:
            b0, bs, _sm = rans_model.sweep(
                P, prob_bits=prob_bits, overflow_exp=args.overflow_exp,
                tail_method=args.tail_method, with_rlen=args.with_rlen,
                include_renorm_drift=args.include_renorm_drift,
                tie_break=args.tie_break)
        q0 = rans_model.q0_pmf(P["r"], P["a1"], b0)
        qs = rans_model.qs_pmf(P["r"], P["asec"], bs)
        h = rans_model.hint_pmf(P["r"], P["ae"], P["ah"], P["Hh"])
        l0, h0 = rans_model.support(q0)
        ls, hs = rans_model.support(qs)
        q0syms, q0freq = rans_model.quantize(q0, l0, h0, prob_bits=prob_bits)
        qssyms, qsfreq = rans_model.quantize(qs, ls, hs, prob_bits=prob_bits)
        # hint coded over the FULL [0, H_h) range (every symbol f_s >= 1)
        hsyms, hfreq = rans_model.quantize(h, 0, P["Hh"] - 1,
                                           prob_bits=prob_bits)
        # Coding-support injectivity invariant (matches rans.h _Static_assert).
        assert len(q0syms) * (1 << b0) < P["q"], (sec, "Q0 span >= q")
        assert len(qssyms) * (1 << bs) < P["q"], (sec, "Qs span >= q")
        Hq0 = rans_model.entropy(q0)
        Hqs = rans_model.entropy(qs)
        Hh = rans_model.entropy(h)
        print("--- SHUTTLE-%s (b0=%d bs=%d) ---" % (sec, b0, bs))
        print("  Q0  : support [%d,%d] (%d syms)  H=%.3f bit/coef" %
              (l0, h0, h0 - l0 + 1, Hq0))
        print("  Qs  : support [%d,%d] (%d syms)  H=%.3f bit/coef" %
              (ls, hs, hs - ls + 1, Hqs))
        print("  hint: range [0,%d) (%d syms)  H=%.3f bit/coef" %
              (P["Hh"], P["Hh"], Hh))
        if args.print_tables:
            print("  RANS_Q0_LO=%d RANS_Q0_N=%d FREQ=%s" %
                  (q0syms[0], len(q0syms), q0freq))
            print("  RANS_QS_LO=%d RANS_QS_N=%d FREQ=%s" %
                  (qssyms[0], len(qssyms), qsfreq))
            print("  RANS_HINT_LO=%d RANS_HINT_N=%d FREQ=%s" %
                  (hsyms[0], len(hsyms), hfreq))
        log.append("=== SHUTTLE-%s (b0=%d bs=%d) ===" % (sec, b0, bs))
        log.append("  Q0  : support [%d,%d] (%d syms)  H=%.4f bit/coef" %
                   (l0, h0, h0 - l0 + 1, Hq0))
        log.append("  Qs  : support [%d,%d] (%d syms)  H=%.4f bit/coef" %
                   (ls, hs, hs - ls + 1, Hqs))
        log.append("  hint: range [0,%d) (%d syms)  H=%.4f bit/coef" %
                   (P["Hh"], P["Hh"], Hh))
        log.append("  quantizer: all FREQ sum == %d, min freq >= 1; "
                   "GM reciprocals verify_sym-PASS" % prob_scale)
        log.append("")
        summary.append(" *   SHUTTLE-%s: Q0 |%d| H=%.2f; Qs |%d| H=%.2f; "
                       "hint |%d| H=%.2f" %
                       (sec, h0 - l0 + 1, Hq0, hs - ls + 1, Hqs, P["Hh"], Hh))
        block = ("#if SHUTTLE_MODE == %s\n" % sec
                 + emit_table("RANS_Q0", q0syms, q0freq, prob_bits=prob_bits)
                 + emit_table("RANS_QS", qssyms, qsfreq, prob_bits=prob_bits)
                 + emit_table("RANS_HINT", hsyms, hfreq, prob_bits=prob_bits)
                 + "#endif\n")
        blocks.append(block)
        dhead = "#if" if not dsym_blocks else "#elif"
        esym_blocks.append(
            "%s SHUTTLE_MODE == %s\n" % (dhead, sec)
            + emit_esym_unified(q0syms, q0freq, qssyms, qsfreq, hsyms, hfreq,
                                prob_bits=prob_bits))
        dsym_blocks.append(
            "%s SHUTTLE_MODE == %s\n" % (dhead, sec)
            + emit_dsym("rans_q0_dsym", q0syms, q0freq, prob_bits=prob_bits)
            + emit_dsym("rans_qs_dsym", qssyms, qsfreq, prob_bits=prob_bits)
            + emit_dsym("rans_hint_dsym", hsyms, hfreq, prob_bits=prob_bits))
    esym_body = (
        "/* Precomputed packed per-slot encode tables (tools/gen_rans_tables.py).\n"
        " * Static const in .rodata: single cache-line entry per slot. */\n"
        + "".join(esym_blocks) + "#endif\n")
    dsym_body = (
        "/* Precomputed 32-bit packed per-val decode tables (tools/gen_rans_tables.py).\n"
        " * Static const in .rodata: thread-safe with zero runtime init. */\n"
        + "".join(dsym_blocks) + "#endif\n")
    body = (_body_head(prob_bits, summary) + "\n" + "\n".join(blocks))
    if args.dry_run:
        print("\n[dry-run] Verified all tables + GM reciprocals (no files "
              "modified; dsym entries=%d/table)." % prob_scale)
        return 0
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.normpath(os.path.join(here, "..", "ref", "rans.h"))
    rans_c_path = os.path.normpath(os.path.join(here, "..", "ref", "rans.c"))
    autogen.patch_region(path, "rans_tables", body)
    autogen.patch_region(rans_c_path, "rans_esym", esym_body)
    autogen.patch_region(rans_c_path, "rans_dsym", dsym_body)
    logdir = os.path.join(here, "log")
    os.makedirs(logdir, exist_ok=True)
    with open(os.path.join(logdir, "rans_tables.txt"), "w") as f:
        f.write("\n".join(log) + "\n")
    print("\nPatched @@AUTOGEN:rans_tables@@ in %s" % path)
    print("Patched @@AUTOGEN:rans_esym@@ + @@AUTOGEN:rans_dsym@@ in %s" %
          rans_c_path)
    print("  reciprocal tables (RCP/RSH/BIAS) self-check: PASS (x/freq exact)")
    print("  audit log: tools/log/rans_tables.txt")
    if not os.environ.get("RANS_CANON_DEFERRED"):
        ref_dir = os.path.normpath(os.path.join(here, "..", "ref"))
        print("\nRunning mandatory canonicity gate: make -C %s check-rans-canon"
              % ref_dir)
        res = subprocess.run(["make", "-C", ref_dir, "check-rans-canon"])
        if res.returncode != 0:
            sys.stderr.write("ERROR: check-rans-canon failed after "
                             "regenerating rANS tables\n")
            return res.returncode
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
