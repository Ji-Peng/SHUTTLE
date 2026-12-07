#!/usr/bin/env python3
"""gen_rcdt.py - emit the 96-bit reverse-CDT base-sampler threshold tables into
the @@AUTOGEN:rcdt@@ region of rcdt_tables.h, with a full reproducibility audit.

This is the PRODUCTION emitter; the audited MATH reference is BaseSampler.py
(kept verbatim, referenced by the design log).  gen_rcdt.py re-derives the
tables EXACTLY as BaseSampler.py does -- same compute_base_sampler_tables(sigma,
w=ceil(11*sigma), theta=96), decimal precision 300, PDT-floor with the z=0 mass
fill, RCDT = total - CDT, drop terminal zeros -- and additionally:

  (a) emits the FINAL symbol names SHUTTLE_RCDT_Z / SHUTTLE_RCDT_NOISE_0_80 /
      _0_85 / _0_90 (BaseSampler.py hard-codes the collision-prone name
      GAUSS0_96_3x32 for every sigma);
  (b) ASSERTs the INV-NOMAX table invariant on EVERY emitted row -- the mid and
      high limbs must differ from 0xFFFFFFFF so the constant-time borrow-FOLD
      compare cannot wrap.  If a future regeneration ever hits 0xFFFFFFFF
      in a mid/high limb, the documented fix is a +/-1 ulp nudge of that
      threshold (a ~2^-96 probability change, negligible for the Renyi /
      stddev quality) followed by re-running this generator's assert -- see the
      ULP_FIX note below;
  (c) re-checks the QUALITY metrics: the wide table's Renyi order a=2*512+1=1025
      and the noise tables' a=2*512-1=1023, plus the induced post-zero-fold
      stddev of every noise table against the pinned value and against the
      exact stddev of D_{Z,sigma} (the table's own precision, asserted below
      2^-80), and records them in the audit log tools/log/rcdt_tables.txt.

Run:   python3 gen_rcdt.py           # regenerate rcdt_tables.h + write the log
       python3 gen_rcdt.py --check   # re-derive in memory, assert no drift vs
                                     # the committed bytes (the make check-consts
                                     # gate); exit non-zero on drift.
"""

import math
import os
import sys

import autogen
import BaseSampler as bs

THETA = 96
LIMBS = 3
BASE_BITS = 32
LIMB_MASK = (1 << BASE_BITS) - 1

# Renyi orders matching the specification's binding SUF-512 analysis:
# wide sampler uses a = 2*512 + 1 = 1025; secret-key noise tables use
# a = 2*512 - 1 = 1023 (and R_inf).
A_ORDER_WIDE = 512 * 2 + 1            # = 1025
A_ORDER_NOISE = 512 * 2 - 1           # = 1023

# The (sigma -> final symbol name, expected row count) the suite needs.
# The wide masking / BLISS base sampler sigma_s = 825/256 is MODE-INDEPENDENT.
WIDE_SIGMA = 825 / 256
TABLES = [
    # (sigma,        symbol name,                expected_rows, kind)
    (WIDE_SIGMA, "SHUTTLE_RCDT_Z", 36, "wide"),
    (0.8, "SHUTTLE_RCDT_NOISE_0_80", 9, "noise"),
    (0.85, "SHUTTLE_RCDT_NOISE_0_85", 9, "noise"),
    (0.9, "SHUTTLE_RCDT_NOISE_0_90", 10, "noise"),
]

# Pinned induced post-zero-fold signed stddevs (BaseSampler.txt) -- the binding
# correctness metric for the NOISE tables (Renyi is reported but not the gate;
# see 05-BaseSampler.md "SK-table acceptance gate").  We assert the empirical
# stddev computed here matches these to a tight decimal tolerance.
PINNED_NOISE_STDDEV = {
    0.8: "0.799934058031272246266441085678",
    0.85: "0.849984479877745283212476682702",
    0.9: "0.899996724647142366364962010338",
}


def exact_dgauss_stddev(sigma):
    """Stddev of the signed discrete Gaussian D_{Z,sigma} (all of Z), in the
    300-digit Decimal context of BaseSampler.py.  The terms beyond
    |x| = 40 sigma + 40 are below 2^-1000 and are dropped."""
    s2 = 2 * bs.Decimal(str(sigma)) ** 2
    bound = int(40 * sigma) + 40
    mass = bs.Decimal(1)
    second = bs.Decimal(0)
    for x in range(1, bound + 1):
        w = (-bs.Decimal(x * x) / s2).exp()
        mass += 2 * w
        second += 2 * x * x * w
    return (second / mass).sqrt()


def rcdt_rows(sigma):
    """Re-derive the RCDT table for `sigma` EXACTLY as BaseSampler.py does, then
    split into 3x32-bit little-endian limbs and drop the trailing all-zero rows.
    Returns a list of [limb0, limb1, limb2]."""
    w = math.ceil(11 * sigma)
    _pdt, _cdt, rcdt = bs.compute_base_sampler_tables(sigma, w, THETA)
    vals = list(rcdt)
    # drop_terminal_zero=True, mirroring print_rcdt_table.
    while vals and vals[-1] == 0:
        vals = vals[:-1]
    rows = []
    for v in vals:
        if v < 0 or v >= (1 << THETA):
            raise SystemExit(f"gen_rcdt: RCDT value out of {THETA}-bit range: {v}")
        rows.append([(v >> (j * BASE_BITS)) & LIMB_MASK for j in range(LIMBS)])
    return rows


def assert_inv_nomax(name, rows):
    """ASSERT the INV-NOMAX table invariant: every row's MID and HIGH limb is
    != 0xFFFFFFFF (the LOW limb is unconstrained).  This is the precondition for
    the constant-time borrow-FOLD compare; it is checked here at generation time
    against the PUBLIC table, so it never touches secret data.

    ULP_FIX escape hatch (documented, not yet needed -- every row passes): if a
    row's mid/high limb equals 0xFFFFFFFF, nudge that threshold by +/-1 ulp
    (2^-96 probability change) and re-run; the Renyi/stddev quality is unchanged
    to far more digits than the security margin cares about."""
    for i, (lo, mid, hi) in enumerate(rows):
        if mid == LIMB_MASK or hi == LIMB_MASK:
            raise SystemExit(
                f"gen_rcdt: INV-NOMAX VIOLATION in {name}[{i}] "
                f"(mid=0x{mid:08X}, hi=0x{hi:08X}); apply the +/-1 ulp fix "
                f"to this threshold and re-run (see ULP_FIX note).")
        # low limb (lo) is intentionally unconstrained.
        _ = lo
    return True


WIDE_EXPECTED_NZ_TOP16 = 14


def assert_wide_top16_and_low80(name, rows, expected_nz=WIDE_EXPECTED_NZ_TOP16):
    """ASSERT the two structural invariants of SHUTTLE_RCDT_Z required by
    SampleY's 16-bit prefix + 80-bit tie-pool split and SIMD prescan/resolve:
      1. Rows 0..expected_nz-1 have pairwise distinct nonzero top-16 prefixes
         (hi >> 16), and rows expected_nz..len(rows)-1 all have (hi >> 16) == 0,
         giving |H_16| = expected_nz + 1 = 15 and p_s = 15/2^16.
      2. Every row has a nonzero low-80 tail (lo | mid | (hi & 0xFFFF)) != 0,
         so the pool-overflow sentinel w_s = 0 satisfies 0 <_u Z_low80[i] == 1
         on all rows across scalar, AVX2, and AVX-512."""
    seen = set()
    for i, (lo, mid, hi) in enumerate(rows):
        t16 = hi >> 16
        low80 = lo | mid | (hi & 0xFFFF)
        if low80 == 0:
            raise SystemExit(
                f"gen_rcdt: zero low-80 tail in {name}[{i}] "
                "(breaks w_s=0 overflow sentinel)")
        if i < expected_nz:
            if t16 == 0:
                raise SystemExit(
                    f"gen_rcdt: expected nonzero top16 in {name}[{i}], got 0")
            if t16 in seen:
                raise SystemExit(
                    f"gen_rcdt: duplicate nonzero top16 0x{t16:04X} in {name}[{i}]")
            seen.add(t16)
        else:
            if t16 != 0:
                raise SystemExit(
                    f"gen_rcdt: expected zero top16 in {name}[{i}], got 0x{t16:04X}")
    if len(seen) != expected_nz:
        raise SystemExit(
            f"gen_rcdt: {name} has {len(seen)} nonzero top16 rows, "
            f"expected {expected_nz}")
    has_zero = len(rows) > expected_nz
    return len(seen), len(seen) + (1 if has_zero else 0)


def emit_table(name, rows):
    """Render one table as a C `static const uint32_t name[R][3]` array."""
    out = []
    out.append(f"/* {THETA}-bit RCDT -> {LIMBS}x{BASE_BITS}-bit little-endian "
               f"limbs; {len(rows)} rows; INV-NOMAX verified. */")
    out.append(f"static const uint32_t {name}[{len(rows)}][{LIMBS}] = {{")
    for i, limbs in enumerate(rows):
        cells = ", ".join(f"0x{x:08X}U" for x in limbs)
        comma = "," if i != len(rows) - 1 else ""
        out.append(f"    {{{cells}}}{comma}")
    out.append("};")
    return "\n".join(out)


def build_body():
    """Build the full @@AUTOGEN:rcdt@@ body (all tables) and collect the
    audit lines.  Returns (body_text, log_lines)."""
    body = []
    log = []
    log.append("gen_rcdt.py -- SHUTTLE 96-bit RCDT base-sampler tables (reproducible)")
    log.append("")
    log.append("Re-derives the tables exactly as BaseSampler.py "
               "(compute_base_sampler_tables,")
    log.append(f"theta={THETA}, w=ceil(11*sigma), PDT-floor + z=0 mass fill, "
               "RCDT=total-CDT, drop")
    log.append("trailing zeros).  ASSERTs INV-NOMAX (mid/high limb != 0xFFFFFFFF) "
               "on every row,")
    log.append("re-checks Renyi divergence and the induced post-zero-fold "
               "noise stddev gaps.")
    log.append("")

    body.append("/* 96-bit reverse-CDT thresholds (3x32-bit little-endian "
                "limbs); see gen_rcdt.py.")
    body.append(" * INV-NOMAX (mid+high limb != 0xFFFFFFFF) asserted on every "
                "row at generation. */")

    for sigma, name, expected_rows, kind in TABLES:
        rows = rcdt_rows(sigma)
        if len(rows) != expected_rows:
            raise SystemExit(
                f"gen_rcdt: {name} has {len(rows)} rows, expected {expected_rows}")
        assert_inv_nomax(name, rows)
        nz_top16, distinct_top16 = (
            assert_wide_top16_and_low80(name, rows) if kind == "wide" else (0, 0)
        )
        body.append(emit_table(name, rows))

        # --- quality audit ---
        w = math.ceil(11 * sigma)
        pdt, _cdt, rcdt = bs.compute_base_sampler_tables(sigma, w, THETA)
        a_order = A_ORDER_WIDE if kind == "wide" else A_ORDER_NOISE
        r_a = bs.calculate_renyi_divergence(pdt, THETA, sigma, a_order)
        r_inf = bs.calculate_renyi_divergence_inf(pdt, THETA, sigma)

        log.append(f"=== {name}: sigma={sigma}, w={w}, rows={len(rows)}, "
                   f"theta={THETA} ===")
        log.append(f"  INV-NOMAX: OK ({len(rows)} rows, 0 mid/high limb == "
                   "0xFFFFFFFF)")
        if kind == "wide":
            log.append(f"  top16 prefixes: {nz_top16} distinct nonzero "
                       f"(rows 0..{nz_top16 - 1}) + {len(rows) - nz_top16} zero "
                       f"(rows {nz_top16}..{len(rows) - 1}) -> "
                       f"{distinct_top16} distinct values (p_s = {distinct_top16}/2^16)")
            log.append(f"  low80 tails: OK (all {len(rows)} rows nonzero)")
        log.append(f"  first row: "
                   + "{" + ", ".join(f"0x{x:08X}" for x in rows[0]) + "}")
        log.append(f"  Renyi R_{a_order} = {bs.format_divergence(r_a)}")
        log.append(f"  Renyi R_inf       = {bs.format_divergence(r_inf)}")

        if kind == "noise":
            stats = bs.calculate_rcdt_sampler_stddev(
                rcdt_int=rcdt, theta=THETA, ideal_sigma=sigma, zero_fold=True)
            stddev = stats["stddev"]
            expect = bs.Decimal(PINNED_NOISE_STDDEV[sigma])
            # tight drift guard on the induced stddev (binding metric).
            if abs(stddev - expect) > bs.Decimal("1e-27"):
                raise SystemExit(
                    f"gen_rcdt: {name} induced stddev {stddev} drifted from "
                    f"pinned {expect}")
            log.append(f"  support range: "
                       f"[-{stats['support_max']}, {stats['support_max']}]")
            log.append(f"  zero-fold accept prob: {stats['accept_mass']:.18f}")
            log.append(f"  induced (post-zero-fold) stddev: {stddev:.30f}")
            log.append(f"  gap from ideal sigma={sigma}: "
                       f"{stats['abs_gap']:.6E} "
                       f"({bs.format_signed_power_of_two(stats['abs_gap'])})")
            # The gap above is against the continuous parameter sigma and is
            # dominated by the discrete Gaussian itself (it grows as sigma
            # shrinks).  The table's own precision is the gap against the
            # exact stddev of D_{Z,sigma}, rho(x) = exp(-x^2 / (2 sigma^2)).
            exact = exact_dgauss_stddev(sigma)
            tgap = stddev - exact
            if abs(tgap) > bs.Decimal(2) ** -80:
                raise SystemExit(
                    f"gen_rcdt: {name} induced stddev is {tgap} away from "
                    f"the exact D_Z stddev {exact}")
            log.append(f"  exact D_(Z,sigma) stddev:        {exact:.30f}")
            log.append(f"  table gap from exact D_(Z,sigma): {tgap:.6E} "
                       f"({bs.format_signed_power_of_two(tgap)})")
        log.append("")

    return "\n".join(body), log


def header_path():
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(here, "rcdt_tables.h")


def log_path():
    here = os.path.dirname(os.path.abspath(__file__))
    logdir = os.path.join(here, "log")
    os.makedirs(logdir, exist_ok=True)
    return os.path.join(logdir, "rcdt_tables.txt")


def main_emit():
    body, log = build_body()
    autogen.patch_region(header_path(), "rcdt", body)
    with open(log_path(), "w") as f:
        f.write("\n".join(log) + "\n")
    print("\n".join(log))
    print(f"Patched @@AUTOGEN:rcdt@@ in {header_path()}")
    print(f"Wrote audit log {log_path()}")


def main_check():
    """Re-derive in memory, splice into a COPY of the committed header, and cmp
    byte-for-byte against the committed file (the drift gate).  Also re-asserts
    INV-NOMAX + the stddev guard (build_body raises on any failure)."""
    import shutil
    import tempfile

    body, _log = build_body()  # raises on INV-NOMAX / stddev drift
    src = header_path()
    with tempfile.NamedTemporaryFile("w", suffix=".h", delete=False) as tf:
        tmp = tf.name
    try:
        shutil.copyfile(src, tmp)
        autogen.patch_region(tmp, "rcdt", body)
        with open(src) as f:
            committed = f.read()
        with open(tmp) as f:
            regenerated = f.read()
        if committed != regenerated:
            print("gen_rcdt --check: DRIFT -- rcdt_tables.h does not match a "
                  "fresh regeneration", file=sys.stderr)
            return 1
        print("gen_rcdt --check: PASS (rcdt_tables.h reproducible; INV-NOMAX + "
              "stddev gates green)")
        return 0
    finally:
        os.unlink(tmp)


if __name__ == "__main__":
    if "--check" in sys.argv[1:]:
        sys.exit(main_check())
    main_emit()
