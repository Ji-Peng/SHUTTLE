#!/bin/sh
# End-to-end SHUTTLE gate-of-gates: a fail-fast wrapper around the Makefile
# targets and the security audit matrices. Any failing gate is fatal.
set -eu
cd "$(dirname "$0")"

run() {
    printf '\n== %s ==\n' "$*"
    "$@"
}

# run_make BACKEND TARGET [extra make args]
run_make() {
    backend=$1; target=$2; shift 2
    printf '\n== make -C %s %s %s ==\n' "$backend" "$target" "$*"
    make -C "$backend" "$target" "$@"
}

run_make ref tables                  # materialize generated tables
run_make ref check                   # correctness + KAT-accept, all TESTS x MODES
run_make ref check-consts            # reproducible-constants drift gate (all generators)

# Python reference end-to-end byte-exactness (the independent mirror of the
# deterministic layers). Pure-Python keygen/sign, so this is the slowest gate:
# skip it in a quick loop with SKIP_PYREF=1, but when it runs, a divergence is
# FATAL (a mismatch means the C or the mirror drifted -- see
# tools/pyref/README.md). It compiles the C ref itself, so no extra setup.
if [ "${SKIP_PYREF:-0}" = 1 ]; then
    printf '\n== tools/pyref run_pyref.py --sign: SKIP (SKIP_PYREF=1) ==\n'
else
    run python3 tools/pyref/run_pyref.py --sign
fi
run ./ct_scan_matrix.sh              # MANDATORY CT gate: static scan + taint (HARD gate)
run ./security_audit_matrix.sh       # fault injection + parser-negative
run ./integration_audit_matrix.sh    # cross-backend diff-fuzz + perf-checklist
run ./leak_audit.sh                  # ASan/LSan over keygen -> sign -> verify

run_make avx2 check-consts           # reproducible-constants drift gate
run_make avx2 check                  # correctness + ref==avx2 byte equality
run_make avx2 check-kat              # shared KAT (ref==avx2==avx512)
run_make avx2 check-no-avx512        # prove avx2 build has NO zmm/EVEX/AVX-512 opcode

run_make avx512 check-consts
run_make avx512 check
run_make avx512 check-kat

# Optional KyberSlash/TIMECOP dynamic cross-check (one-time patched-Valgrind
# build). Off by default; the variable-latency property is already gated
# statically by ct_scan and statistically by run_dudect_all.sh.
if [ "${TIMECOP:-0}" = 1 ]; then
    run sh tools/timecop/run_all.sh
fi

printf '\nrun_tests.sh: all gates passed\n'
