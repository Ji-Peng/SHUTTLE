#!/bin/sh
# Full security audit gate: fault injection + negative parser corpus.
# Each group runs across backends x modes and aggregates a PASS/FAIL matrix.
#
# fault injection (test/security_fault_injection.c): every tampered/faulted
#   input handled deterministically -- no crash, no accept of corrupted sig,
#   no cross-message forge.
# parser negative (test/parser_negative.c): every malformed signature (wrong
#   length, bad seedC, rANS decode-fail, out-of-range hint) is a
#   deterministic public REJECT (crypto_sign_verify != 0).
set -eu
cd "$(dirname "$0")"
. ./tools/audit_lib.sh

mkdir -p test
FAULT_REPORT=test/fault_injection_matrix.txt
MASK_FAULT_REPORT=test/mask_fault_matrix.txt
PARSER_REPORT=test/parser_negative_matrix.txt
MATRIX_REPORT=${SECURITY_AUDIT_REPORT:-test/security_audit_matrix.txt}
BACKENDS=${SECURITY_AUDIT_BACKENDS:-ref avx2 avx512}
MODES=${SECURITY_AUDIT_MODES:-128 256 512}
XOF=${SECURITY_AUDIT_XOF:-ngcc}

# run_group LABEL DRIVER REPORT [extra_cflags...]  -- build+run DRIVER per b x m.
run_group() {
    label=$1; driver=$2; report=$3; shift 3
    extra="$*"
    status=PASS
    {
        printf '=== SHUTTLE security %s ===\n' "$label"
        printf 'date_utc: '; date -u '+%Y-%m-%dT%H:%M:%SZ'
        printf 'backends: %s\n' "$BACKENDS"
        printf 'modes: %s\n\n' "$MODES"
    } > "$report"
    for backend in $BACKENDS; do
        for mode in $MODES; do
            {
                printf '## backend=%s mode=%s driver=%s\n' "$backend" "$mode" "$driver"
                bin="out/$(basename "$driver" .c)_${mode}"
                # shellcheck disable=SC2086
                if ! audit_build "$backend" "$mode" "$XOF" "$driver" "$bin" $extra; then
                    printf 'BUILDFAIL backend=%s mode=%s\n' "$backend" "$mode"
                    exit 1
                fi
                run_rc=0
                "$backend/$bin" || run_rc=$?
                printf '\n'
                [ "$run_rc" = 0 ]
            } >> "$report" 2>&1 || status=FAIL
        done
    done
    printf 'OVERALL: %s\n' "$status" >> "$report"
    [ "$status" = PASS ]
}

overall=PASS
# The fault driver re-signs under corrupted keys; cap the signing retry loop low
# (-DSIGN_MAX_ITER) so a corrupted-sk run terminates fast (graceful-handling is
# what we assert; the real cap is SIGN_MAX_ITER=1000 in production).
run_group 'fault injection matrix' test/security_fault_injection.c "$FAULT_REPORT" \
    -DSIGN_MAX_ITER=12 || overall=FAIL
run_group 'mask fault matrix' test/test_mask_fault.c "$MASK_FAULT_REPORT" \
    -DSHUTTLE_TEST_MASK_FAULT_HOOK -Wl,--wrap=sample_y || overall=FAIL
run_group 'parser negative matrix' test/parser_negative.c "$PARSER_REPORT" || overall=FAIL

{
    printf '=== SHUTTLE security audit matrix ===\n'
    printf 'date_utc: '; date -u '+%Y-%m-%dT%H:%M:%SZ'
    printf 'backends: %s\n' "$BACKENDS"
    printf 'modes: %s\n' "$MODES"
    printf 'fault_report: %s\n' "$FAULT_REPORT"
    printf 'mask_fault_report: %s\n' "$MASK_FAULT_REPORT"
    printf 'parser_report: %s\n\n' "$PARSER_REPORT"
    for report in "$FAULT_REPORT" "$MASK_FAULT_REPORT" "$PARSER_REPORT"; do
        printf '## %s\n' "$report"
        tail -n 8 "$report"
        printf '\n'
    done
    printf 'OVERALL: %s\n' "$overall"
} > "$MATRIX_REPORT"
cat "$MATRIX_REPORT"
[ "$overall" = PASS ]
