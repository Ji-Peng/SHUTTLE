#!/bin/sh
# Full constant-time gate matrix (MANDATORY HARD GATE).  Two stages, both
# over gcc and clang:
#
# 1. Static object-code scan (tools/ct_scan.py) of every SHUTTLE
#    secret-handling object across {ref,avx2,avx512} x {128,256,512} x
#    {gcc,clang} x {-O2,-O3,-Os} x {ngcc,sha3}: forbidden variable-latency
#    mnemonics (div/idiv/gather/scatter/sqrt/cvt...), allowlisting only
#    documented public-length divisions / public SHAKE lane gathers, plus any
#    conditional jump inside code promised branch-free (ct.h and lines marked
#    "ct: no branch").
# 2. Dynamic taint (tools/ct_taint.py): keygen+sign+verify under Memcheck
#    with the secrets marked undefined, for {ref,avx2} x {gcc,clang} x
#    {-O2,-O3,-Os} x all modes x both XOFs; fails on any secret-dependent
#    conditional jump or memory address outside the reviewed allowlist.
#    Run twice: with the gate's default flags and with the submission
#    code-generation flags (no -fwrapv, -flto on the vectorized backend).
#    Needs valgrind; CT_TAINT=0 skips it (loudly).
set -eu
cd "$(dirname "$0")"
REPORT="${CT_SCAN_REPORT:-test/ct_scan_matrix.txt}"
rc=0
python3 tools/ct_scan.py \
  --strict-build \
  --backends "${CT_BACKENDS:-all}" \
  --modes "${CT_MODES:-all}" \
  --ccs "${CT_CCS:-gcc clang}" \
  --opts="${CT_OPTS:--O2 -O3 -Os}" \
  --xofs "${CT_XOFS:-ngcc sha3}" \
  --include-optional \
  --report "$REPORT" >/dev/null || rc=$?
tail -n 3 "$REPORT"
echo "ct_scan: report in $REPORT"
[ "$rc" -eq 0 ] || { echo "ct_scan: FAIL (see $REPORT)" >&2; exit "$rc"; }

if [ "${CT_TAINT:-1}" = 0 ]; then
  echo "ct_taint: SKIP (CT_TAINT=0)"
  exit 0
fi
TB=""
for b in ${CT_BACKENDS:-ref avx2}; do
  case "$b" in all) TB="ref avx2";; ref|avx2) TB="$TB $b";; esac
done
[ -n "$TB" ] || { echo "ct_taint: SKIP (no Valgrind-runnable backend selected)"; exit 0; }
MODES=${CT_MODES:-128 256 512}
[ "$MODES" = all ] && MODES="128 256 512"
python3 tools/ct_taint.py \
  --backends "$TB" \
  --modes "$MODES" \
  --ccs "${CT_CCS:-gcc clang}" \
  --opts="${CT_OPTS:--O2 -O3 -Os}" \
  --xofs "${CT_XOFS:-ngcc sha3}" \
  --report "${CT_TAINT_REPORT:-test/ct_taint_matrix.txt}"
# Same matrix with the code-generation flags of the submission packages
# (no -fwrapv; the vectorized packages are linked with -flto), so the
# binaries that are shipped are covered too.
exec python3 tools/ct_taint.py --submission-flags \
  --backends "$TB" \
  --modes "$MODES" \
  --ccs "${CT_CCS:-gcc clang}" \
  --opts="${CT_OPTS:--O2 -O3 -Os}" \
  --xofs "${CT_XOFS:-ngcc sha3}" \
  --report "${CT_TAINT_SUBMISSION_REPORT:-test/ct_taint_submission_matrix.txt}"
