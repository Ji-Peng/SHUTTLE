#!/usr/bin/env bash
# test/run_colink.sh -- Build all 9 static libraries (ref/avx2/avx512 x
# 128/256/512) and link them simultaneously with --whole-archive into one
# binary in both NGCC and SHA3 modes, then execute cross-backend sign/open.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CC="${CC:-gcc}"
TMPDIR_WORK="$(mktemp -d "${TMPDIR:-/tmp}/shuttle-colink.XXXXXX")"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

qset_for() {
    case "$1" in
        128) echo q15361n256 ;;
        256) echo q61441n512 ;;
        512) echo q59393n1024 ;;
    esac
}

SPINE=(sign.c polyvec.c sampler.c sampler_u.c irs.c rounding.c packing.c
       poly.c poly_ntt.c reduce.c rans.c approx_exp.c approx_log.c symmetric.c)

for xof in NGCC SHA3; do
    echo "=== co-link ($xof, CC=$CC) ==="
    libs=()
    for backend in ref avx2 avx512; do
        for mode in 128 256 512; do
            qs="$(qset_for "$mode")"
            bdir="$ROOT/$backend"
            odir="$TMPDIR_WORK/${xof}_${backend}_${mode}"
            mkdir -p "$odir"

            cflags=(-O2 -std=c99 -Wall -Wextra "-DSHUTTLE_MODE=$mode"
                    "-I$bdir" "-I$ROOT/ref" "-I$ROOT/tools")
            srcs=()
            for s in "${SPINE[@]}"; do
                srcs+=("$bdir/$s")
            done
            if [ "$xof" = "SHA3" ]; then
                cflags+=(-DSHA3_MODE)
                srcs+=("$bdir/fips202.c")
            else
                srcs+=("$bdir/sm3xof.c")
            fi

            case "$backend" in
                ref)
                    cflags+=("-I$ROOT/ref/ntt/$qs")
                    srcs+=("$ROOT/ref/ntt/$qs/ntt_ref.c")
                    ;;
                avx2)
                    cflags+=(-mavx2 -mbmi2 -mpopcnt
                             -DUSE_AVX2_NTT -DUSE_AVX2_SAMPLER -DUSE_AVX2_XOF_NWAY
                             "-I$bdir/$qs" "-I$ROOT/ref/ntt/$qs")
                    srcs+=("$bdir/$qs/ntt.S" "$bdir/$qs/ntt_consts.c"
                           "$ROOT/ref/ntt/$qs/ntt_ref.c"
                           "$bdir/symmetric_avx2.c")
                    if [ "$xof" = "SHA3" ]; then
                        srcs+=("$bdir/fips202x4.c" "$bdir/f1600x4.S")
                    else
                        srcs+=("$bdir/drng_avx2.c" "$bdir/auxfunc_avx2.c")
                    fi
                    ;;
                avx512)
                    cflags+=(-mavx512f -mavx512vl -mavx512bw -mavx512dq
                             -mavx512vbmi -mavx512vbmi2 -mavx512vnni
                             -mavx2 -mbmi2 -mpopcnt
                             -DUSE_AVX512_NTT -DUSE_AVX512_SAMPLER -DUSE_AVX512_XOF_NWAY
                             "-I$bdir/$qs" "-I$ROOT/ref/ntt/$qs")
                    srcs+=("$bdir/$qs/ntt_avx512.S" "$bdir/$qs/ntt_consts_avx512.c"
                           "$ROOT/ref/ntt/$qs/ntt_ref.c"
                           "$bdir/symmetric_avx512.c")
                    if [ "$xof" = "SHA3" ]; then
                        srcs+=("$bdir/fips202x8.c" "$bdir/keccakf1600x8.c")
                    else
                        srcs+=("$bdir/drng_avx512.c" "$bdir/auxfunc_avx512.c")
                    fi
                    ;;
            esac

            objs=()
            idx=0
            for src in "${srcs[@]}"; do
                obj="$odir/${idx}_$(basename "$src").o"
                "$CC" -c "${cflags[@]}" "$src" -o "$obj"
                objs+=("$obj")
                idx=$((idx + 1))
            done
            lib="$TMPDIR_WORK/libshuttle${mode}_${backend}_${xof}.a"
            ar rcs "$lib" "${objs[@]}"
            libs+=("$lib")
        done
    done

    bin="$TMPDIR_WORK/test_colink_${xof}"
    "$CC" -O2 -std=c99 -Wall -Wextra "$ROOT/test/test_colink.c" \
        -Wl,--whole-archive "${libs[@]}" -Wl,--no-whole-archive -o "$bin"
    "$bin"
done
