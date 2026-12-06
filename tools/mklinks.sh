#!/bin/sh
# mklinks.sh - materialize the avx2/ and avx512/ backend trees by relative
# symlinking the SHARED scalar source from ref/, skipping the per-backend FORK
# set.
#
# ref/ is the single source of truth.  Each backend keeps as real files only
# its vector forks (see is_fork below), the per-qset vendored NTT asm
# directories (q15361n256/, q61441n512/, q59393n1024/), and the AVX-only /
# N-way XOF and SM3 files.  Everything else, including the NGCC infra
# (SIG_AlgorithmInstance.{c,h}, KAT_SIG.c, drng.{c,h}, auxfunc.{c,h},
# README.txt), is a relative symlink `../ref/<f>`.
#
# This script is IDEMPOTENT and re-runnable: it (re)creates only the symlinks
# for shared files that actually exist in ref/ right now and are not in the
# fork/skip set, and never clobbers a real (non-symlink) file in a backend dir.
# Re-running it picks up shared sources newly added to ref/.
#
# Run from anywhere:  sh tools/mklinks.sh   (or: cd tools && sh mklinks.sh)

set -eu

# Resolve the SHUTTLE root from this script's location (tools/..).
here=$(CDPATH= cd "$(dirname "$0")" && pwd)
root=$(CDPATH= cd "$here/.." && pwd)
ref="$root/ref"

# --- FORK / SKIP set: real files per backend, never symlinked from ref/. ---
# is_fork <filename> <backend>: true (return 0) iff <filename> is a real file
# in <backend>/ and must NOT be symlinked from ref/.  The vector forks carry
# width-specific kernels (sampler: RCDT scan and ExpandA reject/compaction;
# polyvec: N-way samplers; rounding: SIMD NTT commitment products; irs: SIMD
# transitions; poly/packing/sign: vectorized helpers), each guarded by the
# USE_AVX2_* / USE_AVX512_* switches and byte-exact to the scalar ref.
is_fork() {
    backend="$2"
    if [ "$backend" = "avx2" ] || [ "$backend" = "avx512" ]; then
        case "$1" in
        sampler.c | polyvec.c | rounding.c | irs.c | poly.c | packing.c | sign.c) return 0 ;;
        esac
    fi
    if [ "$backend" = "avx512" ]; then
        case "$1" in
        fips202.c | rans.c) return 0 ;;
        esac
    fi
    case "$1" in
    # Real per-backend fork: the namespace-tail-only config.h.
    config.h) return 0 ;;
    # The NTT shim has a per-backend FORK body (avx2/avx512 poly_ntt.c
    # hard-code the two asm signature families + signed canonicalization); the
    # scalar ref/poly_ntt.c is NOT symlinked into the backends.
    poly_ntt.c) return 0 ;;
    # AVX-only / N-way XOF files are real in the backend dirs.
    fips202x4.* | fips202x8.* | f1600x4.* | keccakf1600x8.* | ntt_avx_decls.h) return 0 ;;
    symmetric_avx2.* | symmetric_avx512.*) return 0 ;;
    auxfunc_avx2.* | auxfunc_avx512.* | drng_avx2.* | drng_avx512.*) return 0 ;;
    sm3_const.h | gen_sm3_const.py) return 0 ;;
    # Per-backend lane kernel of the SM3 XOF (ref/ keeps the scalar one).
    sm3_lanes.h) return 0 ;;
    # build/dir artifacts and the test dir are not symlinked file-by-file
    # (the per-qset NTT asm dirs q15361n256/ etc. are directories, skipped by
    # the `-f` regular-file test in link_into).
    Makefile | out | test | explore | .gitignore | README.md) return 0 ;;
    *) return 1 ;;
    esac
}

link_into() {
    backend="$1"
    dir="$root/$backend"
    mkdir -p "$dir"
    n=0
    for path in "$ref"/*; do
        f=$(basename "$path")
        # Only link regular files (skip directories like test/ out/).
        [ -f "$path" ] || continue
        if is_fork "$f" "$backend"; then
            continue
        fi
        target="../ref/$f"
        dest="$dir/$f"
        if [ -L "$dest" ]; then
            # already a symlink: refresh it (idempotent).
            ln -sf "$target" "$dest"
            n=$((n + 1))
        elif [ -e "$dest" ]; then
            # a REAL file lives here (a fork we didn't list, or stale): leave it.
            echo "  skip (real file present): $backend/$f"
        else
            ln -s "$target" "$dest"
            n=$((n + 1))
        fi
    done
    # Mirror the test/ source dir: backends build `test/<t>.c` (resolved in the
    # backend dir), so symlink each ref/test/*.c|*.h into <backend>/test/.  The
    # backends fork no test sources, so all of them are symlinked.
    if [ -d "$ref/test" ]; then
        mkdir -p "$dir/test"
        for tpath in "$ref"/test/*; do
            [ -f "$tpath" ] || continue
            tf=$(basename "$tpath")
            tdest="$dir/test/$tf"
            if [ -L "$tdest" ]; then
                ln -sf "../../ref/test/$tf" "$tdest"
            elif [ -e "$tdest" ]; then
                echo "  skip (real file present): $backend/test/$tf"
            else
                ln -s "../../ref/test/$tf" "$tdest"
            fi
        done
    fi
    echo "$backend: linked/refreshed $n shared file(s) + test/ from ref/"
}

link_into avx2
link_into avx512
echo "mklinks.sh: done"
