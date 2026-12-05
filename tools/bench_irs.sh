#!/bin/bash
# Build tools/bench_irs.c (SHA3 mode, all three sets) against one backend's
# irs.c.  Usage: tools/bench_irs.sh <avx512|avx2> <irs.c path> <out prefix> [cc]
# Writes <out prefix>_128/_256/_512.  Extra flags via EXTRA (e.g. EXTRA=-mavx512vnni).
set -e
be=$1; src=$(realpath "$2"); out=$(realpath -m "$3"); cc=${4:-gcc}
cd "$(dirname "$0")/../$be"
if [ "$be" = avx512 ]; then
    fl="-O3 -march=x86-64 -mavx2 -mtune=native -fomit-frame-pointer -std=c99 -Wall -mbmi2 -mpopcnt -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx512vbmi2 -mavx512vnni -DUSE_AVX512_NTT -DUSE_AVX512_SAMPLER -DUSE_AVX512_SHAKE8X -DUSE_AVX512_XOF_NWAY"
    nw="symmetric_avx512.c fips202x8.c keccakf1600x8.c"
else
    fl="-O3 -march=x86-64 -mavx2 -mtune=native -fomit-frame-pointer -std=c99 -Wall -mbmi2 -mpopcnt -mno-avx512f -DUSE_AVX2_NTT -DUSE_AVX2_SAMPLER -DUSE_AVX2_SHAKE4X -DUSE_AVX2_XOF_NWAY"
    nw="symmetric_avx2.c fips202x4.c f1600x4.S"
fi
for m in 128 256 512; do
    $cc $fl $EXTRA -I. -I../ref -I../ref/test -I../tools -DSHA3_MODE \
        -DSHUTTLE_MODE=$m -DIRS_SRC="\"$src\"" ../tools/bench_irs.c \
        sampler_u.c approx_exp.c approx_log.c reduce.c symmetric.c \
        fips202.c $nw -o "${out}_$m"
done
