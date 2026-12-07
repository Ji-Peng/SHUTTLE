/*
 * fips202x8.c -- 8-way SHAKE128/SHAKE256 (AVX-512).
 *
 * Derived from the XKCP 8-way Keccak-f[1600] code path
 *   https://github.com/XKCP/XKCP .
 * The absorb does a gathered 64-bit XOR over the 8 input streams; the
 * squeeze extracts the rate lanes from each 128-bit sub-lane of the
 * __m512i state. The permutation is keccakf1600x8.c
 * (KeccakP1600times8_PermuteAll_24rounds).
 *
 * MODIFICATIONS: re-namespaced lithium_fips202x8_avx512_*; dropped the
 * dead main()/debug prints and the unused <stdio.h>/<string.h>
 * includes.
 */
#include "fips202x8.h"

#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "fips202.h"
#include "zeroize.h"

/* 8-way permutation from keccakf1600x8.c (AVX-512). */
#define KeccakF1600_StatePermute8x \
    FIPS202X8_NAMESPACE(KeccakP1600times8_PermuteAll_24rounds)
extern void KeccakF1600_StatePermute8x(__m512i *s);

#define KeccakF1600_StatePermute8x_and_1x \
    FIPS202X8_NAMESPACE(KeccakP1600times8_and_1x_PermuteAll_24rounds)
extern void KeccakF1600_StatePermute8x_and_1x(__m512i *s, uint64_t *g,
                                              uint64_t *tmp);

static inline uint64_t load_u64_le(const uint8_t *p)
{
    uint64_t w;
    memcpy(&w, p, sizeof w);
    return w;
}

static inline uint64_t load_tail_le(const uint8_t *p, size_t n)
{
    uint64_t w = 0;
    size_t b;
    for (b = 0; b < n; ++b)
        w |= (uint64_t)p[b] << (8 * b);
    return w;
}

static inline __m512i load8_u64(const uint8_t *in0, const uint8_t *in1,
                                const uint8_t *in2, const uint8_t *in3,
                                const uint8_t *in4, const uint8_t *in5,
                                const uint8_t *in6, const uint8_t *in7,
                                size_t pos)
{
    return _mm512_set_epi64((long long)load_u64_le(in7 + pos),
                            (long long)load_u64_le(in6 + pos),
                            (long long)load_u64_le(in5 + pos),
                            (long long)load_u64_le(in4 + pos),
                            (long long)load_u64_le(in3 + pos),
                            (long long)load_u64_le(in2 + pos),
                            (long long)load_u64_le(in1 + pos),
                            (long long)load_u64_le(in0 + pos));
}

static void keccakx8_absorb_once(__m512i s[25], unsigned int r,
                                 const uint8_t *in0, const uint8_t *in1,
                                 const uint8_t *in2, const uint8_t *in3,
                                 const uint8_t *in4, const uint8_t *in5,
                                 const uint8_t *in6, const uint8_t *in7,
                                 size_t inlen, uint8_t p)
{
    size_t i;
    size_t pos = 0;
    __m512i t;

    for (i = 0; i < 25; ++i)
        s[i] = _mm512_setzero_si512();

    while (inlen >= r) {
        for (i = 0; i < r / 8; ++i) {
            t = load8_u64(in0, in1, in2, in3, in4, in5, in6, in7, pos);
            s[i] = _mm512_xor_si512(s[i], t);
            pos += 8;
        }
        inlen -= r;
        KeccakF1600_StatePermute8x(s);
    }

    for (i = 0; i < inlen / 8; ++i) {
        t = load8_u64(in0, in1, in2, in3, in4, in5, in6, in7, pos);
        s[i] = _mm512_xor_si512(s[i], t);
        pos += 8;
    }
    inlen -= 8 * i;

    if (inlen) {
        t = _mm512_set_epi64((long long)load_tail_le(in7 + pos, inlen),
                             (long long)load_tail_le(in6 + pos, inlen),
                             (long long)load_tail_le(in5 + pos, inlen),
                             (long long)load_tail_le(in4 + pos, inlen),
                             (long long)load_tail_le(in3 + pos, inlen),
                             (long long)load_tail_le(in2 + pos, inlen),
                             (long long)load_tail_le(in1 + pos, inlen),
                             (long long)load_tail_le(in0 + pos, inlen));
        s[i] = _mm512_xor_si512(s[i], t);
    }

    t = _mm512_set1_epi64((long long)((uint64_t)p << (8 * inlen)));
    s[i] = _mm512_xor_si512(s[i], t);
    t = _mm512_set1_epi64((long long)(1ULL << 63));
    s[r / 8 - 1] = _mm512_xor_si512(s[r / 8 - 1], t);
}

/* In-register 8x8 64-bit transpose: writes 64 bytes (words 0..7 of one
 * Keccak rate chunk) to each of o0..o7 via 64-byte ZMM stores. */
static inline void transpose8x8_store64(
    uint8_t *o0, uint8_t *o1, uint8_t *o2, uint8_t *o3, uint8_t *o4,
    uint8_t *o5, uint8_t *o6, uint8_t *o7, __m512i r0, __m512i r1,
    __m512i r2, __m512i r3, __m512i r4, __m512i r5, __m512i r6, __m512i r7)
{
    __m512i t0 = _mm512_unpacklo_epi64(r0, r1);
    __m512i t1 = _mm512_unpackhi_epi64(r0, r1);
    __m512i t2 = _mm512_unpacklo_epi64(r2, r3);
    __m512i t3 = _mm512_unpackhi_epi64(r2, r3);
    __m512i t4 = _mm512_unpacklo_epi64(r4, r5);
    __m512i t5 = _mm512_unpackhi_epi64(r4, r5);
    __m512i t6 = _mm512_unpacklo_epi64(r6, r7);
    __m512i t7 = _mm512_unpackhi_epi64(r6, r7);

    __m512i u0 = _mm512_shuffle_i64x2(t0, t2, 0x88);
    __m512i u1 = _mm512_shuffle_i64x2(t1, t3, 0x88);
    __m512i u2 = _mm512_shuffle_i64x2(t0, t2, 0xdd);
    __m512i u3 = _mm512_shuffle_i64x2(t1, t3, 0xdd);
    __m512i u4 = _mm512_shuffle_i64x2(t4, t6, 0x88);
    __m512i u5 = _mm512_shuffle_i64x2(t5, t7, 0x88);
    __m512i u6 = _mm512_shuffle_i64x2(t4, t6, 0xdd);
    __m512i u7 = _mm512_shuffle_i64x2(t5, t7, 0xdd);

    _mm512_storeu_si512((void *)o0, _mm512_shuffle_i64x2(u0, u4, 0x88));
    _mm512_storeu_si512((void *)o1, _mm512_shuffle_i64x2(u1, u5, 0x88));
    _mm512_storeu_si512((void *)o4, _mm512_shuffle_i64x2(u0, u4, 0xdd));
    _mm512_storeu_si512((void *)o5, _mm512_shuffle_i64x2(u1, u5, 0xdd));
    _mm512_storeu_si512((void *)o2, _mm512_shuffle_i64x2(u2, u6, 0x88));
    _mm512_storeu_si512((void *)o3, _mm512_shuffle_i64x2(u3, u7, 0x88));
    _mm512_storeu_si512((void *)o6, _mm512_shuffle_i64x2(u2, u6, 0xdd));
    _mm512_storeu_si512((void *)o7, _mm512_shuffle_i64x2(u3, u7, 0xdd));
}

/* Transpose 4 words x 8 lanes -> 32-byte YMM stores to each of o0..o7. */
static inline void transpose4x8_store32(uint8_t *o0, uint8_t *o1,
                                        uint8_t *o2, uint8_t *o3,
                                        uint8_t *o4, uint8_t *o5,
                                        uint8_t *o6, uint8_t *o7,
                                        __m512i r0, __m512i r1, __m512i r2,
                                        __m512i r3)
{
    __m512i t0 = _mm512_unpacklo_epi64(r0, r1);
    __m512i t1 = _mm512_unpackhi_epi64(r0, r1);
    __m512i t2 = _mm512_unpacklo_epi64(r2, r3);
    __m512i t3 = _mm512_unpackhi_epi64(r2, r3);
    __m256i a0 = _mm512_castsi512_si256(t0);
    __m256i a2 = _mm512_castsi512_si256(t2);
    __m256i b0 = _mm512_extracti64x4_epi64(t0, 1);
    __m256i b2 = _mm512_extracti64x4_epi64(t2, 1);
    __m256i a1 = _mm512_castsi512_si256(t1);
    __m256i a3 = _mm512_castsi512_si256(t3);
    __m256i b1 = _mm512_extracti64x4_epi64(t1, 1);
    __m256i b3 = _mm512_extracti64x4_epi64(t3, 1);

    _mm256_storeu_si256((__m256i_u *)o0,
                        _mm256_permute2x128_si256(a0, a2, 0x20));
    _mm256_storeu_si256((__m256i_u *)o2,
                        _mm256_permute2x128_si256(a0, a2, 0x31));
    _mm256_storeu_si256((__m256i_u *)o4,
                        _mm256_permute2x128_si256(b0, b2, 0x20));
    _mm256_storeu_si256((__m256i_u *)o6,
                        _mm256_permute2x128_si256(b0, b2, 0x31));
    _mm256_storeu_si256((__m256i_u *)o1,
                        _mm256_permute2x128_si256(a1, a3, 0x20));
    _mm256_storeu_si256((__m256i_u *)o3,
                        _mm256_permute2x128_si256(a1, a3, 0x31));
    _mm256_storeu_si256((__m256i_u *)o5,
                        _mm256_permute2x128_si256(b1, b3, 0x20));
    _mm256_storeu_si256((__m256i_u *)o7,
                        _mm256_permute2x128_si256(b1, b3, 0x31));
}

static inline void store1x8_u64(uint8_t *o0, uint8_t *o1, uint8_t *o2,
                                uint8_t *o3, uint8_t *o4, uint8_t *o5,
                                uint8_t *o6, uint8_t *o7, const __m512i *v)
{
    const uint8_t *p = (const uint8_t *)v;
    memcpy(o0, p + 0, 8);
    memcpy(o1, p + 8, 8);
    memcpy(o2, p + 16, 8);
    memcpy(o3, p + 24, 8);
    memcpy(o4, p + 32, 8);
    memcpy(o5, p + 40, 8);
    memcpy(o6, p + 48, 8);
    memcpy(o7, p + 56, 8);
}

static void keccakx8_squeezeblocks(uint8_t *out0, uint8_t *out1,
                                   uint8_t *out2, uint8_t *out3,
                                   uint8_t *out4, uint8_t *out5,
                                   uint8_t *out6, uint8_t *out7,
                                   size_t nblocks, unsigned int r,
                                   __m512i s[25])
{
    while (nblocks > 0) {
        KeccakF1600_StatePermute8x(s);
        transpose8x8_store64(out0, out1, out2, out3, out4, out5, out6,
                             out7, s[0], s[1], s[2], s[3], s[4], s[5],
                             s[6], s[7]);
        transpose8x8_store64(out0 + 64, out1 + 64, out2 + 64, out3 + 64,
                             out4 + 64, out5 + 64, out6 + 64, out7 + 64,
                             s[8], s[9], s[10], s[11], s[12], s[13], s[14],
                             s[15]);
        if (r == SHAKE256_RATE) {
            store1x8_u64(out0 + 128, out1 + 128, out2 + 128, out3 + 128,
                         out4 + 128, out5 + 128, out6 + 128, out7 + 128,
                         &s[16]);
        } else {
            transpose4x8_store32(out0 + 128, out1 + 128, out2 + 128,
                                 out3 + 128, out4 + 128, out5 + 128,
                                 out6 + 128, out7 + 128, s[16], s[17],
                                 s[18], s[19]);
            store1x8_u64(out0 + 160, out1 + 160, out2 + 160, out3 + 160,
                         out4 + 160, out5 + 160, out6 + 160, out7 + 160,
                         &s[20]);
        }
        out0 += r;
        out1 += r;
        out2 += r;
        out3 += r;
        out4 += r;
        out5 += r;
        out6 += r;
        out7 += r;
        --nblocks;
    }
}

void shake128x8_absorb_once(keccakx8_state *state, const uint8_t *in0,
                            const uint8_t *in1, const uint8_t *in2,
                            const uint8_t *in3, const uint8_t *in4,
                            const uint8_t *in5, const uint8_t *in6,
                            const uint8_t *in7, size_t inlen)
{
    keccakx8_absorb_once(state->s, SHAKE128_RATE, in0, in1, in2, in3, in4,
                         in5, in6, in7, inlen, 0x1F);
}

void shake128x8_squeezeblocks(uint8_t *out0, uint8_t *out1, uint8_t *out2,
                              uint8_t *out3, uint8_t *out4, uint8_t *out5,
                              uint8_t *out6, uint8_t *out7, size_t nblocks,
                              keccakx8_state *state)
{
    keccakx8_squeezeblocks(out0, out1, out2, out3, out4, out5, out6, out7,
                           nblocks, SHAKE128_RATE, state->s);
}

void shake256x8_absorb_once(keccakx8_state *state, const uint8_t *in0,
                            const uint8_t *in1, const uint8_t *in2,
                            const uint8_t *in3, const uint8_t *in4,
                            const uint8_t *in5, const uint8_t *in6,
                            const uint8_t *in7, size_t inlen)
{
    keccakx8_absorb_once(state->s, SHAKE256_RATE, in0, in1, in2, in3, in4,
                         in5, in6, in7, inlen, 0x1F);
}

void shake256x8_squeezeblocks(uint8_t *out0, uint8_t *out1, uint8_t *out2,
                              uint8_t *out3, uint8_t *out4, uint8_t *out5,
                              uint8_t *out6, uint8_t *out7, size_t nblocks,
                              keccakx8_state *state)
{
    keccakx8_squeezeblocks(out0, out1, out2, out3, out4, out5, out6, out7,
                           nblocks, SHAKE256_RATE, state->s);
}

void shake128x8_squeezeblock_contig(uint8_t *dst, keccakx8_state *state)
{
    __m512i *s = state->s;
    KeccakF1600_StatePermute8x(s);
    transpose8x8_store64(dst + 0 * SHAKE128_RATE, dst + 1 * SHAKE128_RATE,
                         dst + 2 * SHAKE128_RATE, dst + 3 * SHAKE128_RATE,
                         dst + 4 * SHAKE128_RATE, dst + 5 * SHAKE128_RATE,
                         dst + 6 * SHAKE128_RATE, dst + 7 * SHAKE128_RATE,
                         s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]);
    transpose8x8_store64(
        dst + 0 * SHAKE128_RATE + 64, dst + 1 * SHAKE128_RATE + 64,
        dst + 2 * SHAKE128_RATE + 64, dst + 3 * SHAKE128_RATE + 64,
        dst + 4 * SHAKE128_RATE + 64, dst + 5 * SHAKE128_RATE + 64,
        dst + 6 * SHAKE128_RATE + 64, dst + 7 * SHAKE128_RATE + 64, s[8],
        s[9], s[10], s[11], s[12], s[13], s[14], s[15]);
    transpose4x8_store32(
        dst + 0 * SHAKE128_RATE + 128, dst + 1 * SHAKE128_RATE + 128,
        dst + 2 * SHAKE128_RATE + 128, dst + 3 * SHAKE128_RATE + 128,
        dst + 4 * SHAKE128_RATE + 128, dst + 5 * SHAKE128_RATE + 128,
        dst + 6 * SHAKE128_RATE + 128, dst + 7 * SHAKE128_RATE + 128,
        s[16], s[17], s[18], s[19]);
    store1x8_u64(
        dst + 0 * SHAKE128_RATE + 160, dst + 1 * SHAKE128_RATE + 160,
        dst + 2 * SHAKE128_RATE + 160, dst + 3 * SHAKE128_RATE + 160,
        dst + 4 * SHAKE128_RATE + 160, dst + 5 * SHAKE128_RATE + 160,
        dst + 6 * SHAKE128_RATE + 160, dst + 7 * SHAKE128_RATE + 160,
        &s[20]);
}

void shake256x8_squeezeblock_contig(uint8_t *dst, keccakx8_state *state)
{
    __m512i *s = state->s;
    KeccakF1600_StatePermute8x(s);
    transpose8x8_store64(dst + 0 * SHAKE256_RATE, dst + 1 * SHAKE256_RATE,
                         dst + 2 * SHAKE256_RATE, dst + 3 * SHAKE256_RATE,
                         dst + 4 * SHAKE256_RATE, dst + 5 * SHAKE256_RATE,
                         dst + 6 * SHAKE256_RATE, dst + 7 * SHAKE256_RATE,
                         s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7]);
    transpose8x8_store64(
        dst + 0 * SHAKE256_RATE + 64, dst + 1 * SHAKE256_RATE + 64,
        dst + 2 * SHAKE256_RATE + 64, dst + 3 * SHAKE256_RATE + 64,
        dst + 4 * SHAKE256_RATE + 64, dst + 5 * SHAKE256_RATE + 64,
        dst + 6 * SHAKE256_RATE + 64, dst + 7 * SHAKE256_RATE + 64, s[8],
        s[9], s[10], s[11], s[12], s[13], s[14], s[15]);
    store1x8_u64(
        dst + 0 * SHAKE256_RATE + 128, dst + 1 * SHAKE256_RATE + 128,
        dst + 2 * SHAKE256_RATE + 128, dst + 3 * SHAKE256_RATE + 128,
        dst + 4 * SHAKE256_RATE + 128, dst + 5 * SHAKE256_RATE + 128,
        dst + 6 * SHAKE256_RATE + 128, dst + 7 * SHAKE256_RATE + 128,
        &s[16]);
}

void shake128x8_squeezeblock_strided_and_1x(uint8_t *dst, size_t stride,
                                            keccakx8_state *state8,
                                            uint64_t state1[25],
                                            uint64_t tmp1[25])
{
    __m512i *s = state8->s;
    uint8_t *o0, *o1, *o2, *o3, *o4, *o5, *o6, *o7;

    KeccakF1600_StatePermute8x_and_1x(s, state1, tmp1);
    o0 = dst;
    o1 = o0 + stride;
    o2 = o1 + stride;
    o3 = o2 + stride;
    o4 = o3 + stride;
    o5 = o4 + stride;
    o6 = o5 + stride;
    o7 = o6 + stride;
    transpose8x8_store64(o0, o1, o2, o3, o4, o5, o6, o7, s[0], s[1], s[2],
                         s[3], s[4], s[5], s[6], s[7]);
    transpose8x8_store64(o0 + 64, o1 + 64, o2 + 64, o3 + 64, o4 + 64,
                         o5 + 64, o6 + 64, o7 + 64, s[8], s[9], s[10],
                         s[11], s[12], s[13], s[14], s[15]);
    transpose4x8_store32(o0 + 128, o1 + 128, o2 + 128, o3 + 128, o4 + 128,
                         o5 + 128, o6 + 128, o7 + 128, s[16], s[17], s[18],
                         s[19]);
    store1x8_u64(o0 + 160, o1 + 160, o2 + 160, o3 + 160, o4 + 160,
                 o5 + 160, o6 + 160, o7 + 160, &s[20]);
}

void shake128x8(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                uint8_t *out4, uint8_t *out5, uint8_t *out6, uint8_t *out7,
                size_t outlen, const uint8_t *in0, const uint8_t *in1,
                const uint8_t *in2, const uint8_t *in3, const uint8_t *in4,
                const uint8_t *in5, const uint8_t *in6, const uint8_t *in7,
                size_t inlen)
{
    unsigned int i;
    size_t nblocks = outlen / SHAKE128_RATE;
    uint8_t t[8][SHAKE128_RATE];
    keccakx8_state state;

    shake128x8_absorb_once(&state, in0, in1, in2, in3, in4, in5, in6, in7,
                           inlen);
    shake128x8_squeezeblocks(out0, out1, out2, out3, out4, out5, out6,
                             out7, nblocks, &state);

    out0 += nblocks * SHAKE128_RATE;
    out1 += nblocks * SHAKE128_RATE;
    out2 += nblocks * SHAKE128_RATE;
    out3 += nblocks * SHAKE128_RATE;
    out4 += nblocks * SHAKE128_RATE;
    out5 += nblocks * SHAKE128_RATE;
    out6 += nblocks * SHAKE128_RATE;
    out7 += nblocks * SHAKE128_RATE;
    outlen -= nblocks * SHAKE128_RATE;

    if (outlen) {
        shake128x8_squeezeblocks(t[0], t[1], t[2], t[3], t[4], t[5], t[6],
                                 t[7], 1, &state);
        for (i = 0; i < outlen; ++i) {
            out0[i] = t[0][i];
            out1[i] = t[1][i];
            out2[i] = t[2][i];
            out3[i] = t[3][i];
            out4[i] = t[4][i];
            out5[i] = t[5][i];
            out6[i] = t[6][i];
            out7[i] = t[7][i];
        }
        shuttle_zeroize(t, sizeof(t));
    }
    shuttle_zeroize(&state, sizeof(state));
}

void shake256x8(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                uint8_t *out4, uint8_t *out5, uint8_t *out6, uint8_t *out7,
                size_t outlen, const uint8_t *in0, const uint8_t *in1,
                const uint8_t *in2, const uint8_t *in3, const uint8_t *in4,
                const uint8_t *in5, const uint8_t *in6, const uint8_t *in7,
                size_t inlen)
{
    unsigned int i;
    size_t nblocks = outlen / SHAKE256_RATE;
    uint8_t t[8][SHAKE256_RATE];
    keccakx8_state state;

    shake256x8_absorb_once(&state, in0, in1, in2, in3, in4, in5, in6, in7,
                           inlen);
    shake256x8_squeezeblocks(out0, out1, out2, out3, out4, out5, out6,
                             out7, nblocks, &state);

    out0 += nblocks * SHAKE256_RATE;
    out1 += nblocks * SHAKE256_RATE;
    out2 += nblocks * SHAKE256_RATE;
    out3 += nblocks * SHAKE256_RATE;
    out4 += nblocks * SHAKE256_RATE;
    out5 += nblocks * SHAKE256_RATE;
    out6 += nblocks * SHAKE256_RATE;
    out7 += nblocks * SHAKE256_RATE;
    outlen -= nblocks * SHAKE256_RATE;

    if (outlen) {
        shake256x8_squeezeblocks(t[0], t[1], t[2], t[3], t[4], t[5], t[6],
                                 t[7], 1, &state);
        for (i = 0; i < outlen; ++i) {
            out0[i] = t[0][i];
            out1[i] = t[1][i];
            out2[i] = t[2][i];
            out3[i] = t[3][i];
            out4[i] = t[4][i];
            out5[i] = t[5][i];
            out6[i] = t[6][i];
            out7[i] = t[7][i];
        }
        shuttle_zeroize(t, sizeof(t));
    }
    shuttle_zeroize(&state, sizeof(state));
}

static inline uint64_t load_le64_u(const uint8_t *p)
{
    uint64_t v;
    memcpy(&v, p, sizeof v);
    return v;
}

static inline void transpose4x4_ymm(__m256i r0, __m256i r1, __m256i r2,
                                    __m256i r3, __m256i *o0, __m256i *o1,
                                    __m256i *o2, __m256i *o3)
{
    __m256i t0 = _mm256_unpacklo_epi64(r0, r1);
    __m256i t1 = _mm256_unpackhi_epi64(r0, r1);
    __m256i t2 = _mm256_unpacklo_epi64(r2, r3);
    __m256i t3 = _mm256_unpackhi_epi64(r2, r3);
    *o0 = _mm256_permute2x128_si256(t0, t2, 0x20);
    *o1 = _mm256_permute2x128_si256(t1, t3, 0x20);
    *o2 = _mm256_permute2x128_si256(t0, t2, 0x31);
    *o3 = _mm256_permute2x128_si256(t1, t3, 0x31);
}

static inline void absorb_lo4_4words(__m512i s[25], size_t w,
                                     const uint8_t *p0, const uint8_t *p1,
                                     const uint8_t *p2, const uint8_t *p3)
{
    __m256i o0, o1, o2, o3;
    transpose4x4_ymm(_mm256_loadu_si256((const __m256i_u *)p0),
                     _mm256_loadu_si256((const __m256i_u *)p1),
                     _mm256_loadu_si256((const __m256i_u *)p2),
                     _mm256_loadu_si256((const __m256i_u *)p3), &o0, &o1,
                     &o2, &o3);
    s[w + 0] = _mm512_xor_si512(s[w + 0], _mm512_zextsi256_si512(o0));
    s[w + 1] = _mm512_xor_si512(s[w + 1], _mm512_zextsi256_si512(o1));
    s[w + 2] = _mm512_xor_si512(s[w + 2], _mm512_zextsi256_si512(o2));
    s[w + 3] = _mm512_xor_si512(s[w + 3], _mm512_zextsi256_si512(o3));
}

static inline void extract_lo4_bytes(uint8_t *o0, uint8_t *o1, uint8_t *o2,
                                     uint8_t *o3, size_t nbytes,
                                     const __m512i s[25])
{
    size_t nwords = nbytes >> 3;
    size_t tail = nbytes & 7u;
    size_t w = 0;

    for (; w + 4 <= nwords; w += 4) {
        __m256i v0, v1, v2, v3;
        transpose4x4_ymm(_mm512_castsi512_si256(s[w + 0]),
                         _mm512_castsi512_si256(s[w + 1]),
                         _mm512_castsi512_si256(s[w + 2]),
                         _mm512_castsi512_si256(s[w + 3]), &v0, &v1, &v2,
                         &v3);
        _mm256_storeu_si256((__m256i_u *)(o0 + 8 * w), v0);
        _mm256_storeu_si256((__m256i_u *)(o1 + 8 * w), v1);
        _mm256_storeu_si256((__m256i_u *)(o2 + 8 * w), v2);
        _mm256_storeu_si256((__m256i_u *)(o3 + 8 * w), v3);
    }
    for (; w < nwords; ++w) {
        const uint8_t *p = (const uint8_t *)&s[w];
        memcpy(o0 + 8 * w, p + 0, 8);
        memcpy(o1 + 8 * w, p + 8, 8);
        memcpy(o2 + 8 * w, p + 16, 8);
        memcpy(o3 + 8 * w, p + 24, 8);
    }
    if (tail) {
        const uint8_t *p = (const uint8_t *)&s[nwords];
        memcpy(o0 + 8 * nwords, p + 0, tail);
        memcpy(o1 + 8 * nwords, p + 8, tail);
        memcpy(o2 + 8 * nwords, p + 16, tail);
        memcpy(o3 + 8 * nwords, p + 24, tail);
    }
}

static inline void extract_hi4_bytes(uint8_t *o0, uint8_t *o1, uint8_t *o2,
                                     uint8_t *o3, size_t nbytes,
                                     const __m512i s[25])
{
    size_t nwords = nbytes >> 3;
    size_t tail = nbytes & 7u;
    size_t w = 0;

    for (; w + 4 <= nwords; w += 4) {
        __m256i v0, v1, v2, v3;
        transpose4x4_ymm(_mm512_extracti64x4_epi64(s[w + 0], 1),
                         _mm512_extracti64x4_epi64(s[w + 1], 1),
                         _mm512_extracti64x4_epi64(s[w + 2], 1),
                         _mm512_extracti64x4_epi64(s[w + 3], 1), &v0, &v1,
                         &v2, &v3);
        _mm256_storeu_si256((__m256i_u *)(o0 + 8 * w), v0);
        _mm256_storeu_si256((__m256i_u *)(o1 + 8 * w), v1);
        _mm256_storeu_si256((__m256i_u *)(o2 + 8 * w), v2);
        _mm256_storeu_si256((__m256i_u *)(o3 + 8 * w), v3);
    }
    for (; w < nwords; ++w) {
        const uint8_t *p = (const uint8_t *)&s[w];
        memcpy(o0 + 8 * w, p + 32, 8);
        memcpy(o1 + 8 * w, p + 40, 8);
        memcpy(o2 + 8 * w, p + 48, 8);
        memcpy(o3 + 8 * w, p + 56, 8);
    }
    if (tail) {
        const uint8_t *p = (const uint8_t *)&s[nwords];
        memcpy(o0 + 8 * nwords, p + 32, tail);
        memcpy(o1 + 8 * nwords, p + 40, tail);
        memcpy(o2 + 8 * nwords, p + 48, tail);
        memcpy(o3 + 8 * nwords, p + 56, tail);
    }
}

/* Fused 8-way SHAKE256: lanes 0..3 compute the four HashCh tree leaves
 *   SHAKE256(ch_leaf_tag || LE8(i) || ch_in[i*ch_chunk .. +ch_chunk),
 *            ch_diglen)
 * while lanes 4..7 compute the four IRS coin lanes
 *   SHAKE256(irs_tag || seed_y[0..seed_y_len) || LE16(i),
 *            irs_lane_bytes).
 * Preconditions (enforced below via abort()):
 *   ch_diglen <= SHAKE256_RATE, ch_chunk >= SHAKE256_RATE - 2,
 *   (seed_y_len % 8) == 0, and 3 + seed_y_len < SHAKE256_RATE. */
void shake256_hash_ch_and_irs_x8(uint8_t *const ch_dig[4],
                                 size_t ch_diglen, uint8_t ch_leaf_tag,
                                 const uint8_t *ch_in, size_t ch_chunk,
                                 uint8_t *irs_coins, size_t irs_lane_bytes,
                                 uint8_t irs_tag, const uint8_t *seed_y,
                                 size_t seed_y_len)
{
    keccakx8_state st;
    const uint8_t *in0 = ch_in;
    const uint8_t *in1 = ch_in + ch_chunk;
    const uint8_t *in2 = ch_in + 2 * ch_chunk;
    const uint8_t *in3 = ch_in + 3 * ch_chunk;
    uint8_t *irs0 = irs_coins;
    uint8_t *irs1 = irs_coins + irs_lane_bytes;
    uint8_t *irs2 = irs_coins + 2 * irs_lane_bytes;
    uint8_t *irs3 = irs_coins + 3 * irs_lane_bytes;
    const __m512i zero = _mm512_setzero_si512();
    const size_t seed_words = seed_y_len >> 3;
    const size_t irs_words = seed_words + 1;
    size_t in_off, ch_rem, irs_off = 0, irs_rem = irs_lane_bytes;
    size_t w;

    if (ch_diglen > SHAKE256_RATE || ch_chunk < SHAKE256_RATE - 2 ||
        (seed_y_len & 7u) != 0 || 3 + seed_y_len >= SHAKE256_RATE) {
        abort();
    }

    /* Broadcast-absorb IRS input block (irs_tag || seed_y || LE16(i) ||
     * 0x1F) directly into lanes 4..7 without a staging buffer or gather.
     */
    if (seed_words == 0) {
        st.s[0] = _mm512_maskz_set1_epi64(
            0xF0u,
            (long long)((uint64_t)irs_tag | (UINT64_C(0x1F) << 24)));
    } else {
        st.s[0] = _mm512_maskz_set1_epi64(
            0xF0u,
            (long long)((uint64_t)irs_tag | (load_le64_u(seed_y) << 8)));
        for (w = 1; w < seed_words; ++w) {
            st.s[w] = _mm512_maskz_set1_epi64(
                0xF0u, (long long)load_le64_u(seed_y + 8 * w - 1));
        }
        st.s[seed_words] = _mm512_maskz_set1_epi64(
            0xF0u, (long long)((uint64_t)seed_y[seed_y_len - 1] |
                               (UINT64_C(0x1F) << 24)));
    }
    st.s[seed_words] = _mm512_or_si512(
        st.s[seed_words], _mm512_set_epi64(3LL << 8, 2LL << 8, 1LL << 8,
                                           0LL, 0LL, 0LL, 0LL, 0LL));
    for (w = irs_words; w < SHAKE256_RATE / 8 - 1; ++w)
        st.s[w] = zero;
    if (irs_words == SHAKE256_RATE / 8) {
        st.s[SHAKE256_RATE / 8 - 1] = _mm512_or_si512(
            st.s[SHAKE256_RATE / 8 - 1],
            _mm512_maskz_set1_epi64(0xF0u, (long long)(1ULL << 63)));
    } else {
        st.s[SHAKE256_RATE / 8 - 1] =
            _mm512_maskz_set1_epi64(0xF0u, (long long)(1ULL << 63));
    }
    for (w = SHAKE256_RATE / 8; w < 25; ++w)
        st.s[w] = zero;

    /* Block 0 of HashCh leaves (2-byte prefix + first 134 B of each
     * chunk). */
    {
        uint64_t v0 = (uint64_t)ch_leaf_tag | (load_le64_u(in0) << 16);
        uint64_t v1 =
            (uint64_t)ch_leaf_tag | (1ULL << 8) | (load_le64_u(in1) << 16);
        uint64_t v2 =
            (uint64_t)ch_leaf_tag | (2ULL << 8) | (load_le64_u(in2) << 16);
        uint64_t v3 =
            (uint64_t)ch_leaf_tag | (3ULL << 8) | (load_le64_u(in3) << 16);
        st.s[0] = _mm512_xor_si512(
            st.s[0], _mm512_zextsi256_si512(
                         _mm256_set_epi64x((long long)v3, (long long)v2,
                                           (long long)v1, (long long)v0)));
    }
    for (w = 1; w < SHAKE256_RATE / 8; w += 4) {
        absorb_lo4_4words(st.s, w, in0 + 8 * w - 2, in1 + 8 * w - 2,
                          in2 + 8 * w - 2, in3 + 8 * w - 2);
    }
    KeccakF1600_StatePermute8x(st.s);
    if (irs_rem) {
        size_t take =
            irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
        extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off, irs2 + irs_off,
                          irs3 + irs_off, take, st.s);
        irs_off += take;
        irs_rem -= take;
    }

    in_off = SHAKE256_RATE - 2;
    ch_rem = ch_chunk - (SHAKE256_RATE - 2);

    /* Remaining full absorb blocks of HashCh leaves. */
    while (ch_rem >= SHAKE256_RATE) {
        for (w = 0; w < 16; w += 4) {
            absorb_lo4_4words(st.s, w, in0 + in_off + 8 * w,
                              in1 + in_off + 8 * w, in2 + in_off + 8 * w,
                              in3 + in_off + 8 * w);
        }
        {
            __m256i v = _mm256_set_epi64x(
                (long long)load_le64_u(in3 + in_off + 128),
                (long long)load_le64_u(in2 + in_off + 128),
                (long long)load_le64_u(in1 + in_off + 128),
                (long long)load_le64_u(in0 + in_off + 128));
            st.s[16] =
                _mm512_xor_si512(st.s[16], _mm512_zextsi256_si512(v));
        }
        KeccakF1600_StatePermute8x(st.s);
        if (irs_rem) {
            size_t take =
                irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
            extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off,
                              irs2 + irs_off, irs3 + irs_off, take, st.s);
            irs_off += take;
            irs_rem -= take;
        }
        in_off += SHAKE256_RATE;
        ch_rem -= SHAKE256_RATE;
    }

    /* Final partial block + SHAKE256 padding of HashCh leaves (lanes
     * 0..3). */
    {
        size_t nwords = ch_rem >> 3;
        size_t tail = ch_rem & 7u;
        uint64_t t0 = 0, t1 = 0, t2 = 0, t3 = 0;
        w = 0;
        for (; w + 4 <= nwords; w += 4) {
            absorb_lo4_4words(st.s, w, in0 + in_off + 8 * w,
                              in1 + in_off + 8 * w, in2 + in_off + 8 * w,
                              in3 + in_off + 8 * w);
        }
        for (; w < nwords; ++w) {
            __m256i v = _mm256_set_epi64x(
                (long long)load_le64_u(in3 + in_off + 8 * w),
                (long long)load_le64_u(in2 + in_off + 8 * w),
                (long long)load_le64_u(in1 + in_off + 8 * w),
                (long long)load_le64_u(in0 + in_off + 8 * w));
            st.s[w] = _mm512_xor_si512(st.s[w], _mm512_zextsi256_si512(v));
        }
        if (tail) {
            memcpy(&t0, in0 + in_off + 8 * nwords, tail);
            memcpy(&t1, in1 + in_off + 8 * nwords, tail);
            memcpy(&t2, in2 + in_off + 8 * nwords, tail);
            memcpy(&t3, in3 + in_off + 8 * nwords, tail);
        }
        {
            uint64_t pad = 0x1FULL << (8 * tail);
            __m256i v = _mm256_set_epi64x(
                (long long)(t3 | pad), (long long)(t2 | pad),
                (long long)(t1 | pad), (long long)(t0 | pad));
            st.s[nwords] =
                _mm512_xor_si512(st.s[nwords], _mm512_zextsi256_si512(v));
        }
        st.s[SHAKE256_RATE / 8 - 1] = _mm512_xor_si512(
            st.s[SHAKE256_RATE / 8 - 1],
            _mm512_zextsi256_si512(
                _mm256_set1_epi64x((long long)(1ULL << 63))));
    }
    KeccakF1600_StatePermute8x(st.s);
    extract_lo4_bytes(ch_dig[0], ch_dig[1], ch_dig[2], ch_dig[3],
                      ch_diglen, st.s);
    if (irs_rem) {
        size_t take =
            irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
        extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off, irs2 + irs_off,
                          irs3 + irs_off, take, st.s);
        irs_off += take;
        irs_rem -= take;
    }

    while (irs_rem) {
        size_t take =
            irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
        KeccakF1600_StatePermute8x(st.s);
        extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off, irs2 + irs_off,
                          irs3 + irs_off, take, st.s);
        irs_off += take;
        irs_rem -= take;
    }

    shuttle_zeroize(&st, sizeof st);
}
