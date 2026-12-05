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
#include <string.h>

#include "fips202.h"
#include "zeroize.h"

/* 8-way permutation from keccakf1600x8.c (XKCP, AVX-512). */
#define KeccakF1600_StatePermute8x \
    FIPS202X8_NAMESPACE(KeccakP1600times8_PermuteAll_24rounds)
extern void KeccakF1600_StatePermute8x(__m512i *s);

static void keccakx8_absorb_once(__m512i s[25], unsigned int r,
                                 const uint8_t *in0, const uint8_t *in1,
                                 const uint8_t *in2, const uint8_t *in3,
                                 const uint8_t *in4, const uint8_t *in5,
                                 const uint8_t *in6, const uint8_t *in7,
                                 size_t inlen, uint8_t p)
{
    size_t i;
    uint64_t pos = 0;
    __m512i t, idx;

    for (i = 0; i < 25; ++i)
        s[i] = _mm512_setzero_si512();

    /* idx holds the 8 base pointers; the gather reads 8 bytes from each
     * stream at byte offset `pos` (scale 1). */
    idx = _mm512_set_epi64((long long)in7, (long long)in6, (long long)in5,
                           (long long)in4, (long long)in3, (long long)in2,
                           (long long)in1, (long long)in0);
    while (inlen >= r) {
        for (i = 0; i < r / 8; ++i) {
            t = _mm512_i64gather_epi64(idx, (long long *)pos, 1);
            s[i] = _mm512_xor_si512(s[i], t);
            pos += 8;
        }
        inlen -= r;
        KeccakF1600_StatePermute8x(s);
    }

    for (i = 0; i < inlen / 8; ++i) {
        t = _mm512_i64gather_epi64(idx, (long long *)pos, 1);
        s[i] = _mm512_xor_si512(s[i], t);
        pos += 8;
    }
    inlen -= 8 * i;

    if (inlen) {
        t = _mm512_i64gather_epi64(idx, (long long *)pos, 1);
        idx = _mm512_set1_epi64((1ULL << (8 * inlen)) - 1);
        t = _mm512_and_si512(t, idx);
        s[i] = _mm512_xor_si512(s[i], t);
    }

    t = _mm512_set1_epi64((uint64_t)p << 8 * inlen);
    s[i] = _mm512_xor_si512(s[i], t);
    t = _mm512_set1_epi64(1ULL << 63);
    s[r / 8 - 1] = _mm512_xor_si512(s[r / 8 - 1], t);
}

static void keccakx8_squeezeblocks(uint8_t *out0, uint8_t *out1,
                                   uint8_t *out2, uint8_t *out3,
                                   uint8_t *out4, uint8_t *out5,
                                   uint8_t *out6, uint8_t *out7,
                                   size_t nblocks, unsigned int r,
                                   __m512i s[25])
{
    unsigned int i;
    __m128d t;

    while (nblocks > 0) {
        KeccakF1600_StatePermute8x(s);
        for (i = 0; i < r / 8; ++i) {
            t = _mm_castsi128_pd(_mm512_castsi512_si128(s[i]));
            _mm_storel_pd(
                (__attribute__((__may_alias__)) double *)&out0[8 * i], t);
            _mm_storeh_pd(
                (__attribute__((__may_alias__)) double *)&out1[8 * i], t);
            t = _mm_castsi128_pd(_mm512_extracti64x2_epi64(s[i], 1));
            _mm_storel_pd(
                (__attribute__((__may_alias__)) double *)&out2[8 * i], t);
            _mm_storeh_pd(
                (__attribute__((__may_alias__)) double *)&out3[8 * i], t);
            t = _mm_castsi128_pd(_mm512_extracti64x2_epi64(s[i], 2));
            _mm_storel_pd(
                (__attribute__((__may_alias__)) double *)&out4[8 * i], t);
            _mm_storeh_pd(
                (__attribute__((__may_alias__)) double *)&out5[8 * i], t);
            t = _mm_castsi128_pd(_mm512_extracti64x2_epi64(s[i], 3));
            _mm_storel_pd(
                (__attribute__((__may_alias__)) double *)&out6[8 * i], t);
            _mm_storeh_pd(
                (__attribute__((__may_alias__)) double *)&out7[8 * i], t);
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
    }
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
    }
}

static inline uint64_t load_le64_u(const uint8_t *p)
{
    uint64_t v;
    memcpy(&v, p, sizeof v);
    return v;
}

static inline void extract_lo4_bytes(uint8_t *o0, uint8_t *o1, uint8_t *o2,
                                     uint8_t *o3, size_t nbytes,
                                     const __m512i s[25])
{
    size_t nwords = nbytes >> 3;
    size_t tail = nbytes & 7u;
    size_t w;
    __m128d t;

    for (w = 0; w < nwords; ++w) {
        t = _mm_castsi128_pd(_mm512_castsi512_si128(s[w]));
        _mm_storel_pd((__attribute__((__may_alias__)) double *)&o0[8 * w],
                      t);
        _mm_storeh_pd((__attribute__((__may_alias__)) double *)&o1[8 * w],
                      t);
        t = _mm_castsi128_pd(_mm512_extracti64x2_epi64(s[w], 1));
        _mm_storel_pd((__attribute__((__may_alias__)) double *)&o2[8 * w],
                      t);
        _mm_storeh_pd((__attribute__((__may_alias__)) double *)&o3[8 * w],
                      t);
    }
    if (tail) {
        __m128i lo = _mm512_castsi512_si128(s[nwords]);
        __m128i hi = _mm512_extracti64x2_epi64(s[nwords], 1);
        uint64_t v0 = (uint64_t)_mm_cvtsi128_si64(lo);
        uint64_t v1 = (uint64_t)_mm_extract_epi64(lo, 1);
        uint64_t v2 = (uint64_t)_mm_cvtsi128_si64(hi);
        uint64_t v3 = (uint64_t)_mm_extract_epi64(hi, 1);
        memcpy(o0 + 8 * nwords, &v0, tail);
        memcpy(o1 + 8 * nwords, &v1, tail);
        memcpy(o2 + 8 * nwords, &v2, tail);
        memcpy(o3 + 8 * nwords, &v3, tail);
    }
}

static inline void extract_hi4_bytes(uint8_t *o0, uint8_t *o1, uint8_t *o2,
                                     uint8_t *o3, size_t nbytes,
                                     const __m512i s[25])
{
    size_t nwords = nbytes >> 3;
    size_t tail = nbytes & 7u;
    size_t w;
    __m128d t;

    for (w = 0; w < nwords; ++w) {
        t = _mm_castsi128_pd(_mm512_extracti64x2_epi64(s[w], 2));
        _mm_storel_pd((__attribute__((__may_alias__)) double *)&o0[8 * w],
                      t);
        _mm_storeh_pd((__attribute__((__may_alias__)) double *)&o1[8 * w],
                      t);
        t = _mm_castsi128_pd(_mm512_extracti64x2_epi64(s[w], 3));
        _mm_storel_pd((__attribute__((__may_alias__)) double *)&o2[8 * w],
                      t);
        _mm_storeh_pd((__attribute__((__may_alias__)) double *)&o3[8 * w],
                      t);
    }
    if (tail) {
        __m128i lo = _mm512_extracti64x2_epi64(s[nwords], 2);
        __m128i hi = _mm512_extracti64x2_epi64(s[nwords], 3);
        uint64_t v0 = (uint64_t)_mm_cvtsi128_si64(lo);
        uint64_t v1 = (uint64_t)_mm_extract_epi64(lo, 1);
        uint64_t v2 = (uint64_t)_mm_cvtsi128_si64(hi);
        uint64_t v3 = (uint64_t)_mm_extract_epi64(hi, 1);
        memcpy(o0 + 8 * nwords, &v0, tail);
        memcpy(o1 + 8 * nwords, &v1, tail);
        memcpy(o2 + 8 * nwords, &v2, tail);
        memcpy(o3 + 8 * nwords, &v3, tail);
    }
}

/* Fused 8-way SHAKE256: lanes 0..3 compute the four HashCh tree leaves
 *   SHAKE256(ch_leaf_tag || LE8(i) || ch_in[i*ch_chunk .. +ch_chunk),
 *            ch_diglen)
 * while lanes 4..7 compute the four IRS coin lanes
 *   SHAKE256(irs_tag || seed_y[0..seed_y_len) || LE16(i),
 *            irs_lane_bytes).
 * Caller guarantees ch_chunk >= SHAKE256_RATE - 2, (seed_y_len % 8) == 0,
 * and 3 + seed_y_len < SHAKE256_RATE. */
void shake256_hash_ch_and_irs_x8(uint8_t *const ch_dig[4],
                                 size_t ch_diglen, uint8_t ch_leaf_tag,
                                 const uint8_t *ch_in, size_t ch_chunk,
                                 uint8_t *irs_coins, size_t irs_lane_bytes,
                                 uint8_t irs_tag, const uint8_t *seed_y,
                                 size_t seed_y_len)
{
    struct {
        keccakx8_state st;
        uint8_t irs_blk[SHAKE256_RATE];
    } s;
    const uint8_t *in0 = ch_in;
    const uint8_t *in1 = ch_in + ch_chunk;
    const uint8_t *in2 = ch_in + 2 * ch_chunk;
    const uint8_t *in3 = ch_in + 3 * ch_chunk;
    uint8_t *irs0 = irs_coins;
    uint8_t *irs1 = irs_coins + irs_lane_bytes;
    uint8_t *irs2 = irs_coins + 2 * irs_lane_bytes;
    uint8_t *irs3 = irs_coins + 3 * irs_lane_bytes;
    size_t in_off, ch_rem, irs_off = 0, irs_rem = irs_lane_bytes;
    size_t w;

    /* Broadcast-absorb IRS input block into lanes 4..7 (zero gather). */
    memset(s.irs_blk, 0, sizeof s.irs_blk);
    s.irs_blk[0] = irs_tag;
    memcpy(s.irs_blk + 1, seed_y, seed_y_len);
    s.irs_blk[3 + seed_y_len] = 0x1Fu;
    s.irs_blk[SHAKE256_RATE - 1] |= 0x80u;
    for (w = 0; w < SHAKE256_RATE / 8; ++w) {
        s.st.s[w] = _mm512_maskz_set1_epi64(
            0xF0u, (long long)load_le64_u(s.irs_blk + 8 * w));
    }
    s.st.s[seed_y_len >> 3] =
        _mm512_or_si512(s.st.s[seed_y_len >> 3],
                        _mm512_set_epi64(3LL << 8, 2LL << 8, 1LL << 8, 0LL,
                                         0LL, 0LL, 0LL, 0LL));
    for (w = SHAKE256_RATE / 8; w < 25; ++w)
        s.st.s[w] = _mm512_setzero_si512();

    /* Block 0 of HashCh leaves (2-byte prefix + first 134 B of each
     * chunk).
     */
    {
        uint64_t v0 = (uint64_t)ch_leaf_tag | (load_le64_u(in0) << 16);
        uint64_t v1 =
            (uint64_t)ch_leaf_tag | (1ULL << 8) | (load_le64_u(in1) << 16);
        uint64_t v2 =
            (uint64_t)ch_leaf_tag | (2ULL << 8) | (load_le64_u(in2) << 16);
        uint64_t v3 =
            (uint64_t)ch_leaf_tag | (3ULL << 8) | (load_le64_u(in3) << 16);
        s.st.s[0] = _mm512_xor_si512(
            s.st.s[0], _mm512_zextsi256_si512(_mm256_set_epi64x(
                           (long long)v3, (long long)v2, (long long)v1,
                           (long long)v0)));
    }
    for (w = 1; w < SHAKE256_RATE / 8; ++w) {
        __m256i v =
            _mm256_set_epi64x((long long)load_le64_u(in3 + 8 * w - 2),
                              (long long)load_le64_u(in2 + 8 * w - 2),
                              (long long)load_le64_u(in1 + 8 * w - 2),
                              (long long)load_le64_u(in0 + 8 * w - 2));
        s.st.s[w] = _mm512_xor_si512(s.st.s[w], _mm512_zextsi256_si512(v));
    }
    KeccakF1600_StatePermute8x(s.st.s);
    if (irs_rem) {
        size_t take =
            irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
        extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off, irs2 + irs_off,
                          irs3 + irs_off, take, s.st.s);
        irs_off += take;
        irs_rem -= take;
    }

    in_off = SHAKE256_RATE - 2;
    ch_rem = ch_chunk - (SHAKE256_RATE - 2);

    /* Remaining full absorb blocks of HashCh leaves. */
    while (ch_rem >= SHAKE256_RATE) {
        for (w = 0; w < SHAKE256_RATE / 8; ++w) {
            __m256i v = _mm256_set_epi64x(
                (long long)load_le64_u(in3 + in_off + 8 * w),
                (long long)load_le64_u(in2 + in_off + 8 * w),
                (long long)load_le64_u(in1 + in_off + 8 * w),
                (long long)load_le64_u(in0 + in_off + 8 * w));
            s.st.s[w] =
                _mm512_xor_si512(s.st.s[w], _mm512_zextsi256_si512(v));
        }
        KeccakF1600_StatePermute8x(s.st.s);
        if (irs_rem) {
            size_t take =
                irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
            extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off,
                              irs2 + irs_off, irs3 + irs_off, take,
                              s.st.s);
            irs_off += take;
            irs_rem -= take;
        }
        in_off += SHAKE256_RATE;
        ch_rem -= SHAKE256_RATE;
    }

    /* Final partial block + SHAKE256 padding of HashCh leaves (lanes
     * 0..3).
     */
    {
        size_t nwords = ch_rem >> 3;
        size_t tail = ch_rem & 7u;
        uint64_t t0 = 0, t1 = 0, t2 = 0, t3 = 0;
        for (w = 0; w < nwords; ++w) {
            __m256i v = _mm256_set_epi64x(
                (long long)load_le64_u(in3 + in_off + 8 * w),
                (long long)load_le64_u(in2 + in_off + 8 * w),
                (long long)load_le64_u(in1 + in_off + 8 * w),
                (long long)load_le64_u(in0 + in_off + 8 * w));
            s.st.s[w] =
                _mm512_xor_si512(s.st.s[w], _mm512_zextsi256_si512(v));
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
            s.st.s[nwords] = _mm512_xor_si512(s.st.s[nwords],
                                              _mm512_zextsi256_si512(v));
        }
        s.st.s[SHAKE256_RATE / 8 - 1] = _mm512_xor_si512(
            s.st.s[SHAKE256_RATE / 8 - 1],
            _mm512_zextsi256_si512(
                _mm256_set1_epi64x((long long)(1ULL << 63))));
    }
    KeccakF1600_StatePermute8x(s.st.s);
    extract_lo4_bytes(ch_dig[0], ch_dig[1], ch_dig[2], ch_dig[3],
                      ch_diglen, s.st.s);
    if (irs_rem) {
        size_t take =
            irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
        extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off, irs2 + irs_off,
                          irs3 + irs_off, take, s.st.s);
        irs_off += take;
        irs_rem -= take;
    }

    while (irs_rem) {
        size_t take =
            irs_rem < SHAKE256_RATE ? irs_rem : (size_t)SHAKE256_RATE;
        KeccakF1600_StatePermute8x(s.st.s);
        extract_hi4_bytes(irs0 + irs_off, irs1 + irs_off, irs2 + irs_off,
                          irs3 + irs_off, take, s.st.s);
        irs_off += take;
        irs_rem -= take;
    }

    shuttle_zeroize(&s, sizeof s);
}
