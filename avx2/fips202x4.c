#include "fips202x4.h"

#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "fips202.h"
#include "zeroize.h"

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

static inline __m256i load4_u64(const uint8_t *in0, const uint8_t *in1,
                                const uint8_t *in2, const uint8_t *in3,
                                size_t pos)
{
    return _mm256_set_epi64x((long long)load_u64_le(in3 + pos),
                             (long long)load_u64_le(in2 + pos),
                             (long long)load_u64_le(in1 + pos),
                             (long long)load_u64_le(in0 + pos));
}

static void keccakx4_absorb_once(__m256i s[25], unsigned int r,
                                 const uint8_t *in0, const uint8_t *in1,
                                 const uint8_t *in2, const uint8_t *in3,
                                 size_t inlen, uint8_t p)
{
    size_t i;
    size_t pos = 0;
    __m256i t;

    for (i = 0; i < 25; ++i)
        s[i] = _mm256_setzero_si256();

    while (inlen >= r) {
        for (i = 0; i < r / 8; ++i) {
            t = load4_u64(in0, in1, in2, in3, pos);
            s[i] = _mm256_xor_si256(s[i], t);
            pos += 8;
        }
        inlen -= r;

        f1600x4(s, KeccakF_RoundConstants);
    }

    for (i = 0; i < inlen / 8; ++i) {
        t = load4_u64(in0, in1, in2, in3, pos);
        s[i] = _mm256_xor_si256(s[i], t);
        pos += 8;
    }
    inlen -= 8 * i;

    if (inlen) {
        t = _mm256_set_epi64x((long long)load_tail_le(in3 + pos, inlen),
                              (long long)load_tail_le(in2 + pos, inlen),
                              (long long)load_tail_le(in1 + pos, inlen),
                              (long long)load_tail_le(in0 + pos, inlen));
        s[i] = _mm256_xor_si256(s[i], t);
    }

    t = _mm256_set1_epi64x((long long)((uint64_t)p << (8 * inlen)));
    s[i] = _mm256_xor_si256(s[i], t);
    t = _mm256_set1_epi64x((long long)(1ULL << 63));
    s[r / 8 - 1] = _mm256_xor_si256(s[r / 8 - 1], t);
}

static inline void store2_u64_xmm(uint8_t *o0, uint8_t *o1, __m128i t)
{
    _mm_storeu_si64(o0, t);
    _mm_storeu_si64(o1, _mm_unpackhi_epi64(t, t));
}

static void keccakx4_squeezeblocks(uint8_t *out0, uint8_t *out1,
                                   uint8_t *out2, uint8_t *out3,
                                   size_t nblocks, unsigned int r,
                                   __m256i s[25])
{
    unsigned int i;

    while (nblocks > 0) {
        f1600x4(s, KeccakF_RoundConstants);
        for (i = 0; i < r / 8; ++i) {
            store2_u64_xmm(out0 + 8 * i, out1 + 8 * i,
                           _mm256_castsi256_si128(s[i]));
            store2_u64_xmm(out2 + 8 * i, out3 + 8 * i,
                           _mm256_extracti128_si256(s[i], 1));
        }

        out0 += r;
        out1 += r;
        out2 += r;
        out3 += r;
        --nblocks;
    }
}

void shake128x4_absorb_once(keccakx4_state *state, const uint8_t *in0,
                            const uint8_t *in1, const uint8_t *in2,
                            const uint8_t *in3, size_t inlen)
{
    keccakx4_absorb_once(state->s, SHAKE128_RATE, in0, in1, in2, in3,
                         inlen, 0x1F);
}

void shake128x4_squeezeblocks(uint8_t *out0, uint8_t *out1, uint8_t *out2,
                              uint8_t *out3, size_t nblocks,
                              keccakx4_state *state)
{
    keccakx4_squeezeblocks(out0, out1, out2, out3, nblocks, SHAKE128_RATE,
                           state->s);
}

void shake256x4_absorb_once(keccakx4_state *state, const uint8_t *in0,
                            const uint8_t *in1, const uint8_t *in2,
                            const uint8_t *in3, size_t inlen)
{
    keccakx4_absorb_once(state->s, SHAKE256_RATE, in0, in1, in2, in3,
                         inlen, 0x1F);
}

void shake256x4_squeezeblocks(uint8_t *out0, uint8_t *out1, uint8_t *out2,
                              uint8_t *out3, size_t nblocks,
                              keccakx4_state *state)
{
    keccakx4_squeezeblocks(out0, out1, out2, out3, nblocks, SHAKE256_RATE,
                           state->s);
}

/* Write the SHAKE128 rate (21 words) of the four lanes of `s` to out[0..3]
 * (lane l to out[l]).  Words are transposed four at a time with
 * unpack/permute so every lane gets 32-byte stores; the last word goes out
 * with 8-byte stores. */
static inline void extract_rate168(uint8_t *const out[4],
                                   const __m256i s[25])
{
    unsigned i;
    for (i = 0; i + 4 <= SHAKE128_RATE / 8; i += 4) {
        __m256i t0 = _mm256_unpacklo_epi64(s[i + 0], s[i + 1]);
        __m256i t1 = _mm256_unpackhi_epi64(s[i + 0], s[i + 1]);
        __m256i t2 = _mm256_unpacklo_epi64(s[i + 2], s[i + 3]);
        __m256i t3 = _mm256_unpackhi_epi64(s[i + 2], s[i + 3]);
        _mm256_storeu_si256((__m256i *)(out[0] + 8 * i),
                            _mm256_permute2x128_si256(t0, t2, 0x20));
        _mm256_storeu_si256((__m256i *)(out[1] + 8 * i),
                            _mm256_permute2x128_si256(t1, t3, 0x20));
        _mm256_storeu_si256((__m256i *)(out[2] + 8 * i),
                            _mm256_permute2x128_si256(t0, t2, 0x31));
        _mm256_storeu_si256((__m256i *)(out[3] + 8 * i),
                            _mm256_permute2x128_si256(t1, t3, 0x31));
    }
    for (; i < SHAKE128_RATE / 8; i++) {
        store2_u64_xmm(out[0] + 8 * i, out[1] + 8 * i,
                       _mm256_castsi256_si128(s[i]));
        store2_u64_xmm(out[2] + 8 * i, out[3] + 8 * i,
                       _mm256_extracti128_si256(s[i], 1));
    }
}

void shake128x8_squeeze_once(uint8_t *const out[8], size_t nblocks,
                             const uint8_t *const in[8], size_t inlen)
{
    keccakx4_state st[2];
    uint8_t *o[8];
    size_t b;
    unsigned k;

    keccakx4_absorb_once(st[0].s, SHAKE128_RATE, in[0], in[1], in[2],
                         in[3], inlen, 0x1F);
    keccakx4_absorb_once(st[1].s, SHAKE128_RATE, in[4], in[5], in[6],
                         in[7], inlen, 0x1F);
    for (k = 0; k < 8; k++)
        o[k] = out[k];
    for (b = 0; b < nblocks; b++) {
        f1600x4x2(st[0].s, st[1].s, KeccakF_RoundConstants);
        extract_rate168(o, st[0].s);
        extract_rate168(o + 4, st[1].s);
        for (k = 0; k < 8; k++)
            o[k] += SHAKE128_RATE;
    }
    shuttle_zeroize(st, sizeof(st));
}

void shake128x4(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                size_t outlen, const uint8_t *in0, const uint8_t *in1,
                const uint8_t *in2, const uint8_t *in3, size_t inlen)
{
    unsigned int i;
    size_t nblocks = outlen / SHAKE128_RATE;
    uint8_t t[4][SHAKE128_RATE];
    keccakx4_state state;

    shake128x4_absorb_once(&state, in0, in1, in2, in3, inlen);
    shake128x4_squeezeblocks(out0, out1, out2, out3, nblocks, &state);

    out0 += nblocks * SHAKE128_RATE;
    out1 += nblocks * SHAKE128_RATE;
    out2 += nblocks * SHAKE128_RATE;
    out3 += nblocks * SHAKE128_RATE;
    outlen -= nblocks * SHAKE128_RATE;

    if (outlen) {
        shake128x4_squeezeblocks(t[0], t[1], t[2], t[3], 1, &state);
        for (i = 0; i < outlen; ++i) {
            out0[i] = t[0][i];
            out1[i] = t[1][i];
            out2[i] = t[2][i];
            out3[i] = t[3][i];
        }
        shuttle_zeroize(t, sizeof(t));
    }
    shuttle_zeroize(&state, sizeof(state));
}

void shake256x4(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                size_t outlen, const uint8_t *in0, const uint8_t *in1,
                const uint8_t *in2, const uint8_t *in3, size_t inlen)
{
    unsigned int i;
    size_t nblocks = outlen / SHAKE256_RATE;
    uint8_t t[4][SHAKE256_RATE];
    keccakx4_state state;

    shake256x4_absorb_once(&state, in0, in1, in2, in3, inlen);
    shake256x4_squeezeblocks(out0, out1, out2, out3, nblocks, &state);

    out0 += nblocks * SHAKE256_RATE;
    out1 += nblocks * SHAKE256_RATE;
    out2 += nblocks * SHAKE256_RATE;
    out3 += nblocks * SHAKE256_RATE;
    outlen -= nblocks * SHAKE256_RATE;

    if (outlen) {
        shake256x4_squeezeblocks(t[0], t[1], t[2], t[3], 1, &state);
        for (i = 0; i < outlen; ++i) {
            out0[i] = t[0][i];
            out1[i] = t[1][i];
            out2[i] = t[2][i];
            out3[i] = t[3][i];
        }
        shuttle_zeroize(t, sizeof(t));
    }
    shuttle_zeroize(&state, sizeof(state));
}
