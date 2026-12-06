/*
 * packing.c -- byte primitives + scheme (de)serialization for SHUTTLE.
 * Pure C99 scalar; the KAT oracle for the wire format.
 *
 * See packing.h for the full API + bit/byte-order contract.  Everything
 * here is constant-time in the sense that matters: the byte SCHEDULE
 * (which byte/shift is touched at each step) depends only on loop indices,
 * never on the coefficient values.  The range checks at decode time use
 * the branchless ct_range_reject accumulator and branch only ONCE at the
 * end of each fixed-length loop.  No hardware divide on any path: the
 * /alpha_b is a power-of-two shift, and the decode "mod" is a range
 * compare, never an idiv.
 */
#include "packing.h"

#include <stdint.h>
#include <string.h>

#include "ct.h"
#include "params.h"
#include "poly.h"
#include "rans.h"
#include "zeroize.h"

#if (defined(USE_AVX512_NTT) && defined(__AVX512F__)) || \
    (defined(USE_AVX2_NTT) && defined(__AVX2__))
#    define SHUTTLE_PACK_SIMD 1
#    include <immintrin.h>
#endif

/* ceil(q / alpha_b): the legal value range [0, CEIL_Q_ALPHA_B) of a packed
 * pk field b1 = b/alpha_b.  Reproducible closed form of (q, alpha_b):
 * 3841 / 15361 / 14849.  NOTE 2^d_b can EXCEED this (4096>3841,
 * 16384>15361, 16384>14849), so a malformed pk can carry an over-range b1
 * -> pk_decode must range-check it. */
#define CEIL_Q_ALPHA_B (((Q) + (ALPHA_B)-1) / (ALPHA_B))

/* alpha_b is a power of two for all sets; the /alpha_b on encode and the
 * *alpha_b on decode are both shifts by LOG2_ALPHA_B. */
_Static_assert((ALPHA_B & (ALPHA_B - 1)) == 0,
               "alpha_b must be a power of two for the shift rescale");
#define LOG2_ALPHA_B ((ALPHA_B) == 2 ? 1 : 2)

/* ====================================================================== *
 *  Byte primitives                                                       *
 * ======================================================================
 */

int integer_to_bytes(uint8_t *out, uint64_t x, unsigned len)
{
    unsigned i;
    /* Bottom check: x must fit in `len` bytes.  For len >= 8 every uint64
     * fits, so only the small-len case can overflow (1<<(8*len) would
     * itself overflow for len==8). */
    if (len < 8 && x >= ((uint64_t)1 << (8 * len)))
        return -1;
    for (i = 0; i < len; ++i)
        out[i] = (uint8_t)((x >> (8 * i)) & 0xFF);
    return 0;
}

uint64_t bytes_to_integer(const uint8_t *in, unsigned len)
{
    uint64_t x = 0;
    unsigned i;
    for (i = 0; i < len; ++i)
        x |= (uint64_t)in[i] << (8 * i);
    return x;
}

/* poly_to_bytes / bytes_to_poly: the LSB-first d-bit packer.  For every
 * SHUTTLE field N*d is a multiple of 8 (asserted in params.h) and N is a
 * multiple of 8, so the coefficients split into groups of 8 that occupy
 * exactly d bytes each.  For d <= 16 a group is assembled in two 64-bit
 * words (bits [0,64) and [64,8d)); coefficient j of a group sits at bit
 * p = j*d.  The byte schedule depends only on (j, d), never on the
 * coefficient values.  (Shift counts are reduced mod 64 only so that the
 * branches not taken for a given p stay well-defined.)  The hot widths
 * (1, DH_BITS, DB_BITS, RANS_B0, RANS_BS) are dispatched with a constant d
 * so the group code compiles to straight-line shifts; other widths up to
 * 16 run the same group code with a variable d, and wider fields use the
 * generic bit accumulator. */
#define PACK_GROUP_STEP(j, D)                            \
    do {                                                 \
        const unsigned p_ = (unsigned)(j) * (D);         \
        uint64_t v_ = (uint64_t)((uint32_t)c[j] & mask); \
        if (p_ < 64u) {                                  \
            lo |= v_ << p_;                              \
            if (p_ + (D) > 64u)                          \
                hi |= v_ >> ((64u - p_) & 63u);          \
        } else {                                         \
            hi |= v_ << ((p_ - 64u) & 63u);              \
        }                                                \
    } while (0)

static inline void pack_group8(uint8_t *out, const int32_t *c, unsigned d)
{
    const uint32_t mask = ((uint32_t)1u << d) - 1u;
    uint64_t lo = 0, hi = 0;
    unsigned j;

    PACK_GROUP_STEP(0, d);
    PACK_GROUP_STEP(1, d);
    PACK_GROUP_STEP(2, d);
    PACK_GROUP_STEP(3, d);
    PACK_GROUP_STEP(4, d);
    PACK_GROUP_STEP(5, d);
    PACK_GROUP_STEP(6, d);
    PACK_GROUP_STEP(7, d);
    for (j = 0; j < d && j < 8u; j++)
        out[j] = (uint8_t)(lo >> (8u * j));
    for (j = 8; j < d; j++)
        out[j] = (uint8_t)(hi >> (8u * (j - 8u)));
}

#define UNPACK_GROUP_STEP(j, D)                  \
    do {                                         \
        const unsigned p_ = (unsigned)(j) * (D); \
        uint64_t v_;                             \
        if (p_ < 64u) {                          \
            v_ = lo >> p_;                       \
            if (p_ + (D) > 64u)                  \
                v_ |= hi << ((64u - p_) & 63u);  \
        } else {                                 \
            v_ = hi >> ((p_ - 64u) & 63u);       \
        }                                        \
        c[j] = (int32_t)((uint32_t)v_ & mask);   \
    } while (0)

static inline void unpack_group8(int32_t *c, const uint8_t *in, unsigned d)
{
    const uint32_t mask = ((uint32_t)1u << d) - 1u;
    uint64_t lo = 0, hi = 0;
    unsigned j;

    for (j = 0; j < d && j < 8u; j++)
        lo |= (uint64_t)in[j] << (8u * j);
    for (j = 8; j < d; j++)
        hi |= (uint64_t)in[j] << (8u * (j - 8u));
    UNPACK_GROUP_STEP(0, d);
    UNPACK_GROUP_STEP(1, d);
    UNPACK_GROUP_STEP(2, d);
    UNPACK_GROUP_STEP(3, d);
    UNPACK_GROUP_STEP(4, d);
    UNPACK_GROUP_STEP(5, d);
    UNPACK_GROUP_STEP(6, d);
    UNPACK_GROUP_STEP(7, d);
}

_Static_assert(N % 8 == 0, "groups of 8 coefficients");

#ifdef SHUTTLE_PACK_SIMD
_Static_assert(N % 32 == 0, "SIMD packing requires N a multiple of 32");

/* Load 32 int32 coeffs, mask each with `mask` (<= 255), and pack to 32
 * uint8 in linear order inside one ymm. */
static inline __m256i pack_load32_u8(const int32_t *c, int mask)
{
#    if defined(USE_AVX512_NTT) && defined(__AVX512F__)
    const __m512i vm = _mm512_set1_epi32(mask);
    __m128i lo = _mm512_cvtepi32_epi8(
        _mm512_and_si512(_mm512_loadu_si512((const void *)c), vm));
    __m128i hi = _mm512_cvtepi32_epi8(
        _mm512_and_si512(_mm512_loadu_si512((const void *)(c + 16)), vm));
    return _mm256_inserti128_si256(_mm256_castsi128_si256(lo), hi, 1);
#    else
    const __m256i vm = _mm256_set1_epi32(mask);
    __m256i v0 =
        _mm256_and_si256(_mm256_loadu_si256((const __m256i *)c), vm);
    __m256i v1 =
        _mm256_and_si256(_mm256_loadu_si256((const __m256i *)(c + 8)), vm);
    __m256i v2 = _mm256_and_si256(
        _mm256_loadu_si256((const __m256i *)(c + 16)), vm);
    __m256i v3 = _mm256_and_si256(
        _mm256_loadu_si256((const __m256i *)(c + 24)), vm);
    __m256i p01 =
        _mm256_permute4x64_epi64(_mm256_packus_epi32(v0, v1), 0xD8);
    __m256i p23 =
        _mm256_permute4x64_epi64(_mm256_packus_epi32(v2, v3), 0xD8);
    return _mm256_permute4x64_epi64(_mm256_packus_epi16(p01, p23), 0xD8);
#    endif
}

static inline void store_xmm_6(uint8_t *out, __m128i x)
{
    uint32_t u32 = (uint32_t)_mm_cvtsi128_si32(x);
    uint16_t u16 = (uint16_t)_mm_extract_epi16(x, 2);
    memcpy(out, &u32, 4);
    memcpy(out + 4, &u16, 2);
}

static inline void store_xmm_10(uint8_t *out, __m128i x)
{
    uint64_t u64 = (uint64_t)_mm_cvtsi128_si64(x);
    uint16_t u16 = (uint16_t)_mm_extract_epi16(x, 4);
    memcpy(out, &u64, 8);
    memcpy(out + 8, &u16, 2);
}

static inline void store_xmm_12(uint8_t *out, __m128i x)
{
    uint64_t u64 = (uint64_t)_mm_cvtsi128_si64(x);
    uint32_t u32 = (uint32_t)_mm_extract_epi32(x, 2);
    memcpy(out, &u64, 8);
    memcpy(out + 8, &u32, 4);
}

static inline void store_xmm_14(uint8_t *out, __m128i x)
{
    uint64_t u64 = (uint64_t)_mm_cvtsi128_si64(x);
    uint32_t u32 = (uint32_t)_mm_extract_epi32(x, 2);
    uint16_t u16 = (uint16_t)_mm_extract_epi16(x, 6);
    memcpy(out, &u64, 8);
    memcpy(out + 8, &u32, 4);
    memcpy(out + 12, &u16, 2);
}

static void poly_to_bytes_d1_simd(uint8_t *out, const poly *w)
{
    unsigned i;
#    if defined(USE_AVX512_NTT) && defined(__AVX512F__)
    const __m512i vone = _mm512_set1_epi32(1);
    for (i = 0; i < N; i += 16) {
        __m512i v = _mm512_loadu_si512((const void *)&w->coeffs[i]);
        uint16_t bits = (uint16_t)_mm512_test_epi32_mask(v, vone);
        memcpy(out + (i / 8u), &bits, 2);
    }
#    else
    for (i = 0; i < N; i += 8) {
        __m256i v = _mm256_loadu_si256((const __m256i *)&w->coeffs[i]);
        __m256i msb = _mm256_slli_epi32(v, 31);
        out[i / 8u] =
            (uint8_t)_mm256_movemask_ps(_mm256_castsi256_ps(msb));
    }
#    endif
}

static void poly_to_bytes_d2_simd(uint8_t *out, const poly *w)
{
    const __m256i mul1 = _mm256_set1_epi16(0x0401);
    const __m256i mul2 = _mm256_set1_epi32(0x00100001);
    const __m256i shuf = _mm256_setr_epi8(
        0, 4, 8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 4,
        8, 12, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1);
    unsigned i;
    for (i = 0; i < N; i += 32) {
        __m256i b = pack_load32_u8(&w->coeffs[i], 3);
        __m256i p = _mm256_maddubs_epi16(b, mul1);
        __m256i q = _mm256_madd_epi16(p, mul2);
        __m256i s = _mm256_shuffle_epi8(q, shuf);
        uint32_t lo =
            (uint32_t)_mm_cvtsi128_si32(_mm256_castsi256_si128(s));
        uint32_t hi =
            (uint32_t)_mm_cvtsi128_si32(_mm256_extracti128_si256(s, 1));
        memcpy(out + (i / 4u), &lo, 4);
        memcpy(out + (i / 4u) + 4, &hi, 4);
    }
}

static void poly_to_bytes_d3_simd(uint8_t *out, const poly *w)
{
    const __m256i mul1 = _mm256_set1_epi16(0x0801);
    const __m256i mul2 = _mm256_set1_epi32(0x00400001);
    const __m256i m32 = _mm256_set1_epi64x(0xFFFFFFFFLL);
    const __m256i shuf = _mm256_setr_epi8(
        0, 1, 2, 8, 9, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 0, 1, 2,
        8, 9, 10, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1);
    unsigned i;
    for (i = 0; i < N; i += 32) {
        __m256i b = pack_load32_u8(&w->coeffs[i], 7);
        __m256i p = _mm256_maddubs_epi16(b, mul1);
        __m256i q = _mm256_madd_epi16(p, mul2);
        __m256i lo = _mm256_and_si256(q, m32);
        __m256i hi = _mm256_srli_epi64(q, 32);
        __m256i b24 = _mm256_or_si256(lo, _mm256_slli_epi64(hi, 12));
        __m256i s = _mm256_shuffle_epi8(b24, shuf);
        store_xmm_6(out + (i / 8u) * 3u, _mm256_castsi256_si128(s));
        store_xmm_6(out + (i / 8u) * 3u + 6u,
                    _mm256_extracti128_si256(s, 1));
    }
}

static void poly_to_bytes_d5_simd(uint8_t *out, const poly *w)
{
    const __m256i mul1 = _mm256_set1_epi16(0x2001);
    const __m256i mul2 = _mm256_set1_epi32(0x04000001);
    const __m256i m32 = _mm256_set1_epi64x(0xFFFFFFFFLL);
    const __m256i shuf = _mm256_setr_epi8(
        0, 1, 2, 3, 4, 8, 9, 10, 11, 12, -1, -1, -1, -1, -1, -1, 0, 1, 2,
        3, 4, 8, 9, 10, 11, 12, -1, -1, -1, -1, -1, -1);
    unsigned i;
    for (i = 0; i < N; i += 32) {
        __m256i b = pack_load32_u8(&w->coeffs[i], 31);
        __m256i p = _mm256_maddubs_epi16(b, mul1);
        __m256i q = _mm256_madd_epi16(p, mul2);
        __m256i lo = _mm256_and_si256(q, m32);
        __m256i hi = _mm256_srli_epi64(q, 32);
        __m256i b40 = _mm256_or_si256(lo, _mm256_slli_epi64(hi, 20));
        __m256i s = _mm256_shuffle_epi8(b40, shuf);
        store_xmm_10(out + (i / 8u) * 5u, _mm256_castsi256_si128(s));
        store_xmm_10(out + (i / 8u) * 5u + 10u,
                     _mm256_extracti128_si256(s, 1));
    }
}

static void poly_to_bytes_d6_simd(uint8_t *out, const poly *w)
{
    const __m256i mul1 = _mm256_set1_epi16(0x4001);
    const __m256i mul2 = _mm256_set1_epi32(0x10000001);
    const __m256i m32 = _mm256_set1_epi64x(0xFFFFFFFFLL);
    const __m256i shuf = _mm256_setr_epi8(
        0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, -1, -1, -1, -1, 0, 1, 2, 3,
        4, 5, 8, 9, 10, 11, 12, 13, -1, -1, -1, -1);
    unsigned i;
    for (i = 0; i < N; i += 32) {
        __m256i b = pack_load32_u8(&w->coeffs[i], 63);
        __m256i p = _mm256_maddubs_epi16(b, mul1);
        __m256i q = _mm256_madd_epi16(p, mul2);
        __m256i lo = _mm256_and_si256(q, m32);
        __m256i hi = _mm256_srli_epi64(q, 32);
        __m256i b48 = _mm256_or_si256(lo, _mm256_slli_epi64(hi, 24));
        __m256i s = _mm256_shuffle_epi8(b48, shuf);
        store_xmm_12(out + (i / 8u) * 6u, _mm256_castsi256_si128(s));
        store_xmm_12(out + (i / 8u) * 6u + 12u,
                     _mm256_extracti128_si256(s, 1));
    }
}

static void poly_to_bytes_d7_simd(uint8_t *out, const poly *w)
{
    const __m256i mlo8 = _mm256_set1_epi16(0x00FF);
    const __m256i mul2 = _mm256_set1_epi32(0x40000001);
    const __m256i m32 = _mm256_set1_epi64x(0xFFFFFFFFLL);
    const __m256i shuf = _mm256_setr_epi8(
        0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14, -1, -1, 0, 1, 2, 3,
        4, 5, 6, 8, 9, 10, 11, 12, 13, 14, -1, -1);
    unsigned i;
    for (i = 0; i < N; i += 32) {
        __m256i b = pack_load32_u8(&w->coeffs[i], 127);
        __m256i p =
            _mm256_or_si256(_mm256_and_si256(b, mlo8),
                            _mm256_slli_epi16(_mm256_srli_epi16(b, 8), 7));
        __m256i q = _mm256_madd_epi16(p, mul2);
        __m256i lo = _mm256_and_si256(q, m32);
        __m256i hi = _mm256_srli_epi64(q, 32);
        __m256i b56 = _mm256_or_si256(lo, _mm256_slli_epi64(hi, 28));
        __m256i s = _mm256_shuffle_epi8(b56, shuf);
        store_xmm_14(out + (i / 8u) * 7u, _mm256_castsi256_si128(s));
        store_xmm_14(out + (i / 8u) * 7u + 14u,
                     _mm256_extracti128_si256(s, 1));
    }
}

/* Unpack 8 d-bit fields from p (caller guarantees >= 16 readable bytes).
 */
static inline __m256i unpack_d5_vec8(const uint8_t *p)
{
    const __m256i shuf = _mm256_setr_epi8(
        0, 1, -1, -1, 0, 1, -1, -1, 1, 2, -1, -1, 1, 2, -1, -1, 2, 3, -1,
        -1, 3, 4, -1, -1, 3, 4, -1, -1, 4, -1, -1, -1);
    const __m256i sh = _mm256_setr_epi32(0, 5, 2, 7, 4, 1, 6, 3);
    const __m256i vm = _mm256_set1_epi32(31);
    __m256i raw =
        _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i *)p));
    return _mm256_and_si256(
        _mm256_srlv_epi32(_mm256_shuffle_epi8(raw, shuf), sh), vm);
}

static inline __m256i unpack_d12_vec8(const uint8_t *p)
{
    const __m256i shuf = _mm256_setr_epi8(
        0, 1, -1, -1, 1, 2, -1, -1, 3, 4, -1, -1, 4, 5, -1, -1, 6, 7, -1,
        -1, 7, 8, -1, -1, 9, 10, -1, -1, 10, 11, -1, -1);
    const __m256i sh = _mm256_setr_epi32(0, 4, 0, 4, 0, 4, 0, 4);
    const __m256i vm = _mm256_set1_epi32(0xFFF);
    __m256i raw =
        _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i *)p));
    return _mm256_and_si256(
        _mm256_srlv_epi32(_mm256_shuffle_epi8(raw, shuf), sh), vm);
}

static inline __m256i unpack_d14_vec8(const uint8_t *p)
{
    const __m256i shuf = _mm256_setr_epi8(
        0, 1, -1, -1, 1, 2, 3, -1, 3, 4, 5, -1, 5, 6, -1, -1, 7, 8, -1, -1,
        8, 9, 10, -1, 10, 11, 12, -1, 12, 13, -1, -1);
    const __m256i sh = _mm256_setr_epi32(0, 6, 4, 2, 0, 6, 4, 2);
    const __m256i vm = _mm256_set1_epi32(0x3FFF);
    __m256i raw =
        _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i *)p));
    return _mm256_and_si256(
        _mm256_srlv_epi32(_mm256_shuffle_epi8(raw, shuf), sh), vm);
}
#endif /* SHUTTLE_PACK_SIMD */

#if defined(USE_AVX512_NTT) && defined(__AVX512BW__)
#    define SHUTTLE_PACK_AVX512 1
/* Unpack 32 consecutive LSB-first d-bit fields (1 <= d <= 15) starting at
 * in into two zmm of 16 uint32 (fields 0..15 in *lo, 16..31 in *hi).
 *
 * Field j starts at bit j*d, i.e. at bit (j*d) mod 16 of 16-bit word
 * floor(j*d/16); with d <= 15 it ends inside the next word, so vpermw
 * places that word pair in dword lane j, vpsrlvd aligns it and a mask
 * keeps d bits.  Fields 16..31 use the same shifts and word indices
 * offset by d.  The 2d input words are read by a masked load, so nothing
 * past the 4d-byte group is touched; the highest word index any lane
 * names is floor(31d/16) + 1 <= 2d < 32, and the word at index 2d (only
 * ever the upper half of the last pair) loads as zero and lies above the
 * last field's bits. */
static inline void unpack32_avx512(__m512i *lo, __m512i *hi,
                                   const uint8_t *in, unsigned d)
{
    const __m512i jv = _mm512_set_epi32(15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
                                        5, 4, 3, 2, 1, 0);
    const __m512i bit = _mm512_mullo_epi32(jv, _mm512_set1_epi32((int)d));
    const __m512i w = _mm512_srli_epi32(bit, 4);
    const __m512i idx = _mm512_or_si512(
        w,
        _mm512_slli_epi32(_mm512_add_epi32(w, _mm512_set1_epi32(1)), 16));
    const __m512i idx2 =
        _mm512_add_epi16(idx, _mm512_set1_epi16((short)d));
    const __m512i sh = _mm512_and_si512(bit, _mm512_set1_epi32(15));
    const __m512i vm = _mm512_set1_epi32((int)((1u << d) - 1u));
    const __m512i raw = _mm512_maskz_loadu_epi16(
        (__mmask32)(((uint64_t)1 << (2u * d)) - 1u), in);
    *lo = _mm512_and_si512(
        _mm512_srlv_epi32(_mm512_permutexvar_epi16(idx, raw), sh), vm);
    *hi = _mm512_and_si512(
        _mm512_srlv_epi32(_mm512_permutexvar_epi16(idx2, raw), sh), vm);
}

/* Unpack a whole poly of d-bit fields (d <= 15) with unpack32_avx512. */
static inline void unpack_poly_avx512(poly *w, const uint8_t *in,
                                      unsigned d)
{
    unsigned i;
    for (i = 0; i < N; i += 32u) {
        __m512i lo, hi;
        unpack32_avx512(&lo, &hi, in + (i / 8u) * d, d);
        _mm512_storeu_si512((void *)&w->coeffs[i], lo);
        _mm512_storeu_si512((void *)&w->coeffs[i + 16], hi);
    }
}
#endif

#define PACK_GROUPS_IF(D)                                          \
    if (d == (D)) {                                                \
        for (i = 0; i < N; i += 8u)                                \
            pack_group8(out + (i / 8u) * (D), &w->coeffs[i], (D)); \
        return;                                                    \
    }
#define UNPACK_GROUPS_IF(D)                                         \
    if (d == (D)) {                                                 \
        for (i = 0; i < N; i += 8u)                                 \
            unpack_group8(&w->coeffs[i], in + (i / 8u) * (D), (D)); \
        return;                                                     \
    }

void poly_to_bytes(uint8_t *out, const poly *w, unsigned d)
{
    const uint32_t mask =
        (d >= 32) ? 0xFFFFFFFFu : (((uint32_t)1u << d) - 1u);
    uint32_t acc = 0;     /* LSB-first bit accumulator        */
    unsigned accbits = 0; /* valid bits currently in acc      */
    unsigned outpos = 0;
    unsigned i;

#ifdef SHUTTLE_PACK_SIMD
    if (d == 1u) {
        poly_to_bytes_d1_simd(out, w);
        return;
    }
    if (d == 2u) {
        poly_to_bytes_d2_simd(out, w);
        return;
    }
    if (d == 3u) {
        poly_to_bytes_d3_simd(out, w);
        return;
    }
    if (d == 5u) {
        poly_to_bytes_d5_simd(out, w);
        return;
    }
    if (d == 6u) {
        poly_to_bytes_d6_simd(out, w);
        return;
    }
    if (d == 7u) {
        poly_to_bytes_d7_simd(out, w);
        return;
    }
#endif
    PACK_GROUPS_IF(1u)
    PACK_GROUPS_IF(DH_BITS)
    PACK_GROUPS_IF(DB_BITS)
    PACK_GROUPS_IF(RANS_B0)
    PACK_GROUPS_IF(RANS_BS)
    if (d >= 1u && d <= 16u) {
        for (i = 0; i < N; i += 8u)
            pack_group8(out + (i / 8u) * d, &w->coeffs[i], d);
        return;
    }
    for (i = 0; i < N; ++i) {
        acc |= ((uint32_t)w->coeffs[i] & mask) << accbits;
        accbits += d;
        /* Emit whole bytes while available.  Schedule is index-driven. */
        while (accbits >= 8) {
            out[outpos++] = (uint8_t)(acc & 0xFF);
            acc >>= 8;
            accbits -= 8;
        }
    }
    /* Flush a final partial byte zero-padded (no-op when N*d % 8 == 0). */
    if (accbits > 0)
        out[outpos++] = (uint8_t)(acc & 0xFF);
}

void bytes_to_poly(poly *w, const uint8_t *in, unsigned d)
{
    const uint32_t mask =
        (d >= 32) ? 0xFFFFFFFFu : (((uint32_t)1u << d) - 1u);
    uint32_t acc = 0;
    unsigned accbits = 0;
    unsigned inpos = 0;
    unsigned i;

#ifdef SHUTTLE_PACK_AVX512
    if (d == 5u || d == 12u || d == 14u) {
        (void)mask;
        (void)acc;
        (void)accbits;
        (void)inpos;
        (void)i;
        unpack_poly_avx512(w, in, d);
        return;
    }
#endif
#ifdef SHUTTLE_PACK_SIMD
    if (d == 5u) {
        for (i = 0; i + 32u <= N; i += 8u)
            _mm256_storeu_si256((__m256i *)&w->coeffs[i],
                                unpack_d5_vec8(in + (i / 8u) * 5u));
        for (; i < N; i += 8u)
            unpack_group8(&w->coeffs[i], in + (i / 8u) * 5u, 5u);
        return;
    }
    if (d == 12u) {
        for (i = 0; i + 16u <= N; i += 8u)
            _mm256_storeu_si256((__m256i *)&w->coeffs[i],
                                unpack_d12_vec8(in + (i / 8u) * 12u));
        for (; i < N; i += 8u)
            unpack_group8(&w->coeffs[i], in + (i / 8u) * 12u, 12u);
        return;
    }
    if (d == 14u) {
        for (i = 0; i + 16u <= N; i += 8u)
            _mm256_storeu_si256((__m256i *)&w->coeffs[i],
                                unpack_d14_vec8(in + (i / 8u) * 14u));
        for (; i < N; i += 8u)
            unpack_group8(&w->coeffs[i], in + (i / 8u) * 14u, 14u);
        return;
    }
#endif
    UNPACK_GROUPS_IF(1u)
    UNPACK_GROUPS_IF(DH_BITS)
    UNPACK_GROUPS_IF(DB_BITS)
    UNPACK_GROUPS_IF(RANS_B0)
    UNPACK_GROUPS_IF(RANS_BS)
    if (d >= 1u && d <= 16u) {
        for (i = 0; i < N; i += 8u)
            unpack_group8(&w->coeffs[i], in + (i / 8u) * d, d);
        return;
    }
    for (i = 0; i < N; ++i) {
        while (accbits < d) {
            acc |= (uint32_t)in[inpos++] << accbits;
            accbits += 8;
        }
        w->coeffs[i] = (int32_t)(acc & mask);
        acc >>= d;
        accbits -= d;
    }
}

/* ====================================================================== *
 *  ct_range_reject                                                       *
 * ======================================================================
 */

uint32_t ct_range_reject(int32_t v, int32_t lo, int32_t hi)
{
    /* (v < lo) | (v > hi), branch-free via 64-bit sign bits + barrier. */
    uint32_t below =
        (uint32_t)((uint64_t)((int64_t)v - (int64_t)lo) >> 63);
    uint32_t above =
        (uint32_t)((uint64_t)((int64_t)hi - (int64_t)v) >> 63);
    return ct_barrier_u32(below | above); /* ct: no branch */
}

/* ====================================================================== *
 *  Public key                                                            *
 * ======================================================================
 */

void pack_pk(uint8_t pk[CRYPTO_PUBLICKEYBYTES],
             const uint8_t seedA[SEEDBYTES], const poly b[EM])
{
    unsigned i, k;
    poly b1;
    memcpy(pk, seedA, SEEDBYTES);
    for (i = 0; i < (unsigned)EM; ++i) {
        /* b1 = b / alpha_b (exact: every coeff is a multiple of alpha_b
         * after RoundB).  Public data -> a plain shift is fine. */
        for (k = 0; k < N; ++k)
            b1.coeffs[k] = b[i].coeffs[k] >> LOG2_ALPHA_B;
        poly_to_bytes(pk + SEEDBYTES + (size_t)i * POLYPK_PACKEDBYTES, &b1,
                      DB_BITS);
    }
}

int unpack_pk(uint8_t seedA[SEEDBYTES], poly b[EM],
              const uint8_t pk[CRYPTO_PUBLICKEYBYTES])
{
    unsigned i, k;
    uint32_t fail = 0;
    memcpy(seedA, pk, SEEDBYTES);
#ifdef SHUTTLE_PACK_SIMD
    if (DB_BITS == 12 || DB_BITS == 14) {
        const __m256i vhi = _mm256_set1_epi32(CEIL_Q_ALPHA_B - 1);
        __m256i vfail = _mm256_setzero_si256();
        for (i = 0; i < (unsigned)EM; ++i) {
            const uint8_t *in =
                pk + SEEDBYTES + (size_t)i * POLYPK_PACKEDBYTES;
            for (k = 0; k + 16u <= N; k += 8u) {
                __m256i u = (DB_BITS == 12)
                                ? unpack_d12_vec8(in + (k / 8u) * 12u)
                                : unpack_d14_vec8(in + (k / 8u) * 14u);
                vfail = _mm256_or_si256(vfail, _mm256_cmpgt_epi32(u, vhi));
                _mm256_storeu_si256((__m256i *)&b[i].coeffs[k],
                                    _mm256_slli_epi32(u, LOG2_ALPHA_B));
            }
            for (; k < N; k += 8u) {
                int32_t tmp8[8];
                unsigned j;
                unpack_group8(tmp8, in + (k / 8u) * (unsigned)DB_BITS,
                              DB_BITS);
                for (j = 0; j < 8u; ++j) {
                    fail |=
                        ct_range_reject(tmp8[j], 0, CEIL_Q_ALPHA_B - 1);
                    b[i].coeffs[k + j] = tmp8[j] << LOG2_ALPHA_B;
                }
            }
        }
        fail |= (uint32_t)(!_mm256_testz_si256(vfail, vfail));
        return fail ? -1 : 0;
    }
#endif
    for (i = 0; i < (unsigned)EM; ++i) {
        poly b1;
        bytes_to_poly(&b1, pk + SEEDBYTES + (size_t)i * POLYPK_PACKEDBYTES,
                      DB_BITS);
        for (k = 0; k < N; ++k) {
            /* RANGE-CHECK: b1 must be < ceil(q/alpha_b) (2^d_b over-covers
             * it).  Accumulate the reject decision; branch once at the
             * end.
             */
            fail |= ct_range_reject(b1.coeffs[k], 0, CEIL_Q_ALPHA_B - 1);
            /* Rescale *alpha_b; lands in [0,q) for a legal b1. */
            b[i].coeffs[k] = b1.coeffs[k] << LOG2_ALPHA_B;
        }
    }
    return fail ? -1 : 0;
}

/* ====================================================================== *
 *  Secret key                                                            *
 * ======================================================================
 */

void pack_sk(uint8_t sk[CRYPTO_SECRETKEYBYTES],
             const uint8_t seedA[SEEDBYTES], const poly b[EM],
             const uint8_t masterSeed[CHALLENGESEEDBYTES],
             const uint8_t tr[CHALLENGESEEDBYTES], const poly s[ELL],
             const poly ep[EM])
{
    unsigned i, k;
    size_t cur = 0;
    poly tmp;

    /* (1) seedA */
    memcpy(sk + cur, seedA, SEEDBYTES);
    cur += SEEDBYTES;

    /* (2) PolyToBytes(b/alpha_b, d_b) over EM polys (== pk body). */
    for (i = 0; i < (unsigned)EM; ++i) {
        for (k = 0; k < N; ++k)
            tmp.coeffs[k] = b[i].coeffs[k] >> LOG2_ALPHA_B;
        poly_to_bytes(sk + cur, &tmp, DB_BITS);
        cur += POLYPK_PACKEDBYTES;
    }

    /* (3) masterSeed (K) */
    memcpy(sk + cur, masterSeed, CHALLENGESEEDBYTES);
    cur += CHALLENGESEEDBYTES;

    /* (4) tr */
    memcpy(sk + cur, tr, CHALLENGESEEDBYTES);
    cur += CHALLENGESEEDBYTES;

    /* (5) PolyToBytes(s + BS_ENC, d_s) over ELL polys (shift into
     * [0, 2 BS_ENC] subset [0, 2^d_s)). */
    for (i = 0; i < (unsigned)ELL; ++i) {
        for (k = 0; k < N; ++k)
            tmp.coeffs[k] = s[i].coeffs[k] + BS_ENC;
        poly_to_bytes(sk + cur, &tmp, DS_BITS);
        cur += POLYS_PACKEDBYTES;
    }

    /* (6) PolyToBytes(e' + BE_ENC, d_e) over EM polys. */
    for (i = 0; i < (unsigned)EM; ++i) {
        for (k = 0; k < N; ++k)
            tmp.coeffs[k] = ep[i].coeffs[k] + BE_ENC;
        poly_to_bytes(sk + cur, &tmp, DE_BITS);
        cur += POLYE_PACKEDBYTES;
    }

    /* The byte cursor is data-independent; it must land exactly at the
     * declared sk size (layout-drift guard). */
    _Static_assert(SEEDBYTES + (size_t)EM * POLYPK_PACKEDBYTES +
                           2 * CHALLENGESEEDBYTES +
                           (size_t)ELL * POLYS_PACKEDBYTES +
                           (size_t)EM * POLYE_PACKEDBYTES ==
                       CRYPTO_SECRETKEYBYTES,
                   "skEncode layout must sum to CRYPTO_SECRETKEYBYTES");
    (void)cur;
    shuttle_zeroize(&tmp, sizeof(tmp)); /* held shifted s / e' coeffs */
}

int unpack_sk(uint8_t seedA[SEEDBYTES], poly b[EM],
              uint8_t masterSeed[CHALLENGESEEDBYTES],
              uint8_t tr[CHALLENGESEEDBYTES], poly s[ELL], poly ep[EM],
              const uint8_t sk[CRYPTO_SECRETKEYBYTES])
{
    unsigned i, k;
    size_t cur = 0;
    uint32_t fail = 0;

    /* (1) seedA */
    memcpy(seedA, sk + cur, SEEDBYTES);
    cur += SEEDBYTES;

#ifdef SHUTTLE_PACK_AVX512
    if (DB_BITS <= 15 && DS_BITS <= 15 && DE_BITS <= 15) {
        const __m512i vhi_b = _mm512_set1_epi32(CEIL_Q_ALPHA_B - 1);
        const __m512i vbs = _mm512_set1_epi32((int)BS_ENC);
        const __m512i vhi_s = _mm512_set1_epi32((int)(2 * BS_ENC));
        const __m512i vbe = _mm512_set1_epi32((int)BE_ENC);
        const __m512i vhi_e = _mm512_set1_epi32((int)(2 * BE_ENC));
        __mmask16 mfail = 0;
        __m512i lo, hi;

        /* (2) b/alpha_b -> range-check < ceil(q/alpha_b), rescale
         * *alpha_b. */
        for (i = 0; i < (unsigned)EM; ++i) {
            const uint8_t *in = sk + cur;
            for (k = 0; k < N; k += 32u) {
                unpack32_avx512(&lo, &hi, in + (k / 8u) * DB_BITS,
                                DB_BITS);
                mfail |= _mm512_cmpgt_epi32_mask(lo, vhi_b) |
                         _mm512_cmpgt_epi32_mask(hi, vhi_b);
                _mm512_storeu_si512((void *)&b[i].coeffs[k],
                                    _mm512_slli_epi32(lo, LOG2_ALPHA_B));
                _mm512_storeu_si512((void *)&b[i].coeffs[k + 16],
                                    _mm512_slli_epi32(hi, LOG2_ALPHA_B));
            }
            cur += POLYPK_PACKEDBYTES;
        }

        /* (3) masterSeed (K) */
        memcpy(masterSeed, sk + cur, CHALLENGESEEDBYTES);
        cur += CHALLENGESEEDBYTES;

        /* (4) tr */
        memcpy(tr, sk + cur, CHALLENGESEEDBYTES);
        cur += CHALLENGESEEDBYTES;

        /* (5) s : unshift -BS_ENC, range-check u in [0, 2*BS_ENC]; the
         * failure mask is accumulated without a branch. */
        for (i = 0; i < (unsigned)ELL; ++i) {
            const uint8_t *in = sk + cur;
            for (k = 0; k < N; k += 32u) {
                unpack32_avx512(&lo, &hi, in + (k / 8u) * DS_BITS,
                                DS_BITS);
                mfail |= _mm512_cmpgt_epi32_mask(lo, vhi_s) |
                         _mm512_cmpgt_epi32_mask(hi, vhi_s);
                _mm512_storeu_si512((void *)&s[i].coeffs[k],
                                    _mm512_sub_epi32(lo, vbs));
                _mm512_storeu_si512((void *)&s[i].coeffs[k + 16],
                                    _mm512_sub_epi32(hi, vbs));
            }
            cur += POLYS_PACKEDBYTES;
        }

        /* (6) e' : unshift -BE_ENC, range-check u in [0, 2*BE_ENC]. */
        for (i = 0; i < (unsigned)EM; ++i) {
            const uint8_t *in = sk + cur;
            for (k = 0; k < N; k += 32u) {
                unpack32_avx512(&lo, &hi, in + (k / 8u) * DE_BITS,
                                DE_BITS);
                mfail |= _mm512_cmpgt_epi32_mask(lo, vhi_e) |
                         _mm512_cmpgt_epi32_mask(hi, vhi_e);
                _mm512_storeu_si512((void *)&ep[i].coeffs[k],
                                    _mm512_sub_epi32(lo, vbe));
                _mm512_storeu_si512((void *)&ep[i].coeffs[k + 16],
                                    _mm512_sub_epi32(hi, vbe));
            }
            cur += POLYE_PACKEDBYTES;
        }

        (void)cur;
        fail = (uint32_t)(mfail != 0);
        return fail ? -1 : 0;
    }
#endif
#ifdef SHUTTLE_PACK_SIMD
    if ((DB_BITS == 12 || DB_BITS == 14) && DS_BITS == 5 && DE_BITS == 5) {
        const __m256i vhi_b = _mm256_set1_epi32(CEIL_Q_ALPHA_B - 1);
        const __m256i vbs = _mm256_set1_epi32((int)BS_ENC);
        const __m256i vhi_s = _mm256_set1_epi32((int)(2 * BS_ENC));
        const __m256i vbe = _mm256_set1_epi32((int)BE_ENC);
        const __m256i vhi_e = _mm256_set1_epi32((int)(2 * BE_ENC));
        __m256i vfail = _mm256_setzero_si256();
        int32_t tail8[8];

        /* (2) b/alpha_b -> range-check < ceil(q/alpha_b), rescale
         * *alpha_b. */
        for (i = 0; i < (unsigned)EM; ++i) {
            const uint8_t *in = sk + cur;
            for (k = 0; k + 16u <= N; k += 8u) {
                __m256i u = (DB_BITS == 12)
                                ? unpack_d12_vec8(in + (k / 8u) * 12u)
                                : unpack_d14_vec8(in + (k / 8u) * 14u);
                vfail =
                    _mm256_or_si256(vfail, _mm256_cmpgt_epi32(u, vhi_b));
                _mm256_storeu_si256((__m256i *)&b[i].coeffs[k],
                                    _mm256_slli_epi32(u, LOG2_ALPHA_B));
            }
            for (; k < N; k += 8u) {
                unsigned j;
                unpack_group8(tail8, in + (k / 8u) * (unsigned)DB_BITS,
                              DB_BITS);
                for (j = 0; j < 8u; ++j) {
                    fail |=
                        ct_range_reject(tail8[j], 0, CEIL_Q_ALPHA_B - 1);
                    b[i].coeffs[k + j] = tail8[j] << LOG2_ALPHA_B;
                }
            }
            cur += POLYPK_PACKEDBYTES;
        }

        /* (3) masterSeed (K) */
        memcpy(masterSeed, sk + cur, CHALLENGESEEDBYTES);
        cur += CHALLENGESEEDBYTES;

        /* (4) tr */
        memcpy(tr, sk + cur, CHALLENGESEEDBYTES);
        cur += CHALLENGESEEDBYTES;

        /* (5) s : unshift -BS_ENC, range-check u in [0, 2*BS_ENC]. */
        for (i = 0; i < (unsigned)ELL; ++i) {
            const uint8_t *in = sk + cur;
            for (k = 0; k + 32u <= N; k += 8u) {
                __m256i u = unpack_d5_vec8(in + (k / 8u) * 5u);
                vfail =
                    _mm256_or_si256(vfail, _mm256_cmpgt_epi32(u, vhi_s));
                _mm256_storeu_si256((__m256i *)&s[i].coeffs[k],
                                    _mm256_sub_epi32(u, vbs));
            }
            for (; k < N; k += 8u) {
                unsigned j;
                unpack_group8(tail8, in + (k / 8u) * 5u, 5u);
                for (j = 0; j < 8u; ++j) {
                    int32_t v = tail8[j] - BS_ENC;
                    fail |= ct_range_reject(v, -(int32_t)BS_ENC,
                                            (int32_t)BS_ENC);
                    s[i].coeffs[k + j] = v;
                }
            }
            cur += POLYS_PACKEDBYTES;
        }

        /* (6) e' : unshift -BE_ENC, range-check u in [0, 2*BE_ENC]. */
        for (i = 0; i < (unsigned)EM; ++i) {
            const uint8_t *in = sk + cur;
            for (k = 0; k + 32u <= N; k += 8u) {
                __m256i u = unpack_d5_vec8(in + (k / 8u) * 5u);
                vfail =
                    _mm256_or_si256(vfail, _mm256_cmpgt_epi32(u, vhi_e));
                _mm256_storeu_si256((__m256i *)&ep[i].coeffs[k],
                                    _mm256_sub_epi32(u, vbe));
            }
            for (; k < N; k += 8u) {
                unsigned j;
                unpack_group8(tail8, in + (k / 8u) * 5u, 5u);
                for (j = 0; j < 8u; ++j) {
                    int32_t v = tail8[j] - BE_ENC;
                    fail |= ct_range_reject(v, -(int32_t)BE_ENC,
                                            (int32_t)BE_ENC);
                    ep[i].coeffs[k + j] = v;
                }
            }
            cur += POLYE_PACKEDBYTES;
        }

        (void)cur;
        shuttle_zeroize(tail8, sizeof(tail8));
        fail |= (uint32_t)(!_mm256_testz_si256(vfail, vfail));
        return fail ? -1 : 0;
    }
#endif

    {
        poly t; /* scratch for decoded secret fields, wiped on return */

        /* (2) b/alpha_b -> range-check < ceil(q/alpha_b), rescale
         * *alpha_b. */
        for (i = 0; i < (unsigned)EM; ++i) {
            poly b1;
            bytes_to_poly(&b1, sk + cur, DB_BITS);
            for (k = 0; k < N; ++k) {
                fail |=
                    ct_range_reject(b1.coeffs[k], 0, CEIL_Q_ALPHA_B - 1);
                b[i].coeffs[k] = b1.coeffs[k] << LOG2_ALPHA_B;
            }
            cur += POLYPK_PACKEDBYTES;
        }

        /* (3) masterSeed (K) */
        memcpy(masterSeed, sk + cur, CHALLENGESEEDBYTES);
        cur += CHALLENGESEEDBYTES;

        /* (4) tr */
        memcpy(tr, sk + cur, CHALLENGESEEDBYTES);
        cur += CHALLENGESEEDBYTES;

        /* (5) s : unshift -BS_ENC, RANGE-CHECK into [-BS_ENC, BS_ENC]. */
        for (i = 0; i < (unsigned)ELL; ++i) {
            bytes_to_poly(&t, sk + cur, DS_BITS);
            for (k = 0; k < N; ++k) {
                int32_t v = t.coeffs[k] - BS_ENC;
                fail |=
                    ct_range_reject(v, -(int32_t)BS_ENC, (int32_t)BS_ENC);
                s[i].coeffs[k] = v;
            }
            cur += POLYS_PACKEDBYTES;
        }

        /* (6) e' : unshift -BE_ENC, RANGE-CHECK into [-BE_ENC, BE_ENC]. */
        for (i = 0; i < (unsigned)EM; ++i) {
            bytes_to_poly(&t, sk + cur, DE_BITS);
            for (k = 0; k < N; ++k) {
                int32_t v = t.coeffs[k] - BE_ENC;
                fail |=
                    ct_range_reject(v, -(int32_t)BE_ENC, (int32_t)BE_ENC);
                ep[i].coeffs[k] = v;
            }
            cur += POLYE_PACKEDBYTES;
        }

        (void)cur;
        shuttle_zeroize(&t, sizeof(t));
        return fail ? -1 : 0;
    }
}

/* ====================================================================== *
 *  Commitment                                                            *
 * ======================================================================
 */

void pack_com(uint8_t out[ENCODECOM_BYTES], const poly *comY_h,
              const poly *comY_0)
{
    /* EncodeCom = PolyToBytes(comY_h, d_h) || PolyToBytes(comY_0, 1).
     * Preconditions (caller-guaranteed): comY_h[k] in [0,H_h),
     * comY_0[k] in {0,1}.  The 1-bit comY_0 packing is the degenerate
     * d=1 case of poly_to_bytes. */
    poly_to_bytes(out, comY_h, DH_BITS);
    poly_to_bytes(out + POLYWH_PACKEDBYTES, comY_0, 1);
}

int unpack_com(poly *comY_h, poly *comY_0,
               const uint8_t in[ENCODECOM_BYTES])
{
    unsigned k;
    uint32_t fail = 0;

    /* comY_h: decode d_h-bit fields, then RANGE-CHECK each into [0, H_h).
     * H_h = 30/120/58 is NOT a power of two and d_h=5/7/6 over-covers it,
     * so the gap [H_h, 2^d_h) is a non-empty per-coeff reject region.  We
     * range-CHECK then REJECT -- we do NOT reduce mod H_h (that would
     * break injectivity -> SUF-CMA). */
    bytes_to_poly(comY_h, in, DH_BITS);
    for (k = 0; k < N; ++k)
        fail |= ct_range_reject(comY_h->coeffs[k], 0, (int32_t)HH - 1);

    /* comY_0: a 1-bit field, so every decoded value is in {0,1} -- the
     * range check is structurally a no-op (kept for symmetry / clarity).
     */
    bytes_to_poly(comY_0, in + POLYWH_PACKEDBYTES, 1);
    for (k = 0; k < N; ++k)
        fail |= ct_range_reject(comY_0->coeffs[k], 0, 1);

    return fail ? -1 : 0;
}

/* ====================================================================== *
 *  Signature serialization (sigEncode / sigDecode)                       *
 * ====================================================================== *
 *
 *  Symbol counts (logical order Q0 ++ Qs ++ h, polynomial-major then
 *  coefficient-major): the z0 block is the FIRST poly of z1; the z_s block
 * is the next ELL polys; the hint is EM polys.  z1 has Z1LEN = 1 + ELL
 * polys.
 */
#define SIG_NQ0 ((size_t)N)       /* z0 quotients: 1 poly       */
#define SIG_NQS ((size_t)ELL * N) /* z_s quotients: ELL polys   */
#define SIG_NH ((size_t)EM * N)   /* hint: EM polys             */
#define SIG_NTOT (SIG_NQ0 + SIG_NQS + SIG_NH)

/* sig_split_z: the signed-arithmetic block-adaptive peel.
 *   head = z >> b  (arithmetic shift = floor(z / 2^b) for negative z too);
 *   low  = z & (2^b - 1)  (always in [0, 2^b));
 * reconstruction z = (head << b) | low = 2^b*head + low, NO modular
 * reduction (Description.tex:2602 for the reconstruction line and the
 * canonical-decoding condition 2 at Description.tex:2621). */
static inline void sig_split_z(int32_t z, int b, int32_t *head,
                               int32_t *low)
{
    *head = z >> b; /* arithmetic shift */
    *low = z & ((1 << b) - 1);
}

static inline int32_t sig_join_z(int32_t head, int32_t low, int b)
{
    /* = 2^b*head + low, no modular reduction.  Done in UNSIGNED
     * arithmetic: `head` is a signed quotient whose low slot is negative
     * (RANS_Q0_LO is -24/-24/-37, RANS_QS_LO is -36/-41/-36), and
     * C99 6.5.7 makes left-shifting a negative value undefined behaviour
     * even though every compiler we use emits an arithmetic shift.  The
     * bit pattern (hence the reconstructed coefficient) is identical to
     * `(head << b) | low`; verified exhaustively over the reachable (head,
     * low, b) ranges. */
    return (int32_t)(((uint32_t)head << b) | (uint32_t)low);
}

/* pack_sig_zlow / unpack_sig_zlow: the raw low-bit body R, LSB-first per
 * the PolyToBytes convention.  Each poly's N coeffs contribute b low
 * bits, packed by the d-bit packer above with d = b. */
static void pack_sig_zlow(uint8_t *out, const poly *z1i, int b)
{
    /* poly_to_bytes masks each coefficient to its low b bits directly. */
    poly_to_bytes(out, z1i, (unsigned)b);
}
static void unpack_sig_zlow(poly *z1i, const uint8_t *in, int b)
{
    poly lo;
    bytes_to_poly(&lo, in, (unsigned)b);
    for (int k = 0; k < N; k++)
        z1i->coeffs[k] = sig_join_z(z1i->coeffs[k], lo.coeffs[k], b);
}

static void sig_clear_outputs(poly z1[Z1LEN], poly h[EM])
{
    memset(z1, 0, (size_t)Z1LEN * sizeof z1[0]);
    memset(h, 0, (size_t)EM * sizeof h[0]);
}

/* ---- RAW path (validation; un-rANS'd) ---- */
void pack_sig_raw(uint8_t *sig, const uint8_t seedC[CHALLENGESEEDBYTES],
                  const poly z1[Z1LEN], const poly h[EM])
{
    uint8_t *p = sig;
    int i, k;
    memcpy(p, seedC, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;
    /* z1: 2 bytes/coeff, little-endian signed int16 (centered coeffs fit).
     */
    for (i = 0; i < Z1LEN; i++) {
        for (k = 0; k < N; k++) {
            int16_t v = (int16_t)z1[i].coeffs[k];
            p[2 * k] = (uint8_t)((uint16_t)v & 0xff);
            p[2 * k + 1] = (uint8_t)(((uint16_t)v >> 8) & 0xff);
        }
        p += SIG_RAW_Z1_PACKEDBYTES;
    }
    /* hint: d_h-bit fields (in [0,H_h) by construction). */
    for (i = 0; i < EM; i++) {
        poly_to_bytes(p, &h[i], DH_BITS);
        p += SIG_RAW_H_PACKEDBYTES;
    }
}

int unpack_sig_raw(uint8_t seedC[CHALLENGESEEDBYTES], poly z1[Z1LEN],
                   poly h[EM], const uint8_t *sig)
{
    _Static_assert(
        (int64_t)SIG_RAW_Z1_BOUND * SIG_RAW_Z1_BOUND <= BV_SQ &&
            (int64_t)(SIG_RAW_Z1_BOUND + 1) * (SIG_RAW_Z1_BOUND + 1) >
                BV_SQ,
        "SIG_RAW_Z1_BOUND must equal floor(sqrt(BV_SQ))");
    const uint8_t *p = sig;
    int i, k;
    uint32_t fail = 0;
    memcpy(seedC, p, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;
    for (i = 0; i < Z1LEN; i++) {
        for (k = 0; k < N; k++) {
            uint16_t u =
                (uint16_t)p[2 * k] | ((uint16_t)p[2 * k + 1] << 8);
            int32_t v = (int32_t)(int16_t)u;
            z1[i].coeffs[k] = v;
            fail |= ct_range_reject(v, -(int32_t)SIG_RAW_Z1_BOUND,
                                    (int32_t)SIG_RAW_Z1_BOUND);
        }
        p += SIG_RAW_Z1_PACKEDBYTES;
    }
    /* hint: decode d_h-bit fields, RANGE-CHECK each into [0,H_h)
     * (never reduce mod H_h -- range-CHECK then reject). */
    for (i = 0; i < EM; i++) {
        bytes_to_poly(&h[i], p, DH_BITS);
        for (k = 0; k < N; k++)
            fail |= ct_range_reject(h[i].coeffs[k], 0, (int32_t)HH - 1);
        p += SIG_RAW_H_PACKEDBYTES;
    }
    if (fail) {
        sig_clear_outputs(z1, h);
        return -1;
    }
    return 0;
}

/* ---- Production path (rANS com + raw z-low) ---- */
/* Gather the merged symbol arrays from (z1, h): Q0 from z1[0], Qs from
 * z1[1..ELL], hint from h[0..EM-1]. */
static void sig_gather_symbols(const poly z1[Z1LEN], const poly h[EM],
                               int32_t *q0, int32_t *qs, int32_t *hh)
{
    int i, k;
    for (k = 0; k < N; k++) {
        int32_t head, low;
        sig_split_z(z1[0].coeffs[k], RANS_B0, &head, &low);
        q0[k] = head;
    }
    for (i = 0; i < ELL; i++)
        for (k = 0; k < N; k++) {
            int32_t head, low;
            sig_split_z(z1[i + 1].coeffs[k], RANS_BS, &head, &low);
            qs[(size_t)i * N + k] = head;
        }
    for (i = 0; i < EM; i++)
        for (k = 0; k < N; k++)
            hh[(size_t)i * N + k] = h[i].coeffs[k];
}

int pack_sig(uint8_t *sig, const uint8_t seedC[CHALLENGESEEDBYTES],
             const poly z1[Z1LEN], const poly h[EM])
{
    uint8_t *p = sig;
    int i, rc;
    int32_t q0[SIG_NQ0], qs[SIG_NQS], hh[SIG_NH];
    uint8_t rbuf[RANS_RESERVED_BYTES];
    size_t rlen;

    /* (1) Encode the self-delimiting rANS com region into a staging buffer
     * first so caller `sig` receives no partial bytes if encoding aborts
     * with -2 (out of support or reserve overflow). */
    sig_gather_symbols(z1, h, q0, qs, hh);
    rc = shuttle_rans_encode(rbuf, &rlen, RANS_RESERVED_BYTES, q0, qs, hh,
                             SIG_NQ0, SIG_NQS, SIG_NH);
    shuttle_zeroize(q0, sizeof(q0));
    shuttle_zeroize(qs, sizeof(qs));
    shuttle_zeroize(hh, sizeof(hh));
    if (rc != 0) {
        shuttle_zeroize(rbuf, sizeof(rbuf));
        return -2;
    }

    /* (2) Commit seedC verbatim prefix and rANS com region + zero pad. */
    memcpy(p, seedC, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;
    memcpy(p, rbuf, rlen);
    memset(p + rlen, 0, RANS_RESERVED_BYTES - rlen);
    shuttle_zeroize(rbuf, sizeof(rbuf));
    p += RANS_RESERVED_BYTES;

    /* (3) Raw low-bit body R: z0 block (b0), then z_s block (b_s). */
    pack_sig_zlow(p, &z1[0], RANS_B0);
    p += RANS_Z0_LO_PACKEDBYTES;
    for (i = 0; i < ELL; i++) {
        pack_sig_zlow(p, &z1[i + 1], RANS_BS);
        p += (RANS_ZS_LO_PACKEDBYTES / ELL);
    }

    _Static_assert(SIG_PACKED_BYTES == CRYPTO_BYTES,
                   "compact signature length must equal CRYPTO_BYTES");
    _Static_assert((N * RANS_B0) % 8 == 0,
                   "z0 low-bit body must have no spare padding bits");
    _Static_assert((N * RANS_BS) % 8 == 0,
                   "z_s low-bit body must have no spare padding bits");
    _Static_assert(RANS_ZS_LO_PACKEDBYTES % ELL == 0,
                   "z_s low-bit body must split evenly across ELL polys");
    return 0;
}

int unpack_sig(uint8_t seedC[CHALLENGESEEDBYTES], poly z1[Z1LEN],
               poly h[EM], const uint8_t *sig)
{
    const uint8_t *p = sig;
    int i;
    int32_t q0[SIG_NQ0], qs[SIG_NQS], hh[SIG_NH];
    uint32_t fail = 0;

    /* (1) seedC verbatim. */
    memcpy(seedC, p, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;

    /* (2) Self-delimiting canonical rANS decode over the fixed
     * RANS_RESERVED_BYTES container (no 2-byte length prefix).
     *
     * Canonicity argument (required for strong unforgeability):
     * Each signature has fixed byte length SIG_PACKED_BYTES partitioned
     * into (seedC, rp[0..RANS_RESERVED_BYTES), R_low).
     *   - seedC is verbatim.
     *   - R_low has exact byte widths N*RANS_B0/8 and ELL*N*RANS_BS/8
     *     with zero spare padding bits (asserted in pack_sig), so each
     *     z1 low-bit block is in 1-to-1 correspondence with its bytes.
     *   - For the fixed symbol count SIG_NQ0 + SIG_NQS + SIG_NH,
     *     shuttle_rans_decode checks initial states in [RANS_L,
     *     256*RANS_L), decodes exactly that many symbols stopping at byte
     *     cursor `consumed <= RANS_RESERVED_BYTES`, checks terminal
     *     states == RANS_L, and verifies every padding byte in
     *     rp[consumed..RANS_RESERVED_BYTES) is 0x00.
     *   - Given the table properties verified by check-rans-canon
     *     (consistent FREQ/CDF/SLOT and packed decode entries with decode
     *     biases 0..freq-1, and an encoder reciprocal step that equals
     *     exact division on the full post-renormalisation state range and
     *     is inverted by the decode step), decoding is the exact inverse
     *     of encoding on accepted containers: each decode step uniquely
     *     determines the prior state and the number of renormalisation
     *     bytes read, so walking back from terminal states == RANS_L
     *     uniquely pins `consumed` and every byte of rp[0..consumed),
     *     even if the final encoded byte is 0x00.
     * Combined with the zero-padding check on
     * [consumed, RANS_RESERVED_BYTES), the coding-support width invariant
     * (N_sym * 2^b < Q), and the hint range check into [0, H_h),
     * unpack_sig accepts `sig` only if `sig` is byte-for-byte identical
     * to pack_sig(seedC, z1, h); hence unpack_sig is injective on all
     * accepted signatures without a separate re-encode pass. */
    const uint8_t *rp = p;
    size_t consumed = 0;
    if (shuttle_rans_decode(q0, qs, hh, SIG_NQ0, SIG_NQS, SIG_NH, rp,
                            RANS_RESERVED_BYTES, &consumed) != 0) {
        sig_clear_outputs(z1, h);
        return -1;
    }
    p += RANS_RESERVED_BYTES;

    /* (3) Place decoded heads into z1, hint into h.  Per-block support is
     * guaranteed by the decode table (decoded quotient lands in
     * [LO, LO+N)); we additionally range-check the hint into [0, H_h)
     * (check then reject, NEVER reduce mod H_h). */
    for (int k = 0; k < N; k++)
        z1[0].coeffs[k] = q0[k];
    for (i = 0; i < ELL; i++)
        for (int k = 0; k < N; k++)
            z1[i + 1].coeffs[k] = qs[(size_t)i * N + k];
    for (i = 0; i < EM; i++)
        for (int k = 0; k < N; k++) {
            int32_t v = hh[(size_t)i * N + k];
            fail |= ct_range_reject(v, 0, (int32_t)HH - 1);
            h[i].coeffs[k] = v;
        }
    if (fail) {
        sig_clear_outputs(z1, h);
        return -1;
    }

    /* (4) Raw low-bit body R: reconstruct z = 2^b*head + low. */
    unpack_sig_zlow(&z1[0], p, RANS_B0);
    p += RANS_Z0_LO_PACKEDBYTES;
    for (i = 0; i < ELL; i++) {
        unpack_sig_zlow(&z1[i + 1], p, RANS_BS);
        p += (RANS_ZS_LO_PACKEDBYTES / ELL);
    }

    return 0;
}
