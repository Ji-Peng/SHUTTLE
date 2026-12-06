/*
 * sm3_lanes.h -- 8-lane SM3 compression for the scalar SM3 XOF (AVX2).
 *
 * sm3xof.c includes this header to run independent SM3 chains of one XOF
 * context side by side: the two counter chains of Hash_df, and the
 * output blocks SM3(V), SM3(V+1), ... of a multi-block squeeze. Each lane
 * is a complete SM3 computation; lane k reads only its own message
 * pointer, so the output is byte-identical to the scalar compression.
 *
 * The kernel works on 256-bit registers (8 x 32-bit lanes); rotates are
 * shift/shift/or. With two live chains it is about 1.2x faster than two
 * scalar compressions, with eight about 5x.
 *
 * Interface (shared with ref/sm3_lanes.h and avx512/sm3_lanes.h):
 *   SM3L_LANES       number of lanes (0: no lane kernel)
 *   sm3l_state       lane state, word j of all lanes in s[j]
 *   sm3l_init        set every lane to the SM3 initial value
 *   sm3l_compress    absorb nblk 64-byte blocks; lane k reads m[k]
 *   sm3l_store       write the big-endian digest of every lane
 * Message bytes, block counts and lane pointers are not secret-dependent
 * in control flow: every lane runs the same instruction sequence.
 */
#ifndef SHUTTLE_SM3_LANES_H
#define SHUTTLE_SM3_LANES_H

#include <stddef.h>
#include <stdint.h>

#if defined(__AVX2__)

#    include <immintrin.h>

#    include "zeroize.h"

#    define SM3L_LANES 8

typedef struct {
    __m256i s[8];
} sm3l_state;

/* SM3 round constant T_j rotated left by j mod 32, as a constant
 * expression. */
#    define SM3L_TJ(j)                                            \
        ((((j) < 16 ? 0x79CC4519U : 0x7A879D8AU) << ((j) % 32)) | \
         (((j) < 16 ? 0x79CC4519U : 0x7A879D8AU) >>               \
          ((32 - (j) % 32) % 32)))

#    define SM3L_X(a, b) _mm256_xor_si256((a), (b))
#    define SM3L_A(a, b) _mm256_add_epi32((a), (b))
#    define SM3L_ROL(x, n)                           \
        _mm256_or_si256(_mm256_slli_epi32((x), (n)), \
                        _mm256_srli_epi32((x), 32 - (n)))
#    define SM3L_XOR3(a, b, c) SM3L_X(SM3L_X((a), (b)), (c))
/* Majority of (a, b, c). */
#    define SM3L_FF1(a, b, c)                       \
        _mm256_or_si256(_mm256_and_si256((a), (b)), \
                        _mm256_and_si256(_mm256_or_si256((a), (b)), (c)))
/* ((f ^ g) & e) ^ g, i.e. e ? f : g. */
#    define SM3L_GG1(e, f, g) \
        SM3L_X(_mm256_and_si256(SM3L_X((f), (g)), (e)), (g))
#    define SM3L_FF0(a, b, c) SM3L_XOR3((a), (b), (c))
#    define SM3L_GG0(e, f, g) SM3L_XOR3((e), (f), (g))
#    define SM3L_P0(x) SM3L_XOR3((x), SM3L_ROL((x), 9), SM3L_ROL((x), 17))
#    define SM3L_P1(x) SM3L_XOR3((x), SM3L_ROL((x), 15), SM3L_ROL((x), 23))

/* One round on rotating register names; see sm3_compress in sm3xof.c. */
#    define SM3L_ROUND(A, B, C, D, E, F, G, H, FF, GG, j, wj, wj4)     \
        do {                                                           \
            __m256i a12_ = SM3L_ROL(A, 12);                            \
            __m256i ss1_ = SM3L_ROL(                                   \
                SM3L_A(a12_,                                           \
                       SM3L_A(E, _mm256_set1_epi32((int)SM3L_TJ(j)))), \
                7);                                                    \
            __m256i ss2_ = SM3L_X(ss1_, a12_);                         \
            __m256i tt1_ = SM3L_A(                                     \
                SM3L_A(SM3L_A(FF(A, B, C), D), SM3L_X((wj), (wj4))),   \
                ss2_);                                                 \
            __m256i tt2_ =                                             \
                SM3L_A(SM3L_A(SM3L_A(GG(E, F, G), H), (wj)), ss1_);    \
            B = SM3L_ROL(B, 9);                                        \
            F = SM3L_ROL(F, 19);                                       \
            D = tt1_;                                                  \
            H = SM3L_P0(tt2_);                                         \
        } while (0)

#    define SM3L_EXPAND(i)                                         \
        (w[(i)&15] = SM3L_XOR3(                                    \
             SM3L_P1(SM3L_XOR3(w[(i)&15], w[((i) + 7) & 15],       \
                               SM3L_ROL(w[((i) + 13) & 15], 15))), \
             SM3L_ROL(w[((i) + 3) & 15], 7), w[((i) + 10) & 15]))
#    define SM3L_WJ4(j) \
        (((j) + 4 < 16) ? w[((j) + 4) & 15] : SM3L_EXPAND((j) + 4))
#    define SM3L_ROUND4(FF, GG, j)                                 \
        SM3L_ROUND(a, b, c, d, e, f, g, h, FF, GG, (j), w[(j)&15], \
                   SM3L_WJ4(j));                                   \
        SM3L_ROUND(d, a, b, c, h, e, f, g, FF, GG, (j) + 1,        \
                   w[((j) + 1) & 15], SM3L_WJ4((j) + 1));          \
        SM3L_ROUND(c, d, a, b, g, h, e, f, FF, GG, (j) + 2,        \
                   w[((j) + 2) & 15], SM3L_WJ4((j) + 2));          \
        SM3L_ROUND(b, c, d, a, f, g, h, e, FF, GG, (j) + 3,        \
                   w[((j) + 3) & 15], SM3L_WJ4((j) + 3))

/* In-place 8x8 transpose of 32-bit words. */
static inline void sm3l_transpose8(__m256i v[8])
{
    __m256i t0 = _mm256_unpacklo_epi32(v[0], v[1]);
    __m256i t1 = _mm256_unpackhi_epi32(v[0], v[1]);
    __m256i t2 = _mm256_unpacklo_epi32(v[2], v[3]);
    __m256i t3 = _mm256_unpackhi_epi32(v[2], v[3]);
    __m256i t4 = _mm256_unpacklo_epi32(v[4], v[5]);
    __m256i t5 = _mm256_unpackhi_epi32(v[4], v[5]);
    __m256i t6 = _mm256_unpacklo_epi32(v[6], v[7]);
    __m256i t7 = _mm256_unpackhi_epi32(v[6], v[7]);
    __m256i s0 = _mm256_unpacklo_epi64(t0, t2);
    __m256i s1 = _mm256_unpackhi_epi64(t0, t2);
    __m256i s2 = _mm256_unpacklo_epi64(t1, t3);
    __m256i s3 = _mm256_unpackhi_epi64(t1, t3);
    __m256i s4 = _mm256_unpacklo_epi64(t4, t6);
    __m256i s5 = _mm256_unpackhi_epi64(t4, t6);
    __m256i s6 = _mm256_unpacklo_epi64(t5, t7);
    __m256i s7 = _mm256_unpackhi_epi64(t5, t7);
    v[0] = _mm256_permute2x128_si256(s0, s4, 0x20);
    v[1] = _mm256_permute2x128_si256(s1, s5, 0x20);
    v[2] = _mm256_permute2x128_si256(s2, s6, 0x20);
    v[3] = _mm256_permute2x128_si256(s3, s7, 0x20);
    v[4] = _mm256_permute2x128_si256(s0, s4, 0x31);
    v[5] = _mm256_permute2x128_si256(s1, s5, 0x31);
    v[6] = _mm256_permute2x128_si256(s2, s6, 0x31);
    v[7] = _mm256_permute2x128_si256(s3, s7, 0x31);
}

static inline __m256i sm3l_bswap_mask(void)
{
    return _mm256_setr_epi8(3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8, 15, 14,
                            13, 12, 3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8,
                            15, 14, 13, 12);
}

static inline void sm3l_init(sm3l_state *st)
{
    st->s[0] = _mm256_set1_epi32((int)0x7380166FU);
    st->s[1] = _mm256_set1_epi32((int)0x4914B2B9U);
    st->s[2] = _mm256_set1_epi32((int)0x172442D7U);
    st->s[3] = _mm256_set1_epi32((int)0xDA8A0600U);
    st->s[4] = _mm256_set1_epi32((int)0xA96F30BCU);
    st->s[5] = _mm256_set1_epi32((int)0x163138AAU);
    st->s[6] = _mm256_set1_epi32((int)0xE38DEE4DU);
    st->s[7] = _mm256_set1_epi32((int)0xB0FB0E4EU);
}

static void sm3l_compress(sm3l_state *st, const uint8_t *const m[8],
                          size_t nblk)
{
    const __m256i bswap = sm3l_bswap_mask();
    __m256i w[16];
    size_t blk;
    int k;

    for (blk = 0; blk < nblk; blk++) {
        __m256i a, b, c, d, e, f, g, h;

        for (k = 0; k < 8; k++) {
            w[k] = _mm256_loadu_si256(
                (const __m256i *)(const void *)(m[k] + 64u * blk));
            w[8 + k] = _mm256_loadu_si256(
                (const __m256i *)(const void *)(m[k] + 64u * blk + 32u));
        }
        sm3l_transpose8(w);
        sm3l_transpose8(w + 8);
        for (k = 0; k < 16; k++) {
            w[k] = _mm256_shuffle_epi8(w[k], bswap);
        }

        a = st->s[0];
        b = st->s[1];
        c = st->s[2];
        d = st->s[3];
        e = st->s[4];
        f = st->s[5];
        g = st->s[6];
        h = st->s[7];

        SM3L_ROUND4(SM3L_FF0, SM3L_GG0, 0);
        SM3L_ROUND4(SM3L_FF0, SM3L_GG0, 4);
        SM3L_ROUND4(SM3L_FF0, SM3L_GG0, 8);
        SM3L_ROUND4(SM3L_FF0, SM3L_GG0, 12);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 16);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 20);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 24);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 28);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 32);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 36);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 40);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 44);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 48);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 52);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 56);
        SM3L_ROUND4(SM3L_FF1, SM3L_GG1, 60);

        st->s[0] = SM3L_X(st->s[0], a);
        st->s[1] = SM3L_X(st->s[1], b);
        st->s[2] = SM3L_X(st->s[2], c);
        st->s[3] = SM3L_X(st->s[3], d);
        st->s[4] = SM3L_X(st->s[4], e);
        st->s[5] = SM3L_X(st->s[5], f);
        st->s[6] = SM3L_X(st->s[6], g);
        st->s[7] = SM3L_X(st->s[7], h);
    }
    shuttle_zeroize(w, sizeof(w));
}

/* dg[k] = big-endian SM3 digest held in lane k. */
static inline void sm3l_store(const sm3l_state *st, uint8_t dg[8][32])
{
    const __m256i bswap = sm3l_bswap_mask();
    __m256i v[8];
    int k;

    for (k = 0; k < 8; k++) {
        v[k] = st->s[k];
    }
    sm3l_transpose8(v);
    for (k = 0; k < 8; k++) {
        _mm256_storeu_si256((__m256i *)(void *)dg[k],
                            _mm256_shuffle_epi8(v[k], bswap));
    }
    shuttle_zeroize(v, sizeof(v));
}

#else
/* Built without AVX2: the XOF keeps its scalar chains. */
#    define SM3L_LANES 0
#endif

#endif /* SHUTTLE_SM3_LANES_H */
