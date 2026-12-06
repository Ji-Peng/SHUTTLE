/*
 * keccakf1600x8.c -- 8-way (AVX-512) Keccak-f[1600] permutation, 24
 * rounds.
 *
 * Zero-spill 24-round pure pi-renaming schedule over all 32 ZMM
 * registers:
 *   - On GCC: 31-ZMM in-place Theta (XOR3 with C[x-1] and ROL(C[x+1], 1))
 *     followed by 2-temporary in-place Rho+Chi (peak 31 live ZMMs, 0
 *     stack spills, 120 fewer vpxorq instructions per permutation).
 *   - On Clang: 32-ZMM Theta D[0..4] + per-row XOR+ROL+Chi with 2
 *     temporaries (peak 32 live ZMMs, 0 stack spills, keeping Port-0
 *     rotates interleaved with Port-0/5 XOR/Chi across each row).
 *
 * Reads the single shared KeccakF_RoundConstants table from fips202.c
 * (no duplicate round-constant table).
 */
#include <immintrin.h>
#include <stdint.h>

#include "fips202.h" /* KeccakF_RoundConstants (single shared RC table) */
#include "fips202x8.h" /* FIPS202X8_NAMESPACE */
#include "zeroize.h"

typedef __m512i V512;

#define XOR(a, b) _mm512_xor_si512((a), (b))
#define XOR3(a, b, c) _mm512_ternarylogic_epi64((a), (b), (c), 0x96)
#define XOR5(a, b, c, d, e) XOR3(XOR3((a), (b), (c)), (d), (e))
#define ROL(a, offset) _mm512_rol_epi64((a), (offset))
#define CHI(a, b, c) _mm512_ternarylogic_epi64((a), (b), (c), 0xD2)
#define CONST8_64(a) _mm512_set1_epi64((long long)(a))

static inline V512 xor_rc64(V512 a, const uint64_t *rcp)
{
    __asm__("vpxorq %1%{1to8%}, %0, %0" : "+v"(a) : "m"(*rcp));
    return a;
}

/* Export under the fips202x8 namespace (matches the extern in
 * fips202x8.c). */
#define KeccakP1600times8_PermuteAll_24rounds \
    FIPS202X8_NAMESPACE(KeccakP1600times8_PermuteAll_24rounds)

#define K8_IOTA(x, rn) XOR((x), CONST8_64(KeccakF_RoundConstants[(rn)]))

#if defined(__clang__)

#    define K8_ROW0(a, e, o, i, u, rn)               \
        do {                                         \
            s##a = XOR(s##a, d0);                    \
            t0 = ROL(XOR(s##e, d1), 44);             \
            t1 = ROL(XOR(s##o, d2), 43);             \
            s##i = ROL(XOR(s##i, d3), 21);           \
            s##u = ROL(XOR(s##u, d4), 14);           \
            s##e = CHI(t0, t1, s##i);                \
            s##o = CHI(t1, s##i, s##u);              \
            s##i = CHI(s##i, s##u, s##a);            \
            s##u = CHI(s##u, s##a, t0);              \
            s##a = K8_IOTA(CHI(s##a, t0, t1), (rn)); \
        } while (0)

#    define K8_ROW(a, e, o, i, u, da, de, do_, di, du, r0, r1, r2, r3, \
                   r4)                                                 \
        do {                                                           \
            t0 = ROL(XOR(s##e, de), (r1));                             \
            t1 = ROL(XOR(s##o, do_), (r2));                            \
            s##i = ROL(XOR(s##i, di), (r3));                           \
            s##u = ROL(XOR(s##u, du), (r4));                           \
            s##a = ROL(XOR(s##a, da), (r0));                           \
            s##e = CHI(t0, t1, s##i);                                  \
            s##o = CHI(t1, s##i, s##u);                                \
            s##i = CHI(s##i, s##u, s##a);                              \
            s##u = CHI(s##u, s##a, t0);                                \
            s##a = CHI(s##a, t0, t1);                                  \
        } while (0)

#    define K8_ROUND(a0, a1, a2, a3, a4, b0, b1, b2, b3, b4, p0, p1, p2,  \
                     p3, p4, e0, e1, e2, e3, e4, f0, f1, f2, f3, f4, rn)  \
        do {                                                              \
            d0 = XOR5(s##a0, s##a1, s##a2, s##a3, s##a4);                 \
            d1 = XOR5(s##b0, s##b1, s##b2, s##b3, s##b4);                 \
            d2 = XOR5(s##p0, s##p1, s##p2, s##p3, s##p4);                 \
            d3 = XOR5(s##e0, s##e1, s##e2, s##e3, s##e4);                 \
            d4 = XOR5(s##f0, s##f1, s##f2, s##f3, s##f4);                 \
            t0 = d0;                                                      \
            t1 = d1;                                                      \
            d0 = XOR(ROL(d1, 1), d4);                                     \
            d1 = XOR(ROL(d2, 1), t0);                                     \
            t0 = XOR(ROL(t0, 1), d3);                                     \
            d4 = XOR(ROL(d4, 1), d2);                                     \
            d2 = XOR(ROL(d3, 1), t1);                                     \
            d3 = d4;                                                      \
            d4 = t0;                                                      \
            K8_ROW0(a0, b1, p2, e3, f4, (rn));                            \
            K8_ROW(e0, f1, a2, b3, p4, d3, d4, d0, d1, d2, 28, 20, 3, 45, \
                   61);                                                   \
            K8_ROW(b0, p1, e2, f3, a4, d1, d2, d3, d4, d0, 1, 6, 25, 8,   \
                   18);                                                   \
            K8_ROW(f0, a1, b2, p3, e4, d4, d0, d1, d2, d3, 27, 36, 10,    \
                   15, 56);                                               \
            K8_ROW(p0, e1, f2, a3, b4, d2, d3, d4, d0, d1, 62, 55, 39,    \
                   41, 2);                                                \
        } while (0)

#else /* GCC: 31-ZMM in-place Theta(XOR3) + 2-temp Rho+Chi */

#    define K8_THETA_COL(a, e, o, i, u, nxt, prv) \
        do {                                      \
            ct = ROL(c##nxt, 1);                  \
            s##a = XOR3(s##a, c##prv, ct);        \
            s##e = XOR3(s##e, c##prv, ct);        \
            s##o = XOR3(s##o, c##prv, ct);        \
            s##i = XOR3(s##i, c##prv, ct);        \
            s##u = XOR3(s##u, c##prv, ct);        \
        } while (0)

#    define K8_ROW0(a, e, o, i, u, rn)               \
        do {                                         \
            c1 = ROL(s##e, 44);                      \
            c2 = ROL(s##o, 43);                      \
            s##i = ROL(s##i, 21);                    \
            s##u = ROL(s##u, 14);                    \
            s##e = CHI(c1, c2, s##i);                \
            s##o = CHI(c2, s##i, s##u);              \
            s##i = CHI(s##i, s##u, s##a);            \
            s##u = CHI(s##u, s##a, c1);              \
            s##a = K8_IOTA(CHI(s##a, c1, c2), (rn)); \
        } while (0)

#    define K8_ROW(a, e, o, i, u, r0, r1, r2, r3, r4) \
        do {                                          \
            c1 = ROL(s##e, (r1));                     \
            c2 = ROL(s##o, (r2));                     \
            s##i = ROL(s##i, (r3));                   \
            s##u = ROL(s##u, (r4));                   \
            s##a = ROL(s##a, (r0));                   \
            s##e = CHI(c1, c2, s##i);                 \
            s##o = CHI(c2, s##i, s##u);               \
            s##i = CHI(s##i, s##u, s##a);             \
            s##u = CHI(s##u, s##a, c1);               \
            s##a = CHI(s##a, c1, c2);                 \
        } while (0)

#    define K8_ROUND(a0, a1, a2, a3, a4, b0, b1, b2, b3, b4, p0, p1, p2, \
                     p3, p4, e0, e1, e2, e3, e4, f0, f1, f2, f3, f4, rn) \
        do {                                                             \
            c0 = XOR5(s##a0, s##a1, s##a2, s##a3, s##a4);                \
            c1 = XOR5(s##b0, s##b1, s##b2, s##b3, s##b4);                \
            c2 = XOR5(s##p0, s##p1, s##p2, s##p3, s##p4);                \
            c3 = XOR5(s##e0, s##e1, s##e2, s##e3, s##e4);                \
            c4 = XOR5(s##f0, s##f1, s##f2, s##f3, s##f4);                \
            K8_THETA_COL(a0, a1, a2, a3, a4, 1, 4);                      \
            K8_THETA_COL(b0, b1, b2, b3, b4, 2, 0);                      \
            K8_THETA_COL(p0, p1, p2, p3, p4, 3, 1);                      \
            K8_THETA_COL(e0, e1, e2, e3, e4, 4, 2);                      \
            K8_THETA_COL(f0, f1, f2, f3, f4, 0, 3);                      \
            K8_ROW0(a0, b1, p2, e3, f4, (rn));                           \
            K8_ROW(e0, f1, a2, b3, p4, 28, 20, 3, 45, 61);               \
            K8_ROW(b0, p1, e2, f3, a4, 1, 6, 25, 8, 18);                 \
            K8_ROW(f0, a1, b2, p3, e4, 27, 36, 10, 15, 56);              \
            K8_ROW(p0, e1, f2, a3, b4, 62, 55, 39, 41, 2);               \
        } while (0)

#endif /* __clang__ */

/* Pure pi-renaming across 24 rounds (order-24 cycle returns all 25 state
 * registers to their starting positions with zero register copies). */
#define K8_PERMUTE24()                                                   \
    do {                                                                 \
        K8_ROUND(00, 01, 02, 03, 04, 10, 11, 12, 13, 14, 20, 21, 22, 23, \
                 24, 30, 31, 32, 33, 34, 40, 41, 42, 43, 44, 0);         \
        K8_ROUND(00, 30, 10, 40, 20, 11, 41, 21, 01, 31, 22, 02, 32, 12, \
                 42, 33, 13, 43, 23, 03, 44, 24, 04, 34, 14, 1);         \
        K8_ROUND(00, 33, 11, 44, 22, 41, 24, 02, 30, 13, 32, 10, 43, 21, \
                 04, 23, 01, 34, 12, 40, 14, 42, 20, 03, 31, 2);         \
        K8_ROUND(00, 23, 41, 14, 32, 24, 42, 10, 33, 01, 43, 11, 34, 02, \
                 20, 12, 30, 03, 21, 44, 31, 04, 22, 40, 13, 3);         \
        K8_ROUND(00, 12, 24, 31, 43, 42, 04, 11, 23, 30, 34, 41, 03, 10, \
                 22, 21, 33, 40, 02, 14, 13, 20, 32, 44, 01, 4);         \
        K8_ROUND(00, 21, 42, 13, 34, 04, 20, 41, 12, 33, 03, 24, 40, 11, \
                 32, 02, 23, 44, 10, 31, 01, 22, 43, 14, 30, 5);         \
        K8_ROUND(00, 02, 04, 01, 03, 20, 22, 24, 21, 23, 40, 42, 44, 41, \
                 43, 10, 12, 14, 11, 13, 30, 32, 34, 31, 33, 6);         \
        K8_ROUND(00, 10, 20, 30, 40, 22, 32, 42, 02, 12, 44, 04, 14, 24, \
                 34, 11, 21, 31, 41, 01, 33, 43, 03, 13, 23, 7);         \
        K8_ROUND(00, 11, 22, 33, 44, 32, 43, 04, 10, 21, 14, 20, 31, 42, \
                 03, 41, 02, 13, 24, 30, 23, 34, 40, 01, 12, 8);         \
        K8_ROUND(00, 41, 32, 23, 14, 43, 34, 20, 11, 02, 31, 22, 13, 04, \
                 40, 24, 10, 01, 42, 33, 12, 03, 44, 30, 21, 9);         \
        K8_ROUND(00, 24, 43, 12, 31, 34, 03, 22, 41, 10, 13, 32, 01, 20, \
                 44, 42, 11, 30, 04, 23, 21, 40, 14, 33, 02, 10);        \
        K8_ROUND(00, 42, 34, 21, 13, 03, 40, 32, 24, 11, 01, 43, 30, 22, \
                 14, 04, 41, 33, 20, 12, 02, 44, 31, 23, 10, 11);        \
        K8_ROUND(00, 04, 03, 02, 01, 40, 44, 43, 42, 41, 30, 34, 33, 32, \
                 31, 20, 24, 23, 22, 21, 10, 14, 13, 12, 11, 12);        \
        K8_ROUND(00, 20, 40, 10, 30, 44, 14, 34, 04, 24, 33, 03, 23, 43, \
                 13, 22, 42, 12, 32, 02, 11, 31, 01, 21, 41, 13);        \
        K8_ROUND(00, 22, 44, 11, 33, 14, 31, 03, 20, 42, 23, 40, 12, 34, \
                 01, 32, 04, 21, 43, 10, 41, 13, 30, 02, 24, 14);        \
        K8_ROUND(00, 32, 14, 41, 23, 31, 13, 40, 22, 04, 12, 44, 21, 03, \
                 30, 43, 20, 02, 34, 11, 24, 01, 33, 10, 42, 15);        \
        K8_ROUND(00, 43, 31, 24, 12, 13, 01, 44, 32, 20, 21, 14, 02, 40, \
                 33, 34, 22, 10, 03, 41, 42, 30, 23, 11, 04, 16);        \
        K8_ROUND(00, 34, 13, 42, 21, 01, 30, 14, 43, 22, 02, 31, 10, 44, \
                 23, 03, 32, 11, 40, 24, 04, 33, 12, 41, 20, 17);        \
        K8_ROUND(00, 03, 01, 04, 02, 30, 33, 31, 34, 32, 10, 13, 11, 14, \
                 12, 40, 43, 41, 44, 42, 20, 23, 21, 24, 22, 18);        \
        K8_ROUND(00, 40, 30, 20, 10, 33, 23, 13, 03, 43, 11, 01, 41, 31, \
                 21, 44, 34, 24, 14, 04, 22, 12, 02, 42, 32, 19);        \
        K8_ROUND(00, 44, 33, 22, 11, 23, 12, 01, 40, 34, 41, 30, 24, 13, \
                 02, 14, 03, 42, 31, 20, 32, 21, 10, 04, 43, 20);        \
        K8_ROUND(00, 14, 23, 32, 41, 12, 21, 30, 44, 03, 24, 33, 42, 01, \
                 10, 31, 40, 04, 13, 22, 43, 02, 11, 20, 34, 21);        \
        K8_ROUND(00, 31, 12, 43, 24, 21, 02, 33, 14, 40, 42, 23, 04, 30, \
                 11, 13, 44, 20, 01, 32, 34, 10, 41, 22, 03, 22);        \
        K8_ROUND(00, 13, 21, 34, 42, 02, 10, 23, 31, 44, 04, 12, 20, 33, \
                 41, 01, 14, 22, 30, 43, 03, 11, 24, 32, 40, 23);        \
    } while (0)

void KeccakP1600times8_PermuteAll_24rounds(void *states)
{
    V512 *st = (V512 *)states;
    V512 s00 = st[0], s10 = st[1], s20 = st[2], s30 = st[3], s40 = st[4];
    V512 s01 = st[5], s11 = st[6], s21 = st[7], s31 = st[8], s41 = st[9];
    V512 s02 = st[10], s12 = st[11], s22 = st[12], s32 = st[13],
         s42 = st[14];
    V512 s03 = st[15], s13 = st[16], s23 = st[17], s33 = st[18],
         s43 = st[19];
    V512 s04 = st[20], s14 = st[21], s24 = st[22], s34 = st[23],
         s44 = st[24];
#if defined(__clang__)
    V512 d0, d1, d2, d3, d4, t0, t1;
#else
    V512 ct, c0, c1, c2, c3, c4;
#endif

    K8_PERMUTE24();

    st[0] = s00;
    st[1] = s10;
    st[2] = s20;
    st[3] = s30;
    st[4] = s40;
    st[5] = s01;
    st[6] = s11;
    st[7] = s21;
    st[8] = s31;
    st[9] = s41;
    st[10] = s02;
    st[11] = s12;
    st[12] = s22;
    st[13] = s32;
    st[14] = s42;
    st[15] = s03;
    st[16] = s13;
    st[17] = s23;
    st[18] = s33;
    st[19] = s43;
    st[20] = s04;
    st[21] = s14;
    st[22] = s24;
    st[23] = s34;
    st[24] = s44;
}

/* Split even/odd 8x8 64-bit transpose using <= 5 temporary ZMMs so all 25
 * Keccak state ZMMs stay resident with zero stack spills. */
static inline void transpose8x8_contig_lowreg(uint8_t *dst, size_t stride,
                                              size_t off, V512 r0, V512 r1,
                                              V512 r2, V512 r3, V512 r4,
                                              V512 r5, V512 r6, V512 r7)
{
    V512 a = _mm512_unpacklo_epi64(r0, r1);
    V512 b = _mm512_unpacklo_epi64(r2, r3);
    V512 u0 = _mm512_shuffle_i64x2(a, b, 0x88);
    V512 u2 = _mm512_shuffle_i64x2(a, b, 0xDD);
    a = _mm512_unpacklo_epi64(r4, r5);
    b = _mm512_unpacklo_epi64(r6, r7);
    {
        V512 u4 = _mm512_shuffle_i64x2(a, b, 0x88);
        V512 u6 = _mm512_shuffle_i64x2(a, b, 0xDD);
        _mm512_storeu_si512((void *)(dst + 0 * stride + off),
                            _mm512_shuffle_i64x2(u0, u4, 0x88));
        _mm512_storeu_si512((void *)(dst + 4 * stride + off),
                            _mm512_shuffle_i64x2(u0, u4, 0xDD));
        _mm512_storeu_si512((void *)(dst + 2 * stride + off),
                            _mm512_shuffle_i64x2(u2, u6, 0x88));
        _mm512_storeu_si512((void *)(dst + 6 * stride + off),
                            _mm512_shuffle_i64x2(u2, u6, 0xDD));
    }

    a = _mm512_unpackhi_epi64(r0, r1);
    b = _mm512_unpackhi_epi64(r2, r3);
    u0 = _mm512_shuffle_i64x2(a, b, 0x88);
    u2 = _mm512_shuffle_i64x2(a, b, 0xDD);
    a = _mm512_unpackhi_epi64(r4, r5);
    b = _mm512_unpackhi_epi64(r6, r7);
    {
        V512 u4 = _mm512_shuffle_i64x2(a, b, 0x88);
        V512 u6 = _mm512_shuffle_i64x2(a, b, 0xDD);
        _mm512_storeu_si512((void *)(dst + 1 * stride + off),
                            _mm512_shuffle_i64x2(u0, u4, 0x88));
        _mm512_storeu_si512((void *)(dst + 5 * stride + off),
                            _mm512_shuffle_i64x2(u0, u4, 0xDD));
        _mm512_storeu_si512((void *)(dst + 3 * stride + off),
                            _mm512_shuffle_i64x2(u2, u6, 0x88));
        _mm512_storeu_si512((void *)(dst + 7 * stride + off),
                            _mm512_shuffle_i64x2(u2, u6, 0xDD));
    }
}

static inline void transpose4x8_contig_lowreg(uint8_t *dst, size_t stride,
                                              size_t off, V512 r0, V512 r1,
                                              V512 r2, V512 r3)
{
    V512 a = _mm512_unpacklo_epi64(r0, r1);
    V512 b = _mm512_unpacklo_epi64(r2, r3);
    {
        __m256i a0 = _mm512_castsi512_si256(a);
        __m256i b0 = _mm512_castsi512_si256(b);
        _mm256_storeu_si256((__m256i_u *)(dst + 0 * stride + off),
                            _mm256_permute2x128_si256(a0, b0, 0x20));
        _mm256_storeu_si256((__m256i_u *)(dst + 2 * stride + off),
                            _mm256_permute2x128_si256(a0, b0, 0x31));
    }
    {
        __m256i a1 = _mm512_extracti64x4_epi64(a, 1);
        __m256i b1 = _mm512_extracti64x4_epi64(b, 1);
        _mm256_storeu_si256((__m256i_u *)(dst + 4 * stride + off),
                            _mm256_permute2x128_si256(a1, b1, 0x20));
        _mm256_storeu_si256((__m256i_u *)(dst + 6 * stride + off),
                            _mm256_permute2x128_si256(a1, b1, 0x31));
    }

    a = _mm512_unpackhi_epi64(r0, r1);
    b = _mm512_unpackhi_epi64(r2, r3);
    {
        __m256i a0 = _mm512_castsi512_si256(a);
        __m256i b0 = _mm512_castsi512_si256(b);
        _mm256_storeu_si256((__m256i_u *)(dst + 1 * stride + off),
                            _mm256_permute2x128_si256(a0, b0, 0x20));
        _mm256_storeu_si256((__m256i_u *)(dst + 3 * stride + off),
                            _mm256_permute2x128_si256(a0, b0, 0x31));
    }
    {
        __m256i a1 = _mm512_extracti64x4_epi64(a, 1);
        __m256i b1 = _mm512_extracti64x4_epi64(b, 1);
        _mm256_storeu_si256((__m256i_u *)(dst + 5 * stride + off),
                            _mm256_permute2x128_si256(a1, b1, 0x20));
        _mm256_storeu_si256((__m256i_u *)(dst + 7 * stride + off),
                            _mm256_permute2x128_si256(a1, b1, 0x31));
    }
}

static inline void store1x8_contig_u64(uint8_t *dst, size_t stride,
                                       size_t off, V512 v)
{
    __m128i x = _mm512_castsi512_si128(v);
    _mm_storeu_si64(dst + 0 * stride + off, x);
    _mm_storeu_si64(dst + 1 * stride + off, _mm_unpackhi_epi64(x, x));
    x = _mm512_extracti64x2_epi64(v, 1);
    _mm_storeu_si64(dst + 2 * stride + off, x);
    _mm_storeu_si64(dst + 3 * stride + off, _mm_unpackhi_epi64(x, x));
    x = _mm512_extracti64x2_epi64(v, 2);
    _mm_storeu_si64(dst + 4 * stride + off, x);
    _mm_storeu_si64(dst + 5 * stride + off, _mm_unpackhi_epi64(x, x));
    x = _mm512_extracti64x2_epi64(v, 3);
    _mm_storeu_si64(dst + 6 * stride + off, x);
    _mm_storeu_si64(dst + 7 * stride + off, _mm_unpackhi_epi64(x, x));
}

/* Use EVEX memory-broadcast vpxorq for Iota inside the multi-block loop so
 * neither GCC nor Clang LICM hoists 24 ZMM round constants onto the stack.
 */
#undef K8_IOTA
#define K8_IOTA(x, rn) xor_rc64((x), &KeccakF_RoundConstants[(rn)])

void shake128x8_squeezeblocks_contig(uint8_t *dst, size_t nblocks,
                                     keccakx8_state *state)
{
    V512 *st = state->s;
    V512 s00, s10, s20, s30, s40;
    V512 s01, s11, s21, s31, s41;
    V512 s02, s12, s22, s32, s42;
    V512 s03, s13, s23, s33, s43;
    V512 s04, s14, s24, s34, s44;
#if defined(__clang__)
    V512 d0, d1, d2, d3, d4, t0, t1;
#else
    V512 ct, c0, c1, c2, c3, c4;
#endif

    if (nblocks == 0)
        return;

    s00 = st[0];
    s10 = st[1];
    s20 = st[2];
    s30 = st[3];
    s40 = st[4];
    s01 = st[5];
    s11 = st[6];
    s21 = st[7];
    s31 = st[8];
    s41 = st[9];
    s02 = st[10];
    s12 = st[11];
    s22 = st[12];
    s32 = st[13];
    s42 = st[14];
    s03 = st[15];
    s13 = st[16];
    s23 = st[17];
    s33 = st[18];
    s43 = st[19];
    s04 = st[20];
    s14 = st[21];
    s24 = st[22];
    s34 = st[23];
    s44 = st[24];

    do {
        K8_PERMUTE24();
        transpose8x8_contig_lowreg(dst, SHAKE128_RATE, 0, s00, s10, s20,
                                   s30, s40, s01, s11, s21);
        transpose8x8_contig_lowreg(dst, SHAKE128_RATE, 64, s31, s41, s02,
                                   s12, s22, s32, s42, s03);
        transpose4x8_contig_lowreg(dst, SHAKE128_RATE, 128, s13, s23, s33,
                                   s43);
        store1x8_contig_u64(dst, SHAKE128_RATE, 160, s04);
        dst += 8 * SHAKE128_RATE;
    } while (--nblocks > 0);

    st[0] = s00;
    st[1] = s10;
    st[2] = s20;
    st[3] = s30;
    st[4] = s40;
    st[5] = s01;
    st[6] = s11;
    st[7] = s21;
    st[8] = s31;
    st[9] = s41;
    st[10] = s02;
    st[11] = s12;
    st[12] = s22;
    st[13] = s32;
    st[14] = s42;
    st[15] = s03;
    st[16] = s13;
    st[17] = s23;
    st[18] = s33;
    st[19] = s43;
    st[20] = s04;
    st[21] = s14;
    st[22] = s24;
    st[23] = s34;
    st[24] = s44;
}

void shake256x8_squeezeblocks_contig(uint8_t *dst, size_t nblocks,
                                     keccakx8_state *state)
{
    V512 *st = state->s;
    V512 s00, s10, s20, s30, s40;
    V512 s01, s11, s21, s31, s41;
    V512 s02, s12, s22, s32, s42;
    V512 s03, s13, s23, s33, s43;
    V512 s04, s14, s24, s34, s44;
#if defined(__clang__)
    V512 d0, d1, d2, d3, d4, t0, t1;
#else
    V512 ct, c0, c1, c2, c3, c4;
#endif

    if (nblocks == 0)
        return;

    s00 = st[0];
    s10 = st[1];
    s20 = st[2];
    s30 = st[3];
    s40 = st[4];
    s01 = st[5];
    s11 = st[6];
    s21 = st[7];
    s31 = st[8];
    s41 = st[9];
    s02 = st[10];
    s12 = st[11];
    s22 = st[12];
    s32 = st[13];
    s42 = st[14];
    s03 = st[15];
    s13 = st[16];
    s23 = st[17];
    s33 = st[18];
    s43 = st[19];
    s04 = st[20];
    s14 = st[21];
    s24 = st[22];
    s34 = st[23];
    s44 = st[24];

    do {
        K8_PERMUTE24();
        transpose8x8_contig_lowreg(dst, SHAKE256_RATE, 0, s00, s10, s20,
                                   s30, s40, s01, s11, s21);
        transpose8x8_contig_lowreg(dst, SHAKE256_RATE, 64, s31, s41, s02,
                                   s12, s22, s32, s42, s03);
        store1x8_contig_u64(dst, SHAKE256_RATE, 128, s13);
        dst += 8 * SHAKE256_RATE;
    } while (--nblocks > 0);

    st[0] = s00;
    st[1] = s10;
    st[2] = s20;
    st[3] = s30;
    st[4] = s40;
    st[5] = s01;
    st[6] = s11;
    st[7] = s21;
    st[8] = s31;
    st[9] = s41;
    st[10] = s02;
    st[11] = s12;
    st[12] = s22;
    st[13] = s32;
    st[14] = s42;
    st[15] = s03;
    st[16] = s13;
    st[17] = s23;
    st[18] = s33;
    st[19] = s43;
    st[20] = s04;
    st[21] = s14;
    st[22] = s24;
    st[23] = s34;
    st[24] = s44;
}

/* ===================================================================== *
 *  9-way hybrid Keccak-f[1600]: 8-way ZMM + 1-way 64-bit GPR interleaved *
 * ===================================================================== */
static inline uint64_t hyb_rol64(uint64_t x, unsigned n)
{
    return (x << n) | (x >> (64u - n));
}

static inline void hyb_gpr_round(uint64_t dst[25], const uint64_t g[25],
                                 uint64_t rc)
{
    uint64_t c0 = g[0] ^ g[5] ^ g[10] ^ g[15] ^ g[20];
    uint64_t c1 = g[1] ^ g[6] ^ g[11] ^ g[16] ^ g[21];
    uint64_t c2 = g[2] ^ g[7] ^ g[12] ^ g[17] ^ g[22];
    uint64_t c3 = g[3] ^ g[8] ^ g[13] ^ g[18] ^ g[23];
    uint64_t c4 = g[4] ^ g[9] ^ g[14] ^ g[19] ^ g[24];
    uint64_t d0 = c4 ^ hyb_rol64(c1, 1);
    uint64_t d1 = c0 ^ hyb_rol64(c2, 1);
    uint64_t d2 = c1 ^ hyb_rol64(c3, 1);
    uint64_t d3 = c2 ^ hyb_rol64(c4, 1);
    uint64_t d4 = c3 ^ hyb_rol64(c0, 1);
    uint64_t b0, b1, b2, b3, b4;

    b0 = g[0] ^ d0;
    b1 = hyb_rol64(g[6] ^ d1, 44);
    b2 = hyb_rol64(g[12] ^ d2, 43);
    b3 = hyb_rol64(g[18] ^ d3, 21);
    b4 = hyb_rol64(g[24] ^ d4, 14);
    dst[0] = (b0 ^ ((~b1) & b2)) ^ rc;
    dst[1] = b1 ^ ((~b2) & b3);
    dst[2] = b2 ^ ((~b3) & b4);
    dst[3] = b3 ^ ((~b4) & b0);
    dst[4] = b4 ^ ((~b0) & b1);

    b0 = hyb_rol64(g[3] ^ d3, 28);
    b1 = hyb_rol64(g[9] ^ d4, 20);
    b2 = hyb_rol64(g[10] ^ d0, 3);
    b3 = hyb_rol64(g[16] ^ d1, 45);
    b4 = hyb_rol64(g[22] ^ d2, 61);
    dst[5] = b0 ^ ((~b1) & b2);
    dst[6] = b1 ^ ((~b2) & b3);
    dst[7] = b2 ^ ((~b3) & b4);
    dst[8] = b3 ^ ((~b4) & b0);
    dst[9] = b4 ^ ((~b0) & b1);

    b0 = hyb_rol64(g[1] ^ d1, 1);
    b1 = hyb_rol64(g[7] ^ d2, 6);
    b2 = hyb_rol64(g[13] ^ d3, 25);
    b3 = hyb_rol64(g[19] ^ d4, 8);
    b4 = hyb_rol64(g[20] ^ d0, 18);
    dst[10] = b0 ^ ((~b1) & b2);
    dst[11] = b1 ^ ((~b2) & b3);
    dst[12] = b2 ^ ((~b3) & b4);
    dst[13] = b3 ^ ((~b4) & b0);
    dst[14] = b4 ^ ((~b0) & b1);

    b0 = hyb_rol64(g[4] ^ d4, 27);
    b1 = hyb_rol64(g[5] ^ d0, 36);
    b2 = hyb_rol64(g[11] ^ d1, 10);
    b3 = hyb_rol64(g[17] ^ d2, 15);
    b4 = hyb_rol64(g[23] ^ d3, 56);
    dst[15] = b0 ^ ((~b1) & b2);
    dst[16] = b1 ^ ((~b2) & b3);
    dst[17] = b2 ^ ((~b3) & b4);
    dst[18] = b3 ^ ((~b4) & b0);
    dst[19] = b4 ^ ((~b0) & b1);

    b0 = hyb_rol64(g[2] ^ d2, 62);
    b1 = hyb_rol64(g[8] ^ d3, 55);
    b2 = hyb_rol64(g[14] ^ d4, 39);
    b3 = hyb_rol64(g[15] ^ d0, 41);
    b4 = hyb_rol64(g[21] ^ d1, 2);
    dst[20] = b0 ^ ((~b1) & b2);
    dst[21] = b1 ^ ((~b2) & b3);
    dst[22] = b2 ^ ((~b3) & b4);
    dst[23] = b3 ^ ((~b4) & b0);
    dst[24] = b4 ^ ((~b0) & b1);
}

#define KeccakP1600times8_and_1x_PermuteAll_24rounds \
    FIPS202X8_NAMESPACE(KeccakP1600times8_and_1x_PermuteAll_24rounds)

#if defined(__GNUC__) && !defined(__clang__)

#    define HYB_Z_ROUND(rc)                                 \
        do {                                                \
            V512 _c0 = XOR5(_ba, _ga, _ka, _ma, _sa);       \
            V512 _c1 = XOR5(_be, _ge, _ke, _me, _se);       \
            V512 _c2 = XOR5(_bi, _gi, _ki, _mi, _si);       \
            V512 _c3 = XOR5(_bo, _go, _ko, _mo, _so);       \
            V512 _c4 = XOR5(_bu, _gu, _ku, _mu, _su);       \
            V512 _t0, _t1;                                  \
            _t0 = ROL(_c1, 1);                              \
            _ba = XOR3(_ba, _c4, _t0);                      \
            _ga = XOR3(_ga, _c4, _t0);                      \
            _ka = XOR3(_ka, _c4, _t0);                      \
            _ma = XOR3(_ma, _c4, _t0);                      \
            _sa = XOR3(_sa, _c4, _t0);                      \
            _t0 = ROL(_c2, 1);                              \
            _be = XOR3(_be, _c0, _t0);                      \
            _ge = XOR3(_ge, _c0, _t0);                      \
            _ke = XOR3(_ke, _c0, _t0);                      \
            _me = XOR3(_me, _c0, _t0);                      \
            _se = XOR3(_se, _c0, _t0);                      \
            _t0 = ROL(_c3, 1);                              \
            _bi = XOR3(_bi, _c1, _t0);                      \
            _gi = XOR3(_gi, _c1, _t0);                      \
            _ki = XOR3(_ki, _c1, _t0);                      \
            _mi = XOR3(_mi, _c1, _t0);                      \
            _si = XOR3(_si, _c1, _t0);                      \
            _t0 = ROL(_c4, 1);                              \
            _bo = XOR3(_bo, _c2, _t0);                      \
            _go = XOR3(_go, _c2, _t0);                      \
            _ko = XOR3(_ko, _c2, _t0);                      \
            _mo = XOR3(_mo, _c2, _t0);                      \
            _so = XOR3(_so, _c2, _t0);                      \
            _t0 = ROL(_c0, 1);                              \
            _bu = XOR3(_bu, _c3, _t0);                      \
            _gu = XOR3(_gu, _c3, _t0);                      \
            _ku = XOR3(_ku, _c3, _t0);                      \
            _mu = XOR3(_mu, _c3, _t0);                      \
            _su = XOR3(_su, _c3, _t0);                      \
            _t0 = ROL(_be, 1);                              \
            _be = ROL(_ge, 44);                             \
            _ge = ROL(_gu, 20);                             \
            _gu = ROL(_si, 61);                             \
            _si = ROL(_ku, 39);                             \
            _ku = ROL(_sa, 18);                             \
            _sa = ROL(_bi, 62);                             \
            _bi = ROL(_ki, 43);                             \
            _ki = ROL(_ko, 25);                             \
            _ko = ROL(_mu, 8);                              \
            _mu = ROL(_so, 56);                             \
            _so = ROL(_ma, 41);                             \
            _ma = ROL(_bu, 27);                             \
            _bu = ROL(_su, 14);                             \
            _su = ROL(_se, 2);                              \
            _se = ROL(_go, 55);                             \
            _go = ROL(_me, 45);                             \
            _me = ROL(_ga, 36);                             \
            _ga = ROL(_bo, 28);                             \
            _bo = ROL(_mo, 21);                             \
            _mo = ROL(_mi, 15);                             \
            _mi = ROL(_ke, 10);                             \
            _ke = ROL(_gi, 6);                              \
            _gi = ROL(_ka, 3);                              \
            _ka = _t0;                                      \
            _t0 = _ba;                                      \
            _t1 = _be;                                      \
            _ba = XOR(CHI(_t0, _t1, _bi), CONST8_64((rc))); \
            _be = CHI(_t1, _bi, _bo);                       \
            _bi = CHI(_bi, _bo, _bu);                       \
            _bo = CHI(_bo, _bu, _t0);                       \
            _bu = CHI(_bu, _t0, _t1);                       \
            _t0 = _ga;                                      \
            _t1 = _ge;                                      \
            _ga = CHI(_t0, _t1, _gi);                       \
            _ge = CHI(_t1, _gi, _go);                       \
            _gi = CHI(_gi, _go, _gu);                       \
            _go = CHI(_go, _gu, _t0);                       \
            _gu = CHI(_gu, _t0, _t1);                       \
            _t0 = _ka;                                      \
            _t1 = _ke;                                      \
            _ka = CHI(_t0, _t1, _ki);                       \
            _ke = CHI(_t1, _ki, _ko);                       \
            _ki = CHI(_ki, _ko, _ku);                       \
            _ko = CHI(_ko, _ku, _t0);                       \
            _ku = CHI(_ku, _t0, _t1);                       \
            _t0 = _ma;                                      \
            _t1 = _me;                                      \
            _ma = CHI(_t0, _t1, _mi);                       \
            _me = CHI(_t1, _mi, _mo);                       \
            _mi = CHI(_mi, _mo, _mu);                       \
            _mo = CHI(_mo, _mu, _t0);                       \
            _mu = CHI(_mu, _t0, _t1);                       \
            _t0 = _sa;                                      \
            _t1 = _se;                                      \
            _sa = CHI(_t0, _t1, _si);                       \
            _se = CHI(_t1, _si, _so);                       \
            _si = CHI(_si, _so, _su);                       \
            _so = CHI(_so, _su, _t0);                       \
            _su = CHI(_su, _t0, _t1);                       \
        } while (0)

__attribute__((target("bmi,bmi2"))) void
KeccakP1600times8_and_1x_PermuteAll_24rounds(V512 *restrict st,
                                             uint64_t *restrict g,
                                             uint64_t *restrict tmp)
{
    V512 _ba = st[0], _be = st[1], _bi = st[2], _bo = st[3], _bu = st[4];
    V512 _ga = st[5], _ge = st[6], _gi = st[7], _go = st[8], _gu = st[9];
    V512 _ka = st[10], _ke = st[11], _ki = st[12], _ko = st[13],
         _ku = st[14];
    V512 _ma = st[15], _me = st[16], _mi = st[17], _mo = st[18],
         _mu = st[19];
    V512 _sa = st[20], _se = st[21], _si = st[22], _so = st[23],
         _su = st[24];
    int i;

    for (i = 0; i < 24; i += 2) {
        HYB_Z_ROUND(KeccakF_RoundConstants[i]);
        hyb_gpr_round(tmp, g, KeccakF_RoundConstants[i]);
        HYB_Z_ROUND(KeccakF_RoundConstants[i + 1]);
        hyb_gpr_round(g, tmp, KeccakF_RoundConstants[i + 1]);
    }

    st[0] = _ba;
    st[1] = _be;
    st[2] = _bi;
    st[3] = _bo;
    st[4] = _bu;
    st[5] = _ga;
    st[6] = _ge;
    st[7] = _gi;
    st[8] = _go;
    st[9] = _gu;
    st[10] = _ka;
    st[11] = _ke;
    st[12] = _ki;
    st[13] = _ko;
    st[14] = _ku;
    st[15] = _ma;
    st[16] = _me;
    st[17] = _mi;
    st[18] = _mo;
    st[19] = _mu;
    st[20] = _sa;
    st[21] = _se;
    st[22] = _si;
    st[23] = _so;
    st[24] = _su;
}

#else /* Non-GCC / Clang fallback: avoid SLP ZMM-spilling on hybrid loop \
       */

void KeccakP1600times8_and_1x_PermuteAll_24rounds(V512 *restrict st,
                                                  uint64_t *restrict g,
                                                  uint64_t *restrict tmp)
{
    int i;
    KeccakP1600times8_PermuteAll_24rounds(st);
    for (i = 0; i < 24; i += 2) {
        hyb_gpr_round(tmp, g, KeccakF_RoundConstants[i]);
        hyb_gpr_round(g, tmp, KeccakF_RoundConstants[i + 1]);
    }
}

#endif
