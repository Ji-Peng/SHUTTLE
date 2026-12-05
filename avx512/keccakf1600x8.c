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

typedef __m512i V512;

#define XOR(a, b) _mm512_xor_si512((a), (b))
#define XOR3(a, b, c) _mm512_ternarylogic_epi64((a), (b), (c), 0x96)
#define XOR5(a, b, c, d, e) XOR3(XOR3((a), (b), (c)), (d), (e))
#define ROL(a, offset) _mm512_rol_epi64((a), (offset))
#define CHI(a, b, c) _mm512_ternarylogic_epi64((a), (b), (c), 0xD2)
#define CONST8_64(a) _mm512_set1_epi64((long long)(a))

/* Export under the fips202x8 namespace (matches the extern in
 * fips202x8.c). */
#define KeccakP1600times8_PermuteAll_24rounds \
    FIPS202X8_NAMESPACE(KeccakP1600times8_PermuteAll_24rounds)

#if defined(__clang__)

#    define K8_ROW0(a, e, o, i, u, rn)                           \
        do {                                                     \
            s##a = XOR(s##a, d0);                                \
            t0 = ROL(XOR(s##e, d1), 44);                         \
            t1 = ROL(XOR(s##o, d2), 43);                         \
            s##i = ROL(XOR(s##i, d3), 21);                       \
            s##u = ROL(XOR(s##u, d4), 14);                       \
            s##e = CHI(t0, t1, s##i);                            \
            s##o = CHI(t1, s##i, s##u);                          \
            s##i = CHI(s##i, s##u, s##a);                        \
            s##u = CHI(s##u, s##a, t0);                          \
            s##a = XOR(CHI(s##a, t0, t1),                        \
                       CONST8_64(KeccakF_RoundConstants[(rn)])); \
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

#    define K8_ROW0(a, e, o, i, u, rn)                           \
        do {                                                     \
            c1 = ROL(s##e, 44);                                  \
            c2 = ROL(s##o, 43);                                  \
            s##i = ROL(s##i, 21);                                \
            s##u = ROL(s##u, 14);                                \
            s##e = CHI(c1, c2, s##i);                            \
            s##o = CHI(c2, s##i, s##u);                          \
            s##i = CHI(s##i, s##u, s##a);                        \
            s##u = CHI(s##u, s##a, c1);                          \
            s##a = XOR(CHI(s##a, c1, c2),                        \
                       CONST8_64(KeccakF_RoundConstants[(rn)])); \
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

    /* Pure pi-renaming across 24 rounds (order-24 cycle returns all 25
     * state registers to their starting positions with zero register
     * copies). */
    K8_ROUND(00, 01, 02, 03, 04, 10, 11, 12, 13, 14, 20, 21, 22, 23, 24,
             30, 31, 32, 33, 34, 40, 41, 42, 43, 44, 0);
    K8_ROUND(00, 30, 10, 40, 20, 11, 41, 21, 01, 31, 22, 02, 32, 12, 42,
             33, 13, 43, 23, 03, 44, 24, 04, 34, 14, 1);
    K8_ROUND(00, 33, 11, 44, 22, 41, 24, 02, 30, 13, 32, 10, 43, 21, 04,
             23, 01, 34, 12, 40, 14, 42, 20, 03, 31, 2);
    K8_ROUND(00, 23, 41, 14, 32, 24, 42, 10, 33, 01, 43, 11, 34, 02, 20,
             12, 30, 03, 21, 44, 31, 04, 22, 40, 13, 3);
    K8_ROUND(00, 12, 24, 31, 43, 42, 04, 11, 23, 30, 34, 41, 03, 10, 22,
             21, 33, 40, 02, 14, 13, 20, 32, 44, 01, 4);
    K8_ROUND(00, 21, 42, 13, 34, 04, 20, 41, 12, 33, 03, 24, 40, 11, 32,
             02, 23, 44, 10, 31, 01, 22, 43, 14, 30, 5);
    K8_ROUND(00, 02, 04, 01, 03, 20, 22, 24, 21, 23, 40, 42, 44, 41, 43,
             10, 12, 14, 11, 13, 30, 32, 34, 31, 33, 6);
    K8_ROUND(00, 10, 20, 30, 40, 22, 32, 42, 02, 12, 44, 04, 14, 24, 34,
             11, 21, 31, 41, 01, 33, 43, 03, 13, 23, 7);
    K8_ROUND(00, 11, 22, 33, 44, 32, 43, 04, 10, 21, 14, 20, 31, 42, 03,
             41, 02, 13, 24, 30, 23, 34, 40, 01, 12, 8);
    K8_ROUND(00, 41, 32, 23, 14, 43, 34, 20, 11, 02, 31, 22, 13, 04, 40,
             24, 10, 01, 42, 33, 12, 03, 44, 30, 21, 9);
    K8_ROUND(00, 24, 43, 12, 31, 34, 03, 22, 41, 10, 13, 32, 01, 20, 44,
             42, 11, 30, 04, 23, 21, 40, 14, 33, 02, 10);
    K8_ROUND(00, 42, 34, 21, 13, 03, 40, 32, 24, 11, 01, 43, 30, 22, 14,
             04, 41, 33, 20, 12, 02, 44, 31, 23, 10, 11);
    K8_ROUND(00, 04, 03, 02, 01, 40, 44, 43, 42, 41, 30, 34, 33, 32, 31,
             20, 24, 23, 22, 21, 10, 14, 13, 12, 11, 12);
    K8_ROUND(00, 20, 40, 10, 30, 44, 14, 34, 04, 24, 33, 03, 23, 43, 13,
             22, 42, 12, 32, 02, 11, 31, 01, 21, 41, 13);
    K8_ROUND(00, 22, 44, 11, 33, 14, 31, 03, 20, 42, 23, 40, 12, 34, 01,
             32, 04, 21, 43, 10, 41, 13, 30, 02, 24, 14);
    K8_ROUND(00, 32, 14, 41, 23, 31, 13, 40, 22, 04, 12, 44, 21, 03, 30,
             43, 20, 02, 34, 11, 24, 01, 33, 10, 42, 15);
    K8_ROUND(00, 43, 31, 24, 12, 13, 01, 44, 32, 20, 21, 14, 02, 40, 33,
             34, 22, 10, 03, 41, 42, 30, 23, 11, 04, 16);
    K8_ROUND(00, 34, 13, 42, 21, 01, 30, 14, 43, 22, 02, 31, 10, 44, 23,
             03, 32, 11, 40, 24, 04, 33, 12, 41, 20, 17);
    K8_ROUND(00, 03, 01, 04, 02, 30, 33, 31, 34, 32, 10, 13, 11, 14, 12,
             40, 43, 41, 44, 42, 20, 23, 21, 24, 22, 18);
    K8_ROUND(00, 40, 30, 20, 10, 33, 23, 13, 03, 43, 11, 01, 41, 31, 21,
             44, 34, 24, 14, 04, 22, 12, 02, 42, 32, 19);
    K8_ROUND(00, 44, 33, 22, 11, 23, 12, 01, 40, 34, 41, 30, 24, 13, 02,
             14, 03, 42, 31, 20, 32, 21, 10, 04, 43, 20);
    K8_ROUND(00, 14, 23, 32, 41, 12, 21, 30, 44, 03, 24, 33, 42, 01, 10,
             31, 40, 04, 13, 22, 43, 02, 11, 20, 34, 21);
    K8_ROUND(00, 31, 12, 43, 24, 21, 02, 33, 14, 40, 42, 23, 04, 30, 11,
             13, 44, 20, 01, 32, 34, 10, 41, 22, 03, 22);
    K8_ROUND(00, 13, 21, 34, 42, 02, 10, 23, 31, 44, 04, 12, 20, 33, 41,
             01, 14, 22, 30, 43, 03, 11, 24, 32, 40, 23);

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
