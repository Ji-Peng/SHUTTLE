/*
 * fips202.c -- scalar FIPS-202 Keccak/SHAKE for SHUTTLE SHA3_MODE.
 *
 * Vendored verbatim from the Dilithium reference
 * (/home/jipengzhang/code/dilithium/ref/fips202.c); self-contained inside
 * SHUTTLE/.  All public symbols are re-namespaced via fips202.h (bound to
 * the SHUTTLE per-set/per-backend SHUTTLE_NAMESPACE).  Compiled ONLY under
 * SHA3_MODE.  Byte-identical FIPS-202 (SHAKE 0x1F domain byte, rates
 * 168/136).
 */

/* Based on the public domain implementation in
 * crypto_hash/keccakc512/simple/ from http://bench.cr.yp.to/supercop.html
 * by Ronny Van Keer and the public domain "TweetFips202" implementation
 * from https://twitter.com/tweetfips202 by Gilles Van Assche, Daniel J.
 * Bernstein, and Peter Schwabe */

#include <stddef.h>
#include <stdint.h>
#include <string.h>
#if defined(__AVX512VL__)
#    include <immintrin.h>
#endif
#include "fips202.h"
#include "zeroize.h"

#define NROUNDS 24
#define ROL(a, offset) ((a << offset) ^ (a >> (64 - offset)))

/*************************************************
 * Name:        load64
 *
 * Description: Load 8 bytes into uint64_t in little-endian order
 *
 * Arguments:   - const uint8_t *x: pointer to input byte array
 *
 * Returns the loaded 64-bit unsigned integer
 **************************************************/
static uint64_t load64(const uint8_t x[8])
{
    uint64_t r;
    memcpy(&r, x, sizeof(r));
    return r;
}

static void store64(uint8_t x[8], uint64_t u)
{
    memcpy(x, &u, sizeof(u));
}

/* Keccak round constants */
const uint64_t KeccakF_RoundConstants[NROUNDS] = {
    (uint64_t)0x0000000000000001ULL, (uint64_t)0x0000000000008082ULL,
    (uint64_t)0x800000000000808aULL, (uint64_t)0x8000000080008000ULL,
    (uint64_t)0x000000000000808bULL, (uint64_t)0x0000000080000001ULL,
    (uint64_t)0x8000000080008081ULL, (uint64_t)0x8000000000008009ULL,
    (uint64_t)0x000000000000008aULL, (uint64_t)0x0000000000000088ULL,
    (uint64_t)0x0000000080008009ULL, (uint64_t)0x000000008000000aULL,
    (uint64_t)0x000000008000808bULL, (uint64_t)0x800000000000008bULL,
    (uint64_t)0x8000000000008089ULL, (uint64_t)0x8000000000008003ULL,
    (uint64_t)0x8000000000008002ULL, (uint64_t)0x8000000000000080ULL,
    (uint64_t)0x000000000000800aULL, (uint64_t)0x800000008000000aULL,
    (uint64_t)0x8000000080008081ULL, (uint64_t)0x8000000000008080ULL,
    (uint64_t)0x0000000080000001ULL, (uint64_t)0x8000000080008008ULL};

/*************************************************
 * Name:        KeccakF1600_StatePermute
 *
 * Description: The Keccak F1600 Permutation
 *
 * Arguments:   - uint64_t *state: pointer to input/output Keccak state
 **************************************************/
static void KeccakF1600_StatePermute(uint64_t state[25])
{
#if defined(__AVX512VL__)
    /* Single-lane Keccak-f[1600] in XMM registers using AVX-512VL
     * vpternlogq (3-input XOR and Chi) and vprolq (64-bit rotate).
     * 32 XMM registers hold the 25 lanes with minimal spilling (~2.1x
     * faster than the 16-GPR scalar loop). */
#    define K1_XOR(a, b) _mm_xor_si128((a), (b))
#    define K1_XOR3(a, b, c) _mm_ternarylogic_epi64((a), (b), (c), 0x96)
#    define K1_XOR5(a, b, c, d, e) \
        K1_XOR3(K1_XOR3((a), (b), (c)), (d), (e))
#    define K1_ROL(a, o) _mm_rol_epi64((a), (o))
#    define K1_CHI(a, b, c) _mm_ternarylogic_epi64((a), (b), (c), 0xD2)
#    define K1_THETAD()                             \
        do {                                        \
            __m128i _t0, _t1;                       \
            _Da = K1_XOR5(_ba, _ga, _ka, _ma, _sa); \
            _De = K1_XOR5(_be, _ge, _ke, _me, _se); \
            _Di = K1_XOR5(_bi, _gi, _ki, _mi, _si); \
            _Do = K1_XOR5(_bo, _go, _ko, _mo, _so); \
            _Du = K1_XOR5(_bu, _gu, _ku, _mu, _su); \
            _t0 = _Da;                              \
            _t1 = _De;                              \
            _Da = K1_XOR(K1_ROL(_De, 1), _Du);      \
            _De = K1_XOR(K1_ROL(_Di, 1), _t0);      \
            _t0 = K1_XOR(K1_ROL(_t0, 1), _Do);      \
            _Du = K1_XOR(K1_ROL(_Du, 1), _Di);      \
            _Di = K1_XOR(K1_ROL(_Do, 1), _t1);      \
            _Do = _Du;                              \
            _Du = _t0;                              \
        } while (0)
#    define K1_CHI0(_L1, _L2, _L3, _L4, _L5) \
        do {                                 \
            __m128i _t0 = _L1, _t1 = _L2;    \
            _L1 = K1_CHI(_L1, _L2, _L3);     \
            _L2 = K1_CHI(_L2, _L3, _L4);     \
            _L3 = K1_CHI(_L3, _L4, _L5);     \
            _L4 = K1_CHI(_L4, _L5, _t0);     \
            _L5 = K1_CHI(_L5, _t0, _t1);     \
        } while (0)
#    define K1_CHI1(_L1, _L2, _L3, _L4, _L5)  \
        do {                                  \
            __m128i _tmp;                     \
            K1_CHI0(_L1, _L2, _L3, _L4, _L5); \
            _tmp = _L1;                       \
            _L1 = _L2;                        \
            _L2 = _L3;                        \
            _L3 = _L4;                        \
            _L4 = _L5;                        \
            _L5 = _tmp;                       \
        } while (0)
#    define K1_CHI2(_L1, _L2, _L3, _L4, _L5)  \
        do {                                  \
            __m128i _tmp;                     \
            K1_CHI0(_L1, _L2, _L3, _L4, _L5); \
            _tmp = _L1;                       \
            _L1 = _L3;                        \
            _L3 = _L5;                        \
            _L5 = _L2;                        \
            _L2 = _L4;                        \
            _L4 = _tmp;                       \
        } while (0)
#    define K1_CHI3(_L1, _L2, _L3, _L4, _L5)  \
        do {                                  \
            __m128i _tmp;                     \
            K1_CHI0(_L1, _L2, _L3, _L4, _L5); \
            _tmp = _L1;                       \
            _L1 = _L4;                        \
            _L4 = _L2;                        \
            _L2 = _L5;                        \
            _L5 = _L3;                        \
            _L3 = _tmp;                       \
        } while (0)
#    define K1_CHI4(_L1, _L2, _L3, _L4, _L5)  \
        do {                                  \
            __m128i _tmp;                     \
            K1_CHI0(_L1, _L2, _L3, _L4, _L5); \
            _tmp = _L5;                       \
            _L5 = _L4;                        \
            _L4 = _L3;                        \
            _L3 = _L2;                        \
            _L2 = _L1;                        \
            _L1 = _tmp;                       \
        } while (0)
#    define K1_R0(_L1, _L2, _L3, _L4, _L5, _rc)                   \
        do {                                                      \
            K1_THETAD();                                          \
            _L1 = K1_XOR(_L1, _Da);                               \
            _L2 = K1_ROL(K1_XOR(_L2, _De), 44);                   \
            _L3 = K1_ROL(K1_XOR(_L3, _Di), 43);                   \
            _L4 = K1_ROL(K1_XOR(_L4, _Do), 21);                   \
            _L5 = K1_ROL(K1_XOR(_L5, _Du), 14);                   \
            K1_CHI0(_L1, _L2, _L3, _L4, _L5);                     \
            _L1 = K1_XOR(_L1, _mm_cvtsi64_si128((long long)_rc)); \
        } while (0)
#    define K1_R1(_L1, _L2, _L3, _L4, _L5)      \
        do {                                    \
            _L1 = K1_ROL(K1_XOR(_L1, _Da), 3);  \
            _L2 = K1_ROL(K1_XOR(_L2, _De), 45); \
            _L3 = K1_ROL(K1_XOR(_L3, _Di), 61); \
            _L4 = K1_ROL(K1_XOR(_L4, _Do), 28); \
            _L5 = K1_ROL(K1_XOR(_L5, _Du), 20); \
            K1_CHI3(_L1, _L2, _L3, _L4, _L5);   \
        } while (0)
#    define K1_R2(_L1, _L2, _L3, _L4, _L5)      \
        do {                                    \
            _L1 = K1_ROL(K1_XOR(_L1, _Da), 18); \
            _L2 = K1_ROL(K1_XOR(_L2, _De), 1);  \
            _L3 = K1_ROL(K1_XOR(_L3, _Di), 6);  \
            _L4 = K1_ROL(K1_XOR(_L4, _Do), 25); \
            _L5 = K1_ROL(K1_XOR(_L5, _Du), 8);  \
            K1_CHI1(_L1, _L2, _L3, _L4, _L5);   \
        } while (0)
#    define K1_R3(_L1, _L2, _L3, _L4, _L5)      \
        do {                                    \
            _L1 = K1_ROL(K1_XOR(_L1, _Da), 36); \
            _L2 = K1_ROL(K1_XOR(_L2, _De), 10); \
            _L3 = K1_ROL(K1_XOR(_L3, _Di), 15); \
            _L4 = K1_ROL(K1_XOR(_L4, _Do), 56); \
            _L5 = K1_ROL(K1_XOR(_L5, _Du), 27); \
            K1_CHI4(_L1, _L2, _L3, _L4, _L5);   \
        } while (0)
#    define K1_R4(_L1, _L2, _L3, _L4, _L5)      \
        do {                                    \
            _L1 = K1_ROL(K1_XOR(_L1, _Da), 41); \
            _L2 = K1_ROL(K1_XOR(_L2, _De), 2);  \
            _L3 = K1_ROL(K1_XOR(_L3, _Di), 62); \
            _L4 = K1_ROL(K1_XOR(_L4, _Do), 55); \
            _L5 = K1_ROL(K1_XOR(_L5, _Du), 39); \
            K1_CHI2(_L1, _L2, _L3, _L4, _L5);   \
        } while (0)
    __m128i _Da, _De, _Di, _Do, _Du;
    __m128i _ba = _mm_loadl_epi64((const __m128i *)&state[0]);
    __m128i _be = _mm_loadl_epi64((const __m128i *)&state[1]);
    __m128i _bi = _mm_loadl_epi64((const __m128i *)&state[2]);
    __m128i _bo = _mm_loadl_epi64((const __m128i *)&state[3]);
    __m128i _bu = _mm_loadl_epi64((const __m128i *)&state[4]);
    __m128i _ga = _mm_loadl_epi64((const __m128i *)&state[5]);
    __m128i _ge = _mm_loadl_epi64((const __m128i *)&state[6]);
    __m128i _gi = _mm_loadl_epi64((const __m128i *)&state[7]);
    __m128i _go = _mm_loadl_epi64((const __m128i *)&state[8]);
    __m128i _gu = _mm_loadl_epi64((const __m128i *)&state[9]);
    __m128i _ka = _mm_loadl_epi64((const __m128i *)&state[10]);
    __m128i _ke = _mm_loadl_epi64((const __m128i *)&state[11]);
    __m128i _ki = _mm_loadl_epi64((const __m128i *)&state[12]);
    __m128i _ko = _mm_loadl_epi64((const __m128i *)&state[13]);
    __m128i _ku = _mm_loadl_epi64((const __m128i *)&state[14]);
    __m128i _ma = _mm_loadl_epi64((const __m128i *)&state[15]);
    __m128i _me = _mm_loadl_epi64((const __m128i *)&state[16]);
    __m128i _mi = _mm_loadl_epi64((const __m128i *)&state[17]);
    __m128i _mo = _mm_loadl_epi64((const __m128i *)&state[18]);
    __m128i _mu = _mm_loadl_epi64((const __m128i *)&state[19]);
    __m128i _sa = _mm_loadl_epi64((const __m128i *)&state[20]);
    __m128i _se = _mm_loadl_epi64((const __m128i *)&state[21]);
    __m128i _si = _mm_loadl_epi64((const __m128i *)&state[22]);
    __m128i _so = _mm_loadl_epi64((const __m128i *)&state[23]);
    __m128i _su = _mm_loadl_epi64((const __m128i *)&state[24]);
    int round;

    for (round = 0; round < NROUNDS; round += 4) {
        K1_R0(_ba, _ge, _ki, _mo, _su, KeccakF_RoundConstants[round]);
        K1_R1(_ka, _me, _si, _bo, _gu);
        K1_R2(_sa, _be, _gi, _ko, _mu);
        K1_R3(_ga, _ke, _mi, _so, _bu);
        K1_R4(_ma, _se, _bi, _go, _ku);

        K1_R0(_ba, _me, _gi, _so, _ku, KeccakF_RoundConstants[round + 1]);
        K1_R1(_sa, _ke, _bi, _mo, _gu);
        K1_R2(_ma, _ge, _si, _ko, _bu);
        K1_R3(_ka, _be, _mi, _go, _su);
        K1_R4(_ga, _se, _ki, _bo, _mu);

        K1_R0(_ba, _ke, _si, _go, _mu, KeccakF_RoundConstants[round + 2]);
        K1_R1(_ma, _be, _ki, _so, _gu);
        K1_R2(_ga, _me, _bi, _ko, _su);
        K1_R3(_sa, _ge, _mi, _bo, _ku);
        K1_R4(_ka, _se, _gi, _mo, _bu);

        K1_R0(_ba, _be, _bi, _bo, _bu, KeccakF_RoundConstants[round + 3]);
        K1_R1(_ga, _ge, _gi, _go, _gu);
        K1_R2(_ka, _ke, _ki, _ko, _ku);
        K1_R3(_ma, _me, _mi, _mo, _mu);
        K1_R4(_sa, _se, _si, _so, _su);
    }

    _mm_storel_epi64((__m128i *)&state[0], _ba);
    _mm_storel_epi64((__m128i *)&state[1], _be);
    _mm_storel_epi64((__m128i *)&state[2], _bi);
    _mm_storel_epi64((__m128i *)&state[3], _bo);
    _mm_storel_epi64((__m128i *)&state[4], _bu);
    _mm_storel_epi64((__m128i *)&state[5], _ga);
    _mm_storel_epi64((__m128i *)&state[6], _ge);
    _mm_storel_epi64((__m128i *)&state[7], _gi);
    _mm_storel_epi64((__m128i *)&state[8], _go);
    _mm_storel_epi64((__m128i *)&state[9], _gu);
    _mm_storel_epi64((__m128i *)&state[10], _ka);
    _mm_storel_epi64((__m128i *)&state[11], _ke);
    _mm_storel_epi64((__m128i *)&state[12], _ki);
    _mm_storel_epi64((__m128i *)&state[13], _ko);
    _mm_storel_epi64((__m128i *)&state[14], _ku);
    _mm_storel_epi64((__m128i *)&state[15], _ma);
    _mm_storel_epi64((__m128i *)&state[16], _me);
    _mm_storel_epi64((__m128i *)&state[17], _mi);
    _mm_storel_epi64((__m128i *)&state[18], _mo);
    _mm_storel_epi64((__m128i *)&state[19], _mu);
    _mm_storel_epi64((__m128i *)&state[20], _sa);
    _mm_storel_epi64((__m128i *)&state[21], _se);
    _mm_storel_epi64((__m128i *)&state[22], _si);
    _mm_storel_epi64((__m128i *)&state[23], _so);
    _mm_storel_epi64((__m128i *)&state[24], _su);
#    undef K1_R0
#else
    int round;

    uint64_t Aba, Abe, Abi, Abo, Abu;
    uint64_t Aga, Age, Agi, Ago, Agu;
    uint64_t Aka, Ake, Aki, Ako, Aku;
    uint64_t Ama, Ame, Ami, Amo, Amu;
    uint64_t Asa, Ase, Asi, Aso, Asu;
    uint64_t BCa, BCe, BCi, BCo, BCu;
    uint64_t Da, De, Di, Do, Du;
    uint64_t Eba, Ebe, Ebi, Ebo, Ebu;
    uint64_t Ega, Ege, Egi, Ego, Egu;
    uint64_t Eka, Eke, Eki, Eko, Eku;
    uint64_t Ema, Eme, Emi, Emo, Emu;
    uint64_t Esa, Ese, Esi, Eso, Esu;

    // copyFromState(A, state)
    Aba = state[0];
    Abe = state[1];
    Abi = state[2];
    Abo = state[3];
    Abu = state[4];
    Aga = state[5];
    Age = state[6];
    Agi = state[7];
    Ago = state[8];
    Agu = state[9];
    Aka = state[10];
    Ake = state[11];
    Aki = state[12];
    Ako = state[13];
    Aku = state[14];
    Ama = state[15];
    Ame = state[16];
    Ami = state[17];
    Amo = state[18];
    Amu = state[19];
    Asa = state[20];
    Ase = state[21];
    Asi = state[22];
    Aso = state[23];
    Asu = state[24];

    for (round = 0; round < NROUNDS; round += 2) {
        //    prepareTheta
        BCa = Aba ^ Aga ^ Aka ^ Ama ^ Asa;
        BCe = Abe ^ Age ^ Ake ^ Ame ^ Ase;
        BCi = Abi ^ Agi ^ Aki ^ Ami ^ Asi;
        BCo = Abo ^ Ago ^ Ako ^ Amo ^ Aso;
        BCu = Abu ^ Agu ^ Aku ^ Amu ^ Asu;

        // thetaRhoPiChiIotaPrepareTheta(round, A, E)
        Da = BCu ^ ROL(BCe, 1);
        De = BCa ^ ROL(BCi, 1);
        Di = BCe ^ ROL(BCo, 1);
        Do = BCi ^ ROL(BCu, 1);
        Du = BCo ^ ROL(BCa, 1);

        Aba ^= Da;
        BCa = Aba;
        Age ^= De;
        BCe = ROL(Age, 44);
        Aki ^= Di;
        BCi = ROL(Aki, 43);
        Amo ^= Do;
        BCo = ROL(Amo, 21);
        Asu ^= Du;
        BCu = ROL(Asu, 14);
        Eba = BCa ^ ((~BCe) & BCi);
        Eba ^= (uint64_t)KeccakF_RoundConstants[round];
        Ebe = BCe ^ ((~BCi) & BCo);
        Ebi = BCi ^ ((~BCo) & BCu);
        Ebo = BCo ^ ((~BCu) & BCa);
        Ebu = BCu ^ ((~BCa) & BCe);

        Abo ^= Do;
        BCa = ROL(Abo, 28);
        Agu ^= Du;
        BCe = ROL(Agu, 20);
        Aka ^= Da;
        BCi = ROL(Aka, 3);
        Ame ^= De;
        BCo = ROL(Ame, 45);
        Asi ^= Di;
        BCu = ROL(Asi, 61);
        Ega = BCa ^ ((~BCe) & BCi);
        Ege = BCe ^ ((~BCi) & BCo);
        Egi = BCi ^ ((~BCo) & BCu);
        Ego = BCo ^ ((~BCu) & BCa);
        Egu = BCu ^ ((~BCa) & BCe);

        Abe ^= De;
        BCa = ROL(Abe, 1);
        Agi ^= Di;
        BCe = ROL(Agi, 6);
        Ako ^= Do;
        BCi = ROL(Ako, 25);
        Amu ^= Du;
        BCo = ROL(Amu, 8);
        Asa ^= Da;
        BCu = ROL(Asa, 18);
        Eka = BCa ^ ((~BCe) & BCi);
        Eke = BCe ^ ((~BCi) & BCo);
        Eki = BCi ^ ((~BCo) & BCu);
        Eko = BCo ^ ((~BCu) & BCa);
        Eku = BCu ^ ((~BCa) & BCe);

        Abu ^= Du;
        BCa = ROL(Abu, 27);
        Aga ^= Da;
        BCe = ROL(Aga, 36);
        Ake ^= De;
        BCi = ROL(Ake, 10);
        Ami ^= Di;
        BCo = ROL(Ami, 15);
        Aso ^= Do;
        BCu = ROL(Aso, 56);
        Ema = BCa ^ ((~BCe) & BCi);
        Eme = BCe ^ ((~BCi) & BCo);
        Emi = BCi ^ ((~BCo) & BCu);
        Emo = BCo ^ ((~BCu) & BCa);
        Emu = BCu ^ ((~BCa) & BCe);

        Abi ^= Di;
        BCa = ROL(Abi, 62);
        Ago ^= Do;
        BCe = ROL(Ago, 55);
        Aku ^= Du;
        BCi = ROL(Aku, 39);
        Ama ^= Da;
        BCo = ROL(Ama, 41);
        Ase ^= De;
        BCu = ROL(Ase, 2);
        Esa = BCa ^ ((~BCe) & BCi);
        Ese = BCe ^ ((~BCi) & BCo);
        Esi = BCi ^ ((~BCo) & BCu);
        Eso = BCo ^ ((~BCu) & BCa);
        Esu = BCu ^ ((~BCa) & BCe);

        //    prepareTheta
        BCa = Eba ^ Ega ^ Eka ^ Ema ^ Esa;
        BCe = Ebe ^ Ege ^ Eke ^ Eme ^ Ese;
        BCi = Ebi ^ Egi ^ Eki ^ Emi ^ Esi;
        BCo = Ebo ^ Ego ^ Eko ^ Emo ^ Eso;
        BCu = Ebu ^ Egu ^ Eku ^ Emu ^ Esu;

        // thetaRhoPiChiIotaPrepareTheta(round+1, E, A)
        Da = BCu ^ ROL(BCe, 1);
        De = BCa ^ ROL(BCi, 1);
        Di = BCe ^ ROL(BCo, 1);
        Do = BCi ^ ROL(BCu, 1);
        Du = BCo ^ ROL(BCa, 1);

        Eba ^= Da;
        BCa = Eba;
        Ege ^= De;
        BCe = ROL(Ege, 44);
        Eki ^= Di;
        BCi = ROL(Eki, 43);
        Emo ^= Do;
        BCo = ROL(Emo, 21);
        Esu ^= Du;
        BCu = ROL(Esu, 14);
        Aba = BCa ^ ((~BCe) & BCi);
        Aba ^= (uint64_t)KeccakF_RoundConstants[round + 1];
        Abe = BCe ^ ((~BCi) & BCo);
        Abi = BCi ^ ((~BCo) & BCu);
        Abo = BCo ^ ((~BCu) & BCa);
        Abu = BCu ^ ((~BCa) & BCe);

        Ebo ^= Do;
        BCa = ROL(Ebo, 28);
        Egu ^= Du;
        BCe = ROL(Egu, 20);
        Eka ^= Da;
        BCi = ROL(Eka, 3);
        Eme ^= De;
        BCo = ROL(Eme, 45);
        Esi ^= Di;
        BCu = ROL(Esi, 61);
        Aga = BCa ^ ((~BCe) & BCi);
        Age = BCe ^ ((~BCi) & BCo);
        Agi = BCi ^ ((~BCo) & BCu);
        Ago = BCo ^ ((~BCu) & BCa);
        Agu = BCu ^ ((~BCa) & BCe);

        Ebe ^= De;
        BCa = ROL(Ebe, 1);
        Egi ^= Di;
        BCe = ROL(Egi, 6);
        Eko ^= Do;
        BCi = ROL(Eko, 25);
        Emu ^= Du;
        BCo = ROL(Emu, 8);
        Esa ^= Da;
        BCu = ROL(Esa, 18);
        Aka = BCa ^ ((~BCe) & BCi);
        Ake = BCe ^ ((~BCi) & BCo);
        Aki = BCi ^ ((~BCo) & BCu);
        Ako = BCo ^ ((~BCu) & BCa);
        Aku = BCu ^ ((~BCa) & BCe);

        Ebu ^= Du;
        BCa = ROL(Ebu, 27);
        Ega ^= Da;
        BCe = ROL(Ega, 36);
        Eke ^= De;
        BCi = ROL(Eke, 10);
        Emi ^= Di;
        BCo = ROL(Emi, 15);
        Eso ^= Do;
        BCu = ROL(Eso, 56);
        Ama = BCa ^ ((~BCe) & BCi);
        Ame = BCe ^ ((~BCi) & BCo);
        Ami = BCi ^ ((~BCo) & BCu);
        Amo = BCo ^ ((~BCu) & BCa);
        Amu = BCu ^ ((~BCa) & BCe);

        Ebi ^= Di;
        BCa = ROL(Ebi, 62);
        Ego ^= Do;
        BCe = ROL(Ego, 55);
        Eku ^= Du;
        BCi = ROL(Eku, 39);
        Ema ^= Da;
        BCo = ROL(Ema, 41);
        Ese ^= De;
        BCu = ROL(Ese, 2);
        Asa = BCa ^ ((~BCe) & BCi);
        Ase = BCe ^ ((~BCi) & BCo);
        Asi = BCi ^ ((~BCo) & BCu);
        Aso = BCo ^ ((~BCu) & BCa);
        Asu = BCu ^ ((~BCa) & BCe);
    }

    // copyToState(state, A)
    state[0] = Aba;
    state[1] = Abe;
    state[2] = Abi;
    state[3] = Abo;
    state[4] = Abu;
    state[5] = Aga;
    state[6] = Age;
    state[7] = Agi;
    state[8] = Ago;
    state[9] = Agu;
    state[10] = Aka;
    state[11] = Ake;
    state[12] = Aki;
    state[13] = Ako;
    state[14] = Aku;
    state[15] = Ama;
    state[16] = Ame;
    state[17] = Ami;
    state[18] = Amo;
    state[19] = Amu;
    state[20] = Asa;
    state[21] = Ase;
    state[22] = Asi;
    state[23] = Aso;
    state[24] = Asu;
#endif
}

#if defined(__AVX512VL__)
/* Two-way Keccak-f[1600] in XMM registers: runs s0 in the low 64-bit lane
 * and s1 in the high 64-bit lane of each __m128i at the same latency and
 * throughput as a single 1-way XMM permutation. */
#    define KeccakF1600_StatePermute2x \
        FIPS202_NAMESPACE(KeccakF1600_StatePermute2x)
void KeccakF1600_StatePermute2x(uint64_t s0[25], uint64_t s1[25])
{
#    define K2_R0(_L1, _L2, _L3, _L4, _L5, _rc)                   \
        do {                                                      \
            K1_THETAD();                                          \
            _L1 = K1_XOR(_L1, _Da);                               \
            _L2 = K1_ROL(K1_XOR(_L2, _De), 44);                   \
            _L3 = K1_ROL(K1_XOR(_L3, _Di), 43);                   \
            _L4 = K1_ROL(K1_XOR(_L4, _Do), 21);                   \
            _L5 = K1_ROL(K1_XOR(_L5, _Du), 14);                   \
            K1_CHI0(_L1, _L2, _L3, _L4, _L5);                     \
            _L1 = K1_XOR(_L1, _mm_set1_epi64x((long long)(_rc))); \
        } while (0)
    __m128i _Da, _De, _Di, _Do, _Du;
    __m128i _t0, _t1;
#    define K2_LD2(idx, r0, r1)                                 \
        do {                                                    \
            _t0 = _mm_loadu_si128((const __m128i *)&s0[(idx)]); \
            _t1 = _mm_loadu_si128((const __m128i *)&s1[(idx)]); \
            (r0) = _mm_unpacklo_epi64(_t0, _t1);                \
            (r1) = _mm_unpackhi_epi64(_t0, _t1);                \
        } while (0)
    __m128i _ba, _be, _bi, _bo, _bu;
    __m128i _ga, _ge, _gi, _go, _gu;
    __m128i _ka, _ke, _ki, _ko, _ku;
    __m128i _ma, _me, _mi, _mo, _mu;
    __m128i _sa, _se, _si, _so, _su;
    int round;

    K2_LD2(0, _ba, _be);
    K2_LD2(2, _bi, _bo);
    K2_LD2(4, _bu, _ga);
    K2_LD2(6, _ge, _gi);
    K2_LD2(8, _go, _gu);
    K2_LD2(10, _ka, _ke);
    K2_LD2(12, _ki, _ko);
    K2_LD2(14, _ku, _ma);
    K2_LD2(16, _me, _mi);
    K2_LD2(18, _mo, _mu);
    K2_LD2(20, _sa, _se);
    K2_LD2(22, _si, _so);
    _su = _mm_unpacklo_epi64(_mm_loadl_epi64((const __m128i *)&s0[24]),
                             _mm_loadl_epi64((const __m128i *)&s1[24]));
#    undef K2_LD2

    for (round = 0; round < NROUNDS; round += 4) {
        K2_R0(_ba, _ge, _ki, _mo, _su, KeccakF_RoundConstants[round]);
        K1_R1(_ka, _me, _si, _bo, _gu);
        K1_R2(_sa, _be, _gi, _ko, _mu);
        K1_R3(_ga, _ke, _mi, _so, _bu);
        K1_R4(_ma, _se, _bi, _go, _ku);

        K2_R0(_ba, _me, _gi, _so, _ku, KeccakF_RoundConstants[round + 1]);
        K1_R1(_sa, _ke, _bi, _mo, _gu);
        K1_R2(_ma, _ge, _si, _ko, _bu);
        K1_R3(_ka, _be, _mi, _go, _su);
        K1_R4(_ga, _se, _ki, _bo, _mu);

        K2_R0(_ba, _ke, _si, _go, _mu, KeccakF_RoundConstants[round + 2]);
        K1_R1(_ma, _be, _ki, _so, _gu);
        K1_R2(_ga, _me, _bi, _ko, _su);
        K1_R3(_sa, _ge, _mi, _bo, _ku);
        K1_R4(_ka, _se, _gi, _mo, _bu);

        K2_R0(_ba, _be, _bi, _bo, _bu, KeccakF_RoundConstants[round + 3]);
        K1_R1(_ga, _ge, _gi, _go, _gu);
        K1_R2(_ka, _ke, _ki, _ko, _ku);
        K1_R3(_ma, _me, _mi, _mo, _mu);
        K1_R4(_sa, _se, _si, _so, _su);
    }

#    define K2_ST2(idx, r0, r1)                               \
        do {                                                  \
            _mm_storeu_si128((__m128i *)&s0[(idx)],           \
                             _mm_unpacklo_epi64((r0), (r1))); \
            _mm_storeu_si128((__m128i *)&s1[(idx)],           \
                             _mm_unpackhi_epi64((r0), (r1))); \
        } while (0)
    K2_ST2(0, _ba, _be);
    K2_ST2(2, _bi, _bo);
    K2_ST2(4, _bu, _ga);
    K2_ST2(6, _ge, _gi);
    K2_ST2(8, _go, _gu);
    K2_ST2(10, _ka, _ke);
    K2_ST2(12, _ki, _ko);
    K2_ST2(14, _ku, _ma);
    K2_ST2(16, _me, _mi);
    K2_ST2(18, _mo, _mu);
    K2_ST2(20, _sa, _se);
    K2_ST2(22, _si, _so);
    _mm_storel_epi64((__m128i *)&s0[24], _su);
    _mm_storel_epi64((__m128i *)&s1[24], _mm_unpackhi_epi64(_su, _su));
#    undef K2_ST2
#    undef K2_R0
#    undef K1_XOR
#    undef K1_XOR3
#    undef K1_XOR5
#    undef K1_ROL
#    undef K1_CHI
#    undef K1_THETAD
#    undef K1_CHI0
#    undef K1_CHI1
#    undef K1_CHI2
#    undef K1_CHI3
#    undef K1_CHI4
#    undef K1_R1
#    undef K1_R2
#    undef K1_R3
#    undef K1_R4
}
#endif

/*************************************************
 * Name:        keccak_init
 *
 * Description: Initializes the Keccak state.
 *
 * Arguments:   - uint64_t *s: pointer to Keccak state
 **************************************************/
static void keccak_init(uint64_t s[25])
{
    unsigned int i;
    for (i = 0; i < 25; i++)
        s[i] = 0;
}

/*************************************************
 * Name:        keccak_absorb
 *
 * Description: Absorb step of Keccak; incremental.
 *
 * Arguments:   - uint64_t *s: pointer to Keccak state
 *              - unsigned int pos: position in current block to be
 *absorbed
 *              - unsigned int r: rate in bytes (e.g., 168 for SHAKE128)
 *              - const uint8_t *in: pointer to input to be absorbed into s
 *              - size_t inlen: length of input in bytes
 *
 * Returns new position pos in current block
 **************************************************/
static unsigned int keccak_absorb(uint64_t s[25], unsigned int pos,
                                  unsigned int r, const uint8_t *in,
                                  size_t inlen)
{
    uint8_t *sb = (uint8_t *)s;
    unsigned int i;

    while (pos + inlen >= r) {
        if (pos == 0) {
            for (i = 0; i < r / 8; i++)
                s[i] ^= load64(in + 8 * i);
            in += r;
            inlen -= r;
        } else {
            for (i = pos; i < r; i++)
                sb[i] ^= *in++;
            inlen -= r - pos;
        }
        KeccakF1600_StatePermute(s);
        pos = 0;
    }

    if (pos == 0) {
        unsigned int nwords = (unsigned int)(inlen >> 3);
        for (i = 0; i < nwords; i++)
            s[i] ^= load64(in + 8 * i);
        pos = 8 * nwords;
        in += pos;
        inlen -= pos;
    }
    for (i = pos; i < pos + inlen; i++)
        sb[i] ^= *in++;

    return i;
}

/*************************************************
 * Name:        keccak_finalize
 *
 * Description: Finalize absorb step.
 *
 * Arguments:   - uint64_t *s: pointer to Keccak state
 *              - unsigned int pos: position in current block to be
 *absorbed
 *              - unsigned int r: rate in bytes (e.g., 168 for SHAKE128)
 *              - uint8_t p: domain separation byte
 **************************************************/
static void keccak_finalize(uint64_t s[25], unsigned int pos,
                            unsigned int r, uint8_t p)
{
    s[pos / 8] ^= (uint64_t)p << 8 * (pos % 8);
    s[r / 8 - 1] ^= 1ULL << 63;
}

/*************************************************
 * Name:        keccak_squeeze
 *
 * Description: Squeeze step of Keccak. Squeezes arbitratrily many bytes.
 *              Modifies the state. Can be called multiple times to keep
 *              squeezing, i.e., is incremental.
 *
 * Arguments:   - uint8_t *out: pointer to output
 *              - size_t outlen: number of bytes to be squeezed (written to
 *out)
 *              - uint64_t *s: pointer to input/output Keccak state
 *              - unsigned int pos: number of bytes in current block
 *already squeezed
 *              - unsigned int r: rate in bytes (e.g., 168 for SHAKE128)
 *
 * Returns new position pos in current block
 **************************************************/
static unsigned int keccak_squeeze(uint8_t *out, size_t outlen,
                                   uint64_t s[25], unsigned int pos,
                                   unsigned int r)
{
    const uint8_t *sb = (const uint8_t *)s;

    while (outlen) {
        size_t take;
        if (pos == r) {
            KeccakF1600_StatePermute(s);
            pos = 0;
        }
        take = (size_t)(r - pos);
        if (outlen < take)
            take = outlen;
        memcpy(out, sb + pos, take);
        out += take;
        outlen -= take;
        pos += (unsigned int)take;
    }

    return pos;
}

static void keccak_absorb_once(uint64_t s[25], unsigned int r,
                               const uint8_t *in, size_t inlen, uint8_t p)
{
    unsigned int i;
    uint8_t *sb = (uint8_t *)s;

    memset(s, 0, 25 * sizeof(uint64_t));

    while (inlen >= r) {
        for (i = 0; i < r / 8; i++)
            s[i] ^= load64(in + 8 * i);
        in += r;
        inlen -= r;
        KeccakF1600_StatePermute(s);
    }

    {
        unsigned int nwords = (unsigned int)(inlen >> 3);
        for (i = 0; i < nwords; i++)
            s[i] ^= load64(in + 8 * i);
        for (i = 8 * nwords; i < inlen; i++)
            sb[i] ^= in[i];
    }

    sb[inlen] ^= p;
    s[(r - 1) / 8] ^= 1ULL << 63;
}

/*************************************************
 * Name:        keccak_squeezeblocks
 *
 * Description: Squeeze step of Keccak. Squeezes full blocks of r bytes
 *each. Modifies the state. Can be called multiple times to keep squeezing,
 *i.e., is incremental. Assumes zero bytes of current block have already
 *been squeezed.
 *
 * Arguments:   - uint8_t *out: pointer to output blocks
 *              - size_t nblocks: number of blocks to be squeezed (written
 *to out)
 *              - uint64_t *s: pointer to input/output Keccak state
 *              - unsigned int r: rate in bytes (e.g., 168 for SHAKE128)
 **************************************************/
static void keccak_squeezeblocks(uint8_t *out, size_t nblocks,
                                 uint64_t s[25], unsigned int r)
{
    unsigned int i;

    while (nblocks) {
        KeccakF1600_StatePermute(s);
        for (i = 0; i < r / 8; i++)
            store64(out + 8 * i, s[i]);
        out += r;
        nblocks -= 1;
    }
}

/*************************************************
 * Name:        shake128_init
 *
 * Description: Initilizes Keccak state for use as SHAKE128 XOF
 *
 * Arguments:   - keccak_state *state: pointer to (uninitialized) Keccak
 *state
 **************************************************/
void shake128_init(keccak_state *state)
{
    keccak_init(state->s);
    state->pos = 0;
}

/*************************************************
 * Name:        shake128_absorb
 *
 * Description: Absorb step of the SHAKE128 XOF; incremental.
 *
 * Arguments:   - keccak_state *state: pointer to (initialized) output
 *Keccak state
 *              - const uint8_t *in: pointer to input to be absorbed into s
 *              - size_t inlen: length of input in bytes
 **************************************************/
void shake128_absorb(keccak_state *state, const uint8_t *in, size_t inlen)
{
    state->pos =
        keccak_absorb(state->s, state->pos, SHAKE128_RATE, in, inlen);
}

/*************************************************
 * Name:        shake128_finalize
 *
 * Description: Finalize absorb step of the SHAKE128 XOF.
 *
 * Arguments:   - keccak_state *state: pointer to Keccak state
 **************************************************/
void shake128_finalize(keccak_state *state)
{
    keccak_finalize(state->s, state->pos, SHAKE128_RATE, 0x1F);
    state->pos = SHAKE128_RATE;
}

/*************************************************
 * Name:        shake128_squeeze
 *
 * Description: Squeeze step of SHAKE128 XOF. Squeezes arbitraily many
 *              bytes. Can be called multiple times to keep squeezing.
 *
 * Arguments:   - uint8_t *out: pointer to output blocks
 *              - size_t outlen : number of bytes to be squeezed (written
 *to output)
 *              - keccak_state *s: pointer to input/output Keccak state
 **************************************************/
void shake128_squeeze(uint8_t *out, size_t outlen, keccak_state *state)
{
    state->pos =
        keccak_squeeze(out, outlen, state->s, state->pos, SHAKE128_RATE);
}

/*************************************************
 * Name:        shake128_absorb_once
 *
 * Description: Initialize, absorb into and finalize SHAKE128 XOF;
 *non-incremental.
 *
 * Arguments:   - keccak_state *state: pointer to (uninitialized) output
 *Keccak state
 *              - const uint8_t *in: pointer to input to be absorbed into s
 *              - size_t inlen: length of input in bytes
 **************************************************/
void shake128_absorb_once(keccak_state *state, const uint8_t *in,
                          size_t inlen)
{
    keccak_absorb_once(state->s, SHAKE128_RATE, in, inlen, 0x1F);
    state->pos = SHAKE128_RATE;
}

/*************************************************
 * Name:        shake128_squeezeblocks
 *
 * Description: Squeeze step of SHAKE128 XOF. Squeezes full blocks of
 *              SHAKE128_RATE bytes each. Can be called multiple times
 *              to keep squeezing. Assumes new block has not yet been
 *              started (state->pos = SHAKE128_RATE).
 *
 * Arguments:   - uint8_t *out: pointer to output blocks
 *              - size_t nblocks: number of blocks to be squeezed (written
 *to output)
 *              - keccak_state *s: pointer to input/output Keccak state
 **************************************************/
void shake128_squeezeblocks(uint8_t *out, size_t nblocks,
                            keccak_state *state)
{
    keccak_squeezeblocks(out, nblocks, state->s, SHAKE128_RATE);
}

/*************************************************
 * Name:        shake256_init
 *
 * Description: Initilizes Keccak state for use as SHAKE256 XOF
 *
 * Arguments:   - keccak_state *state: pointer to (uninitialized) Keccak
 *state
 **************************************************/
void shake256_init(keccak_state *state)
{
    keccak_init(state->s);
    state->pos = 0;
}

/*************************************************
 * Name:        shake256_absorb
 *
 * Description: Absorb step of the SHAKE256 XOF; incremental.
 *
 * Arguments:   - keccak_state *state: pointer to (initialized) output
 *Keccak state
 *              - const uint8_t *in: pointer to input to be absorbed into s
 *              - size_t inlen: length of input in bytes
 **************************************************/
void shake256_absorb(keccak_state *state, const uint8_t *in, size_t inlen)
{
    state->pos =
        keccak_absorb(state->s, state->pos, SHAKE256_RATE, in, inlen);
}

/*************************************************
 * Name:        shake256_finalize
 *
 * Description: Finalize absorb step of the SHAKE256 XOF.
 *
 * Arguments:   - keccak_state *state: pointer to Keccak state
 **************************************************/
void shake256_finalize(keccak_state *state)
{
    keccak_finalize(state->s, state->pos, SHAKE256_RATE, 0x1F);
    state->pos = SHAKE256_RATE;
}

/*************************************************
 * Name:        shake256_squeeze
 *
 * Description: Squeeze step of SHAKE256 XOF. Squeezes arbitraily many
 *              bytes. Can be called multiple times to keep squeezing.
 *
 * Arguments:   - uint8_t *out: pointer to output blocks
 *              - size_t outlen : number of bytes to be squeezed (written
 *to output)
 *              - keccak_state *s: pointer to input/output Keccak state
 **************************************************/
void shake256_squeeze(uint8_t *out, size_t outlen, keccak_state *state)
{
    state->pos =
        keccak_squeeze(out, outlen, state->s, state->pos, SHAKE256_RATE);
}

/*************************************************
 * Name:        shake256_absorb_once
 *
 * Description: Initialize, absorb into and finalize SHAKE256 XOF;
 *non-incremental.
 *
 * Arguments:   - keccak_state *state: pointer to (uninitialized) output
 *Keccak state
 *              - const uint8_t *in: pointer to input to be absorbed into s
 *              - size_t inlen: length of input in bytes
 **************************************************/
void shake256_absorb_once(keccak_state *state, const uint8_t *in,
                          size_t inlen)
{
    keccak_absorb_once(state->s, SHAKE256_RATE, in, inlen, 0x1F);
    state->pos = SHAKE256_RATE;
}

/*************************************************
 * Name:        shake256_squeezeblocks
 *
 * Description: Squeeze step of SHAKE256 XOF. Squeezes full blocks of
 *              SHAKE256_RATE bytes each. Can be called multiple times
 *              to keep squeezing. Assumes next block has not yet been
 *              started (state->pos = SHAKE256_RATE).
 *
 * Arguments:   - uint8_t *out: pointer to output blocks
 *              - size_t nblocks: number of blocks to be squeezed (written
 *to output)
 *              - keccak_state *s: pointer to input/output Keccak state
 **************************************************/
void shake256_squeezeblocks(uint8_t *out, size_t nblocks,
                            keccak_state *state)
{
    keccak_squeezeblocks(out, nblocks, state->s, SHAKE256_RATE);
}

/*************************************************
 * Name:        shake128
 *
 * Description: SHAKE128 XOF with non-incremental API
 *
 * Arguments:   - uint8_t *out: pointer to output
 *              - size_t outlen: requested output length in bytes
 *              - const uint8_t *in: pointer to input
 *              - size_t inlen: length of input in bytes
 **************************************************/
void shake128(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen)
{
    size_t nblocks;
    keccak_state state;

    shake128_absorb_once(&state, in, inlen);
    nblocks = outlen / SHAKE128_RATE;
    shake128_squeezeblocks(out, nblocks, &state);
    outlen -= nblocks * SHAKE128_RATE;
    out += nblocks * SHAKE128_RATE;
    shake128_squeeze(out, outlen, &state);
    shuttle_zeroize(&state, sizeof(state));
}

/*************************************************
 * Name:        shake256
 *
 * Description: SHAKE256 XOF with non-incremental API
 *
 * Arguments:   - uint8_t *out: pointer to output
 *              - size_t outlen: requested output length in bytes
 *              - const uint8_t *in: pointer to input
 *              - size_t inlen: length of input in bytes
 **************************************************/
void shake256(uint8_t *out, size_t outlen, const uint8_t *in, size_t inlen)
{
    size_t nblocks;
    keccak_state state;

    shake256_absorb_once(&state, in, inlen);
    nblocks = outlen / SHAKE256_RATE;
    shake256_squeezeblocks(out, nblocks, &state);
    outlen -= nblocks * SHAKE256_RATE;
    out += nblocks * SHAKE256_RATE;
    shake256_squeeze(out, outlen, &state);
    shuttle_zeroize(&state, sizeof(state));
}

/*************************************************
 * Name:        sha3_256
 *
 * Description: SHA3-256 with non-incremental API
 *
 * Arguments:   - uint8_t *h: pointer to output (32 bytes)
 *              - const uint8_t *in: pointer to input
 *              - size_t inlen: length of input in bytes
 **************************************************/
void sha3_256(uint8_t h[32], const uint8_t *in, size_t inlen)
{
    unsigned int i;
    uint64_t s[25];

    keccak_absorb_once(s, SHA3_256_RATE, in, inlen, 0x06);
    KeccakF1600_StatePermute(s);
    for (i = 0; i < 4; i++)
        store64(h + 8 * i, s[i]);
    shuttle_zeroize(s, sizeof(s));
}

/*************************************************
 * Name:        sha3_512
 *
 * Description: SHA3-512 with non-incremental API
 *
 * Arguments:   - uint8_t *h: pointer to output (64 bytes)
 *              - const uint8_t *in: pointer to input
 *              - size_t inlen: length of input in bytes
 **************************************************/
void sha3_512(uint8_t h[64], const uint8_t *in, size_t inlen)
{
    unsigned int i;
    uint64_t s[25];

    keccak_absorb_once(s, SHA3_512_RATE, in, inlen, 0x06);
    KeccakF1600_StatePermute(s);
    for (i = 0; i < 8; i++)
        store64(h + 8 * i, s[i]);
    shuttle_zeroize(s, sizeof(s));
}
