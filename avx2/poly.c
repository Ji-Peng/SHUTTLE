/*
 * poly.c -- scheme-domain polynomial arithmetic helpers + the fused
 * public-key unpack.
 *
 * These wrap the per-coefficient reduce.{c,h} primitives over the signed
 * int32 `poly` type.  Every loop is fixed-length (N) and the underlying
 * reduce32 / addm16 helpers are division-free, masked-correction Barrett
 * (constant-time): so the helpers contain NO data-dependent branch, index,
 * shift count, or hardware divide -- they run on possibly-secret s/e'/NTT
 * residues and must satisfy the constant-time scan.
 *
 * The NTT shim entry points (poly_ntt / poly_invntt_tomont /
 * poly_pointwise_montgomery / poly_ntt_canonical / poly_ntt_import) live
 * in poly_ntt.c, not here.
 */
#include "poly.h"

#include <stddef.h>
#include <stdint.h>

#include "ct.h"
#include "params.h"
#include "reduce.h"

/* AVX2 fork: poly_sqnorm (the squared-norm gate of Sign normcheck and
 * Verify z-reconstruction) and poly16_add (the NTT-domain accumulation of
 * mat_mul) are vectorized.  Every other helper is identical to ref/poly.c.
 * Both SIMD paths are lane-wise bit-exact mirrors of the scalar code, so
 * the avx2 KAT stays byte-exact to ref. */
#if defined(USE_AVX2_NTT) || defined(USE_AVX512_NTT)
#    define SHUTTLE_POLY_SIMD 1
#    include "simd_red.h"
#endif

/*************************************************
 * Name:        poly16_add
 *
 * Description: c = a + b in the canonical [0,q) NTT domain (addm16).
 **************************************************/
void poly16_add(poly16 *c, const poly16 *a, const poly16 *b)
{
    unsigned i;
#ifdef SHUTTLE_POLY_SIMD
    /* 16 coeffs / iteration, bit-exact to addm16: with c = q - b in
     * [1, q], a + b mod q = a - c + (q if a < c). a - c is taken mod 2^16
     * and lands in [0, q) after the masked add; a >= c iff
     * max_u16(a, c) == a. Branch-free. */
    const __m256i vq = _mm256_set1_epi16((short)Q);
    for (i = 0; i < N; i += 16) {
        __m256i va = _mm256_loadu_si256((const __m256i *)&a->coeffs[i]);
        __m256i vb = _mm256_loadu_si256((const __m256i *)&b->coeffs[i]);
        __m256i vc = _mm256_sub_epi16(vq, vb);
        __m256i ge = _mm256_cmpeq_epi16(_mm256_max_epu16(va, vc), va);
        __m256i d = _mm256_sub_epi16(va, vc);
        d = _mm256_add_epi16(d, _mm256_andnot_si256(ge, vq));
        _mm256_storeu_si256((__m256i *)&c->coeffs[i], d);
    }
#else
    for (i = 0; i < N; ++i)
        c->coeffs[i] = addm16(a->coeffs[i], b->coeffs[i]);
#endif
}

/*************************************************
 * Name:        poly_sqnorm
 *
 * Description: Exact integer squared L2 norm of a, accumulated in int64
 *              with no modular reduction.  Each |a[i]| is clamped in
 *              constant time to 32767 (32767^2 > BV_SQ in all modes) so
 *              arbitrary int32 inputs never overflow int64 and scalar /
 *              SIMD backends agree bit-for-bit.
 **************************************************/
int64_t poly_sqnorm(const poly *a)
{
#ifdef SHUTTLE_POLY_SIMD
    /* 16 coeffs / iteration: unsigned |c_k| clamped to [0, 32767] via
     * vpabsd + vpminud (handles INT32_MIN = 0x80000000 -> 32767 without
     * UB), packed into 16 non-negative int16 lanes, squared and pairwise
     * summed via vpmaddwd (2*32767^2 = 2147352578 < INT32_MAX, no signed
     * 32-bit overflow), then widened to int64. */
    __m256i acc = _mm256_setzero_si256();
    const __m256i vcap = _mm256_set1_epi32(32767);
    const __m256i vmask32 = _mm256_set1_epi64x(0xFFFFFFFFLL);
    unsigned k;
    for (k = 0; k < N; k += 16) {
        __m256i c0 = _mm256_loadu_si256((const __m256i *)&a->coeffs[k]);
        __m256i c1 =
            _mm256_loadu_si256((const __m256i *)&a->coeffs[k + 8]);
        __m256i r0 = _mm256_min_epu32(_mm256_abs_epi32(c0), vcap);
        __m256i r1 = _mm256_min_epu32(_mm256_abs_epi32(c1), vcap);
        __m256i r16 = _mm256_packs_epi32(r0, r1);
        __m256i sq = _mm256_madd_epi16(r16, r16);
        __m256i lo = _mm256_and_si256(sq, vmask32);
        __m256i hi = _mm256_srli_epi64(sq, 32);
        acc = _mm256_add_epi64(acc, _mm256_add_epi64(lo, hi));
    }
    return simd_hsum_epi64(acc);
#else
    int64_t acc = 0;
    unsigned i;
    for (i = 0; i < N; ++i) {
        uint32_t ux = (uint32_t)a->coeffs[i];
        uint32_t neg = ct_barrier_u32(0u - (ux >> 31));
        uint32_t ax = (ux ^ neg) - neg;
        uint32_t gt = ct_mask_u32((32767u - ax) >> 31);
        uint32_t c = (gt & 32767u) | (~gt & ax);
        acc += (int64_t)((uint64_t)c * (uint64_t)c);
    }
    return acc;
#endif
}

/*
 * unpack_pk_bn -- fused bitunpack + alpha_b rescale (FAST trusted path).
 *
 * Reads EM packed pk polynomials (each POLYPK_PACKEDBYTES bytes, d_b-bit
 * LSB-first fields) and writes EM poly's holding b = alpha_b*b1 in [0, q).
 * See poly.h for the full SHUTTLE-divergence rationale: the *alpha_b
 * rescale alone canonicalizes (no cond-subtract of q, no nttunpack).
 * Trusted input -> NO b1 < ceil(q/alpha_b) range check (that guard lives
 * in pk_decode in packing.c).
 *
 * The bit reader uses the SAME data-independent LSB-first byte-schedule
 * accumulator as bytes_to_poly (packing.c): no per-bit branch, no
 * data-dependent shift count -> KAT-stable, constant-time.
 */
void unpack_pk_bn(poly b[EM], const uint8_t *packed)
{
    /* alpha_b is a power of two for all sets (2/2/4): rescale is a left
     * shift by log2(alpha_b).  Asserted reproducible. */
    _Static_assert((ALPHA_B & (ALPHA_B - 1)) == 0,
                   "alpha_b must be a power of two for the shift rescale");
    const unsigned shift = (ALPHA_B == 2) ? 1u : 2u; /* log2(alpha_b) */
    const uint32_t mask = ((uint32_t)1u << DB_BITS) - 1u;

    unsigned p, i;
    for (p = 0; p < (unsigned)EM; ++p) {
        const uint8_t *in = packed + (size_t)p * POLYPK_PACKEDBYTES;
        uint32_t acc = 0; /* bit accumulator (LSB-first)              */
        unsigned accbits = 0;
        unsigned bytepos = 0;
        for (i = 0; i < N; ++i) {
            /* Refill the accumulator until it holds >= DB_BITS bits.
             * DB_BITS <= 15 and acc is 32-bit, so accbits < 8 before each
             * refill guarantees no overflow.  Byte schedule depends only
             * on the loop counters, never on the data. */
            while (accbits < DB_BITS) {
                acc |= (uint32_t)in[bytepos++] << accbits;
                accbits += 8;
            }
            uint32_t b1 = acc & mask; /* d_b-bit field, in [0,2^d_b) */
            acc >>= DB_BITS;
            accbits -= DB_BITS;
            /* b = alpha_b * b1, lands in [0,q) on its own (trusted). */
            b[p].coeffs[i] = (int32_t)(b1 << shift);
        }
    }
}
