/*
 * irs.c -- SHUTTLE RejectSample / R reference (scalar, integer-only, CT).
 *
 * The rejection-free inner masking transition (Algorithms alg:RejectSample
 * and alg:Ryv).  See irs.h for the full contract: the 0x09||seed_y
 * coins, the ascending-j traversal, the base-2->ln multiply by
 * 2 r^2 ln2, the N=29 / 15-boundary-pair interval test, and the isochrony
 * / secret-vs-public leakage argument.
 *
 * Constant-time discipline (irs.h "ISOCHRONY / LEAKAGE"):
 *   - the ONLY branch on the IRS path is the ascending-j  if (c[j])  gate,
 *     whitelisted because c is PUBLIC (recomputed by the verifier);
 *   - the sign-normalize, the 15-pair interval test, and the z -= flag*v
 *     update are branchless (two's-complement masks);
 *   - no division/modulo; the u-vs-boundary comparison is exact in
 * __int128.
 *
 * The inner products run on the RAW signed scheme-domain coefficients (NOT
 * mod-q-centered): sk_tilde and y are small signed integers, so we do NOT
 * use poly_sqnorm (which centers mod q and would corrupt them) -- we
 * accumulate the products directly in int64.
 *
 * === AVX2/AVX-512 FORK ===
 * This fork runs the transitions on int16 working copies behind
 * SHUTTLE_IRS_SIMD.  z is held as int16 and sk_tilde as a 2n-entry int16
 * table [-sk_tilde, sk_tilde] per component, so sk_tilde . X^j is the
 * contiguous window starting at n - j and needs no rotation pass.  The
 * update of one transition and the inner product of the next one share a
 * single pass over z (as in ref).  The value ranges stated before the
 * inner products make every int16 value and every int32 partial sum exact,
 * so the result is byte-identical to ref.  CT discipline preserved:
 * branchless, no idiv/%, no float; j is PUBLIC (a challenge index), so the
 * window offsets leak nothing, and the secret step sign is applied with a
 * mask.
 */
#include "irs.h"

#include <stdint.h>
#include <string.h>

#include "approx_log.h"
#include "ct.h"
#include "params.h"
#include "poly.h"
#include "sampler_u.h"
#include "symmetric.h"
#include "zeroize.h"

/* The transitions are vectorized in the avx2/avx512 forks (same guard the
 * rest of the SIMD scheme code uses). */
#if (defined(USE_AVX2_NTT) && defined(__AVX2__)) || \
    (defined(USE_AVX512_NTT) && defined(__AVX512F__))
#    define SHUTTLE_IRS_SIMD 1
#    include <immintrin.h>
#endif

/* ===================================================================== *
 *  IRS SINGLE-BUFFER PRNG SCHEDULE (the bulk-draw optimization)         *
 * ===================================================================== *
 *
 * RejectSample is rejection-FREE: it runs EXACTLY tau transitions (irs.h),
 * each consuming a FIXED 18 bytes (10 exponent + 8 mantissa).  So the
 * IRS reads EXACTLY tau*18 bytes of coins (756/1044/2070 for
 * SHUTTLE-128/256/512), DETERMINISTIC and PUBLIC in length.  irs_coins
 * computes the whole buffer once; reject_sample decodes each transition's
 * 18-byte slice (ascending j) via sampler_u_decode.
 *
 *  - Under SHA3_MODE the buffer is four SHAKE256 lanes
 *    0x09||seed_y||LE16(i) of ceil(tau/4)*18 bytes each, concatenated, and
 *    computed by one four-lane call (2 / 2 / 4 lane permutations instead
 * of 6 / 8 / 16 serial ones).
 *  - Under NGCC_MODE the buffer is the single stream 0x09||seed_y, drawn
 *    in ONE xof256_squeeze, i.e. one SM3 Hash-DRBG generate of
 *    ceil(tau*18/32) blocks.  The avx2/avx512 backends compute those
 *    blocks N-way and BYTE-EXACT to the scalar squeeze (irs_bulk_fill).
 */
#define IRS_BULK_BYTES ((size_t)TAU * IRS_BLOCK_BYTES)
_Static_assert(IRS_COIN_BYTES >= IRS_BULK_BYTES,
               "the coin buffer holds every transition's block");
/* SM3-DRBG blocks for the bulk fill: ceil(tau*18 / 32) (24/33/65 for the
 * three sets).  Bounds the per-block message/digest scratch arrays. */
#define IRS_BULK_MAX_BLOCKS (((size_t)TAU * IRS_BLOCK_BYTES + 31) / 32)
_Static_assert(IRS_BLOCK_BYTES == 18, "SamplerU block is 18 bytes");

/* ---- N-way bulk DRBG fill (NGCC only; behind USE_AVX2/AVX512_XOF_NWAY)
 * --
 *
 * A single scalar NGCC xof256_squeeze(ctx, buf, L) == one
 * sm3xof_squeeze: it emits m = ceil(L/32) blocks  SM3(V+0), SM3(V+1),
 * ..., SM3(V+m-1)  (each the SM3 hash of the 55-byte working state V
 * incremented i times), copies the first L bytes out (the tail block is
 * truncated; L is a whole number of bytes here), THEN advances the state
 * once by  V <- V + SM3(0x03||V) + C + ctr ; ctr++.
 *
 * The m blocks are INDEPENDENT SM3 compressions of distinct 55-byte
 * messages (V+i), so they map directly onto the 8-way sm3hash_avx2 /
 * 16-way sm3hash_avx512 cores (same length per lane).  We compute them
 * N-way, splice them into buf, and do the SINGLE scalar state update
 * verbatim -- producing bytes BIT-IDENTICAL to the scalar sm3xof_squeeze.
 * Validated by the ref==avx2==avx512 KAT gate. */
#if !defined(SHA3_MODE) &&                                \
    ((defined(USE_AVX2_XOF_NWAY) && defined(__AVX2__)) || \
     (defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)))
#    define IRS_NWAY_BULK 1
#    include "sm3xof.h" /* SM3XOF_SEEDLEN, sm3xof_ctx (== xof_ctx) */
#    if defined(USE_AVX512_XOF_NWAY) && defined(__AVX512F__)
#        include "auxfunc_avx512.h" /* sm3hash_avx512 (16-way) */
#        define IRS_SM3_NWAY SM3_WAY_AVX512
#        define irs_sm3hash_nway sm3hash_avx512
#    else
#        include "auxfunc_avx2.h" /* sm3hash_avx2 (8-way) */
#        define IRS_SM3_NWAY SM3_WAY_AVX2
#        define irs_sm3hash_nway sm3hash_avx2
#    endif

#    define IRS_SM3_OUTLEN SM3XOF_OUTLEN

/* N-way bulk generate of L (<= IRS_BULK_BYTES) bytes off the NGCC XOF
 * ctx, byte-exact to the scalar sm3xof_squeeze(ctx, buf, L). */
static void irs_bulk_fill_nway(xof_ctx *ctx, uint8_t *buf, size_t L)
{
    sm3xof_ctx *sx = ctx;
    const size_t m = (L + IRS_SM3_OUTLEN - 1) >> 5;
    unsigned char data[IRS_BULK_MAX_BLOCKS][SM3XOF_SEEDLEN];
    unsigned char dgst[IRS_BULK_MAX_BLOCKS][IRS_SM3_OUTLEN];
    const unsigned char *mp[IRS_SM3_NWAY];
    unsigned char *dp[IRS_SM3_NWAY];
    size_t i, b, off;

    /* Run any deferred state update (and lazy C derivation) before
     * squeezing; leave the post-squeeze update deferred for the next call.
     */
    sm3xof_prepare_squeeze(sx);

    /* Build the m messages V+i (55 bytes each). */
    memcpy(data[0], sx->V, SM3XOF_SEEDLEN);
    for (i = 1; i < m; i++) {
        memcpy(data[i], data[i - 1], SM3XOF_SEEDLEN);
        sm3xof_inc_bn55(data[i]);
    }

    /* Hash all m blocks N-way (pad the trailing lanes with block 0). */
    for (b = 0; b < m; b += IRS_SM3_NWAY) {
        unsigned k;
        for (k = 0; k < IRS_SM3_NWAY; k++) {
            size_t idx = b + k;
            mp[k] = (idx < m) ? data[idx] : data[0];
            dp[k] = (idx < m) ? dgst[idx] : dgst[0];
        }
        irs_sm3hash_nway(mp, (unsigned long long)SM3XOF_SEEDLEN * 8, dp);
    }

    /* Splice the digests into buf (tail block truncated; L whole bytes).
     */
    for (i = 0, off = 0; i < m; i++) {
        size_t take =
            (L - off >= IRS_SM3_OUTLEN) ? IRS_SM3_OUTLEN : L - off;
        memcpy(buf + off, dgst[i], take);
        off += take;
    }

    shuttle_zeroize(data, sizeof(data));
    shuttle_zeroize(dgst, sizeof(dgst));
}
#endif /* IRS_NWAY_BULK */

/* Fill the tau*18 IRS PRNG buffer.  Scalar/SHA3: one xof256_squeeze.  NGCC
 * avx2/avx512: the N-way bulk DRBG generate (byte-exact to the scalar). */
#if !defined(SHA3_MODE)
static void irs_bulk_fill(xof_ctx *ctx, uint8_t *buf, size_t L)
{
#    if defined(IRS_NWAY_BULK)
    irs_bulk_fill_nway(ctx, buf, L);
#    else
    xof256_squeeze(ctx, buf, L);
#    endif
}
#endif

/* IRS coins (irs.h).  SHA3: four SHAKE256 lanes 0x09||seed_y||LE16(i) of
 * IRS_LANE_BYTES each, concatenated; one four-lane call computes them, so
 * the 2 / 2 / 4 permutations per lane run side by side instead of the
 * 6 / 8 / 16 serial ones of a single 18*tau-byte stream.  NGCC: one
 * stream 0x09||seed_y, filled in one bulk squeeze. */
void irs_coins(uint8_t coins[IRS_COIN_BYTES],
               const uint8_t seed_y[SECRETSEEDBYTES])
{
#if defined(SHA3_MODE)
    uint8_t in[SHAKE256_LANES]
              [1 + SECRETSEEDBYTES + 2 + SHAKE256_LANES_SLACK];
    uint8_t *out[SHAKE256_LANES];
    const uint8_t *inp[SHAKE256_LANES];
    unsigned i;

    _Static_assert(SHAKE256_LANES == 4, "IRS_COIN_BYTES assumes 4 lanes");
    for (i = 0; i < SHAKE256_LANES; i++) {
        in[i][0] = DS_IRS;
        memcpy(in[i] + 1, seed_y, SECRETSEEDBYTES);
        in[i][1 + SECRETSEEDBYTES] = (uint8_t)i; /* LE16(i) */
        in[i][2 + SECRETSEEDBYTES] = 0;
        memset(in[i] + 3 + SECRETSEEDBYTES, 0, SHAKE256_LANES_SLACK);
        inp[i] = in[i];
        out[i] = coins + (size_t)i * IRS_LANE_BYTES;
    }
    shake256_lanes4(out, IRS_LANE_BYTES, inp, 1 + SECRETSEEDBYTES + 2);
    shuttle_zeroize(in, sizeof in);
#else
    uint8_t in[1 + SECRETSEEDBYTES];
    xof_ctx ctx;

    in[0] = DS_IRS;
    memcpy(in + 1, seed_y, SECRETSEEDBYTES);
    xof256_init(&ctx, in, sizeof in);
    irs_bulk_fill(&ctx, coins, IRS_BULK_BYTES);
    shuttle_zeroize(in, sizeof in);
    shuttle_zeroize(&ctx, sizeof ctx);
#endif
}

/* The u-vs-boundary comparison and the 2 r^2 ln2 multiply use GNU __int128
 * (a GCC/Clang extension ISO C does not define; -Wpedantic flags it).
 * Localize the suppression to this TU's __int128 use.
 */
#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic push
#    pragma GCC diagnostic ignored "-Wpedantic"
#endif

/* ===================================================================== *
 *  IRS R-transition fixed-point constant                                *
 *  Owned by tools/gen_irs_consts.py; re-derived by `make check-consts`.  *
 * ===================================================================== */
/* @@AUTOGEN:irs_consts@@ BEGIN */
/* IRS R-transition fixed-point constant (gen_irs_consts.py).
 *
 *   2 r^2 ln 2 = 2*825^2*ln2 = 943546.5995372255524442...
 *   R2LN2_QSHIFT = 44   (the Q-scale F; u is carried at Q44)
 *   R2LN2_QF     = round(2 r^2 ln2 * 2^44) = 16599047320634951608
 *                = 0xE65BA997B45887B8  (fits uint64_t:
 * 16599047320634951608 < 2^64)
 *
 * relative error of the rounded constant = 2^-65.1577; amplified additive
 * natural-log error |ln U|*relerr <= 56.15*2^-65.1577 ~ 2^-59.3464
 * (binding |ln U|); total delta_log ~ 2^-58.5703, accumulated delta_tau ~
 * 2^-46.7048
 * (< 2^-45 budget).  See gen_irs_consts.py +
 * log/irs_consts_derivation.txt.
 */
#define R2LN2_QSHIFT 44
#define R2LN2_QF UINT64_C(16599047320634951608)
/* @@AUTOGEN:irs_consts@@ END */

_Static_assert(TWO_RSQ == 1361250L, "2 r^2 = 2*825^2 = 1361250");

/* ===================================================================== *
 *  Value ranges of the fused transition                                 *
 * ===================================================================== *
 *
 * Every bound below follows from public parameters and from checks that
 * run before reject_sample is reached:
 *   - y is a SampleY output, y = +-(WIDE_K*x + lo) with the CDT index
 *     x <= WIDE_RCDT_LEN and 0 <= lo < WIDE_K, so
 *     |y| <= IRS_Y_MAX = WIDE_K*WIDE_RCDT_LEN + WIDE_K - 1  (9471);
 *   - sk_tilde = StretchS([1, s, e']) and unpack_sk rejects any key with
 *     |s| > BS_ENC or |e'| > BE_ENC.  Component 0 is ALPHA_1 times the
 *     constant polynomial 1, so its l1 norm is ALPHA_1; the s components
 *     have |coeff| <= ALPHA_S*BS_ENC and the e' components
 *     |coeff| <= ALPHA_E*BE_ENC.  IRS_S_MAX bounds every coefficient and
 *     IRS_S_L1_MAX the l1 norm of every component;
 *   - each of the TAU transitions adds +-sk_tilde X^j to z, which moves
 *     every coefficient by at most IRS_S_MAX, so at every step
 *     |z| <= IRS_Z_MAX = IRS_Y_MAX + TAU*IRS_S_MAX.
 * The per-component partial sum of <z, sk_tilde X^j> is bounded by
 * IRS_Z_MAX * IRS_S_L1_MAX (every subset of its terms is too), which the
 * assertion below keeps under 2^31: one component accumulates exactly in
 * int32 and only the cross-component sum needs int64.  The SIMD forks also
 * rely on IRS_Z_MAX < 2^15 and IRS_S_MAX < 2^15 to carry z and sk_tilde in
 * int16 lanes.
 */
#define IRS_MAX2(a, b) ((a) > (b) ? (a) : (b))
#define IRS_Y_MAX (WIDE_K * WIDE_RCDT_LEN + WIDE_K - 1)
#define IRS_S_MAX_SE IRS_MAX2((ALPHA_S * BS_ENC), (ALPHA_E * BE_ENC))
#define IRS_S_MAX IRS_MAX2(ALPHA_1, IRS_S_MAX_SE)
#define IRS_S_L1_MAX IRS_MAX2(ALPHA_1, (N * IRS_S_MAX_SE))
#define IRS_Z_MAX (IRS_Y_MAX + TAU * IRS_S_MAX)
_Static_assert(1LL * IRS_Z_MAX * IRS_S_L1_MAX <= 2147483647LL,
               "per-component IRS inner product fits int32");
_Static_assert(IRS_Z_MAX <= 32767 && IRS_S_MAX <= 32767,
               "IRS z and sk_tilde fit int16");

/* ===================================================================== *
 *  Exact integer inner products (raw signed coeffs)                     *
 * ===================================================================== */

#if defined(SHUTTLE_IRS_SIMD)
/* ===================================================================== *
 *  int16 SIMD transition kernels                                        *
 * ===================================================================== *
 *
 * Working state, per component i (N is a multiple of 64, so every 2x
 * unrolled loop below covers whole vectors):
 *   z16[i][k]   = z[i].coeffs[k]                 (|z| <= IRS_Z_MAX < 2^15)
 *   ext[i][k]   = -sk_tilde[i].coeffs[k],  k < N  (|.| <= IRS_S_MAX)
 *   ext[i][N+k] =  sk_tilde[i].coeffs[k]
 * The k-th coefficient of sk_tilde[i] . X^j is sk_tilde[i][k-j] for
 * k >= j and -sk_tilde[i][N+k-j] for k < j; both cases equal
 * ext[i][N-j+k], so the rotation is the window w = ext[i] + (N - j).
 *
 * The inner product uses the int16 pair multiply-add into int32 lanes.
 * Each int32 lane, and the horizontal sum of one component, is a sum over
 * a subset of the terms z16[i][k]*w[k], hence bounded by
 * IRS_Z_MAX * IRS_S_L1_MAX < 2^31: int32 is exact per component and the
 * components are added in int64.  The update z - e*w stays within
 * IRS_Z_MAX, so the int16 subtraction never wraps.
 */
#    if defined(__AVX512F__)
/* IRS_VEC: int16 lanes per vector. */
#        define IRS_VEC 32
typedef __m512i irs_vec;
static inline int32_t irs_hsum32(irs_vec v)
{
    return (int32_t)_mm512_reduce_add_epi32(v);
}
#        if N >= 1024
static inline int64_t irs_hsum32_i64(irs_vec v)
{
    __m512i s = _mm512_add_epi64(
        _mm512_cvtepi32_epi64(_mm512_castsi512_si256(v)),
        _mm512_cvtepi32_epi64(_mm512_extracti64x4_epi64(v, 1)));
    __m256i s2 = _mm256_add_epi64(_mm512_castsi512_si256(s),
                                  _mm512_extracti64x4_epi64(s, 1));
    __m128i s1 = _mm_add_epi64(_mm256_castsi256_si128(s2),
                               _mm256_extracti128_si256(s2, 1));
    return (int64_t)_mm_cvtsi128_si64(s1) +
           (int64_t)_mm_extract_epi64(s1, 1);
}
#        endif
#    else
#        define IRS_VEC 16
typedef __m256i irs_vec;
static inline int32_t irs_hsum32(irs_vec v)
{
    __m128i s = _mm_add_epi32(_mm256_castsi256_si128(v),
                              _mm256_extracti128_si256(v, 1));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, 0x4E));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, 0xB1));
    return (int32_t)_mm_cvtsi128_si32(s);
}
#        if N >= 1024
static inline int64_t irs_hsum32_i64(irs_vec v)
{
    __m256i s = _mm256_add_epi64(
        _mm256_cvtepi32_epi64(_mm256_castsi256_si128(v)),
        _mm256_cvtepi32_epi64(_mm256_extracti128_si256(v, 1)));
    __m128i s1 = _mm_add_epi64(_mm256_castsi256_si128(s),
                               _mm256_extracti128_si256(s, 1));
    return (int64_t)_mm_cvtsi128_si64(s1) +
           (int64_t)_mm_extract_epi64(s1, 1);
}
#        endif
#    endif
_Static_assert(N % (2 * IRS_VEC) == 0,
               "N is a whole number of 2x-unrolled int16 vectors");

#    if N >= 1024
/* At N >= 1024, 64-byte row padding breaks exact 4096-byte 4K-aliasing
 * strides between st->z[i] (2048 B) and st->ext[i] (4096 B). */
#        define IRS_STATE_PAD 32
#    else
#        define IRS_STATE_PAD 0
#    endif

/* 64-byte alignment keeps every z16 row access inside whole cache lines
 * (the window loads at public offsets are unaligned by design). */
typedef struct {
    int16_t z[KVEC][N + IRS_STATE_PAD];
    int16_t ext[KVEC][2 * N + IRS_STATE_PAD];
} __attribute__((aligned(64))) irs_state;

/* Collect ascending indices j where c->coeffs[j] == 1.
 * c is PUBLIC (whitelisted in irs.h), so bit-mask scanning leaks nothing.
 */
static inline unsigned int irs_collect_jl(unsigned short jl[N],
                                          const poly *c)
{
    unsigned int j, cnt = 0;
#    if defined(__AVX512F__)
    const __m512i vone = _mm512_set1_epi32(1);
    for (j = 0; j < N; j += 16) {
        uint32_t mask = (uint32_t)_mm512_cmpeq_epi32_mask(
            _mm512_loadu_si512((const void *)&c->coeffs[j]), vone);
        while (mask) {
            jl[cnt++] =
                (unsigned short)(j + (unsigned)__builtin_ctz(mask));
            mask &= mask - 1u;
        }
    }
#    else
    const __m256i vone = _mm256_set1_epi32(1);
    for (j = 0; j < N; j += 8) {
        __m256i eq = _mm256_cmpeq_epi32(
            _mm256_loadu_si256((const __m256i *)&c->coeffs[j]), vone);
        uint32_t mask =
            (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(eq));
        while (mask) {
            jl[cnt++] =
                (unsigned short)(j + (unsigned)__builtin_ctz(mask));
            mask &= mask - 1u;
        }
    }
#    endif
    return cnt;
}

#    if N < 1024
/* Fused setup pass: pack y -> st->z and +-sk_tilde -> st->ext, accumulate
 * V = <sk_tilde, sk_tilde> in the same pass, and (if j0 < N) immediately
 * compute t0 = <y, sk_tilde . X^j0> per component while z[i] and ext[i]
 * are hot in L1d. */
static int64_t irs_state_load_norm2_dot(irs_state *st, const poly y[KVEC],
                                        const poly sk_tilde[KVEC],
                                        unsigned int j0, int64_t *V_out)
{
    int64_t V = 0;
    int64_t t0 = 0;
    unsigned i, k;
#        if defined(__AVX512F__)
    const __m512i vz = _mm512_setzero_si512();
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        int16_t *ei = st->ext[i];
        __m512i v0 = vz, v1 = vz;
        for (k = 0; k < N; k += 64) {
            __m256i y0l = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k]));
            __m256i y0h = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k + 16]));
            __m256i y1l = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k + 32]));
            __m256i y1h = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k + 48]));
            _mm512_store_si512(
                (void *)(zi + k),
                _mm512_inserti64x4(_mm512_castsi256_si512(y0l), y0h, 1));
            _mm512_store_si512(
                (void *)(zi + k + 32),
                _mm512_inserti64x4(_mm512_castsi256_si512(y1l), y1h, 1));

            __m256i s0l = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&sk_tilde[i].coeffs[k]));
            __m256i s0h = _mm512_cvtepi32_epi16(_mm512_loadu_si512(
                (const void *)&sk_tilde[i].coeffs[k + 16]));
            __m256i s1l = _mm512_cvtepi32_epi16(_mm512_loadu_si512(
                (const void *)&sk_tilde[i].coeffs[k + 32]));
            __m256i s1h = _mm512_cvtepi32_epi16(_mm512_loadu_si512(
                (const void *)&sk_tilde[i].coeffs[k + 48]));
            __m512i s0 =
                _mm512_inserti64x4(_mm512_castsi256_si512(s0l), s0h, 1);
            __m512i s1 =
                _mm512_inserti64x4(_mm512_castsi256_si512(s1l), s1h, 1);
            _mm512_store_si512((void *)(ei + N + k), s0);
            _mm512_store_si512((void *)(ei + N + k + 32), s1);
            _mm512_store_si512((void *)(ei + k), _mm512_sub_epi16(vz, s0));
            _mm512_store_si512((void *)(ei + k + 32),
                               _mm512_sub_epi16(vz, s1));
            v0 = _mm512_add_epi32(v0, _mm512_madd_epi16(s0, s0));
            v1 = _mm512_add_epi32(v1, _mm512_madd_epi16(s1, s1));
        }
        V += irs_hsum32(_mm512_add_epi32(v0, v1));
        if (j0 < N) {
            const int16_t *w = ei + (N - j0);
            __m512i a0 = vz, a1 = vz;
            for (k = 0; k < N; k += 64) {
                a0 = _mm512_add_epi32(
                    a0, _mm512_madd_epi16(
                            _mm512_load_si512((const void *)(zi + k)),
                            _mm512_loadu_si512((const void *)(w + k))));
                a1 = _mm512_add_epi32(
                    a1,
                    _mm512_madd_epi16(
                        _mm512_load_si512((const void *)(zi + k + 32)),
                        _mm512_loadu_si512((const void *)(w + k + 32))));
            }
            t0 += irs_hsum32(_mm512_add_epi32(a0, a1));
        }
    }
#        else
    const __m256i vz = _mm256_setzero_si256();
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        int16_t *ei = st->ext[i];
        __m256i v0 = vz, v1 = vz;
        for (k = 0; k < N; k += 32) {
            __m256i y0 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256((const __m256i *)&y[i].coeffs[k]),
                    _mm256_loadu_si256(
                        (const __m256i *)&y[i].coeffs[k + 8])),
                0xD8);
            __m256i y1 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&y[i].coeffs[k + 16]),
                    _mm256_loadu_si256(
                        (const __m256i *)&y[i].coeffs[k + 24])),
                0xD8);
            _mm256_store_si256((__m256i *)(zi + k), y0);
            _mm256_store_si256((__m256i *)(zi + k + 16), y1);

            __m256i s0 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k]),
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k + 8])),
                0xD8);
            __m256i s1 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k + 16]),
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k + 24])),
                0xD8);
            _mm256_store_si256((__m256i *)(ei + N + k), s0);
            _mm256_store_si256((__m256i *)(ei + N + k + 16), s1);
            _mm256_store_si256((__m256i *)(ei + k),
                               _mm256_sub_epi16(vz, s0));
            _mm256_store_si256((__m256i *)(ei + k + 16),
                               _mm256_sub_epi16(vz, s1));
            v0 = _mm256_add_epi32(v0, _mm256_madd_epi16(s0, s0));
            v1 = _mm256_add_epi32(v1, _mm256_madd_epi16(s1, s1));
        }
        V += irs_hsum32(_mm256_add_epi32(v0, v1));
        if (j0 < N) {
            const int16_t *w = ei + (N - j0);
            __m256i a0 = vz, a1 = vz;
            for (k = 0; k < N; k += 32) {
                a0 = _mm256_add_epi32(
                    a0, _mm256_madd_epi16(
                            _mm256_load_si256((const __m256i *)(zi + k)),
                            _mm256_loadu_si256((const __m256i *)(w + k))));
                a1 = _mm256_add_epi32(
                    a1,
                    _mm256_madd_epi16(
                        _mm256_load_si256((const __m256i *)(zi + k + 16)),
                        _mm256_loadu_si256(
                            (const __m256i *)(w + k + 16))));
            }
            t0 += irs_hsum32(_mm256_add_epi32(a0, a1));
        }
    }
#        endif
    *V_out = V;
    return t0;
}

/* z16 <- z16 - e * (sk_tilde . X^jp) for e in {-1,+1}, and return
 * t = <z16_new, sk_tilde . X^jn> from the same 2x-unrolled streaming pass
 * (called for transitions s = 0 .. cnt - 2 where jn < N always). */
static int64_t irs_update_dot(irs_state *st, unsigned int jp, int32_t e,
                              unsigned int jn)
{
    int64_t acc = 0;
    unsigned i, k;
#        if defined(__AVX512F__)
    const __mmask32 kneg =
        (__mmask32)ct_barrier_u32(0u - ((uint32_t)e >> 31));
    for (i = 0; i < KVEC; ++i) {
        int16_t *z = st->z[i];
        const int16_t *wp = st->ext[i] + (N - jp);
        const int16_t *wn = st->ext[i] + (N - jn);
        __m512i a0 = _mm512_setzero_si512();
        __m512i a1 = _mm512_setzero_si512();
        for (k = 0; k < N; k += 64) {
            __m512i z0 = _mm512_load_si512((const void *)(z + k));
            __m512i z1 = _mm512_load_si512((const void *)(z + k + 32));
            __m512i wp0 = _mm512_loadu_si512((const void *)(wp + k));
            __m512i wp1 = _mm512_loadu_si512((const void *)(wp + k + 32));
            z0 = _mm512_mask_add_epi16(_mm512_sub_epi16(z0, wp0), kneg, z0,
                                       wp0);
            z1 = _mm512_mask_add_epi16(_mm512_sub_epi16(z1, wp1), kneg, z1,
                                       wp1);
            _mm512_store_si512((void *)(z + k), z0);
            _mm512_store_si512((void *)(z + k + 32), z1);
            a0 = _mm512_add_epi32(
                a0, _mm512_madd_epi16(
                        z0, _mm512_loadu_si512((const void *)(wn + k))));
            a1 = _mm512_add_epi32(
                a1,
                _mm512_madd_epi16(
                    z1, _mm512_loadu_si512((const void *)(wn + k + 32))));
        }
        acc += irs_hsum32(_mm512_add_epi32(a0, a1));
    }
#        else
    const __m256i m = _mm256_set1_epi16(
        (int16_t)ct_barrier_u32(0u - ((uint32_t)e >> 31)));
    for (i = 0; i < KVEC; ++i) {
        int16_t *z = st->z[i];
        const int16_t *wp = st->ext[i] + (N - jp);
        const int16_t *wn = st->ext[i] + (N - jn);
        __m256i a0 = _mm256_setzero_si256();
        __m256i a1 = _mm256_setzero_si256();
        for (k = 0; k < N; k += 32) {
            __m256i z0 = _mm256_add_epi16(
                _mm256_load_si256((const __m256i *)(z + k)), m);
            __m256i z1 = _mm256_add_epi16(
                _mm256_load_si256((const __m256i *)(z + k + 16)), m);
            z0 = _mm256_sub_epi16(
                z0, _mm256_xor_si256(
                        _mm256_loadu_si256((const __m256i *)(wp + k)), m));
            z1 = _mm256_sub_epi16(
                z1, _mm256_xor_si256(
                        _mm256_loadu_si256((const __m256i *)(wp + k + 16)),
                        m));
            _mm256_store_si256((__m256i *)(z + k), z0);
            _mm256_store_si256((__m256i *)(z + k + 16), z1);
            a0 = _mm256_add_epi32(
                a0, _mm256_madd_epi16(z0, _mm256_loadu_si256(
                                              (const __m256i *)(wn + k))));
            a1 = _mm256_add_epi32(
                a1,
                _mm256_madd_epi16(z1, _mm256_loadu_si256((
                                          const __m256i *)(wn + k + 16))));
        }
        acc += irs_hsum32(_mm256_add_epi32(a0, a1));
    }
#        endif
    return acc;
}

/* Fused final transition + output store: compute z_out = st->z - e*wp and
 * widen int16 -> int32 directly into z_out without writing back to st->z.
 */
static void irs_update_store(poly z_out[KVEC], const irs_state *st,
                             unsigned int jp, int32_t e)
{
    unsigned i, k;
#        if defined(__AVX512F__)
    const __mmask32 kneg =
        (__mmask32)ct_barrier_u32(0u - ((uint32_t)e >> 31));
    for (i = 0; i < KVEC; ++i) {
        const int16_t *zi = st->z[i];
        const int16_t *wp = st->ext[i] + (N - jp);
        int32_t *zo = z_out[i].coeffs;
        for (k = 0; k < N; k += 32) {
            __m512i zk = _mm512_load_si512((const void *)(zi + k));
            __m512i wpk = _mm512_loadu_si512((const void *)(wp + k));
            zk = _mm512_mask_add_epi16(_mm512_sub_epi16(zk, wpk), kneg, zk,
                                       wpk);
            _mm512_storeu_si512(
                (void *)(zo + k),
                _mm512_cvtepi16_epi32(_mm512_castsi512_si256(zk)));
            _mm512_storeu_si512(
                (void *)(zo + k + 16),
                _mm512_cvtepi16_epi32(_mm512_extracti64x4_epi64(zk, 1)));
        }
    }
#        else
    const __m256i m = _mm256_set1_epi16(
        (int16_t)ct_barrier_u32(0u - ((uint32_t)e >> 31)));
    for (i = 0; i < KVEC; ++i) {
        const int16_t *zi = st->z[i];
        const int16_t *wp = st->ext[i] + (N - jp);
        int32_t *zo = z_out[i].coeffs;
        for (k = 0; k < N; k += 16) {
            __m256i zk = _mm256_add_epi16(
                _mm256_load_si256((const __m256i *)(zi + k)), m);
            zk = _mm256_sub_epi16(
                zk, _mm256_xor_si256(
                        _mm256_loadu_si256((const __m256i *)(wp + k)), m));
            _mm256_storeu_si256(
                (__m256i *)(zo + k),
                _mm256_cvtepi16_epi32(_mm256_castsi256_si128(zk)));
            _mm256_storeu_si256(
                (__m256i *)(zo + k + 8),
                _mm256_cvtepi16_epi32(_mm256_extracti128_si256(zk, 1)));
        }
    }
#        endif
}
#    else /* N >= 1024: B-way transition blocking */
/*
 * At N >= 1024 (SHUTTLE-512, TAU=115), transitions are grouped into blocks
 * of IRS_BLK (4 on AVX-512, 5 on AVX2).  Because X^j is an isometry of
 * Z[X]/(X^N+1), <sk_tilde . X^jr, sk_tilde . X^jm> = A[jm - jr] depends
 * only on the public difference d = jm - jr.  Each blocked pass over z
 * applies the previous block's IRS_BLK signed updates and computes the
 * next block's IRS_BLK inner products simultaneously, cutting z load/store
 * traffic and store-buffer 4K-aliasing pressure by IRS_BLK times.
 *
 * Constant-time discipline:
 *   - All indices jl[], d, d_list[], max_d, and window offsets N - j
 * derive solely from the PUBLIC challenge c.
 *   - Secret signs e[m] in {-1, +1} are applied branchlessly via
 *     ct_barrier_u32 (vpmullw + vpsubw on AVX-512; XOR-tree on AVX2).
 */
#        if defined(__AVX512F__)
#            define IRS_BLK 4u
_Static_assert(1LL * KVEC * (N / 16) * IRS_Z_MAX * IRS_S_MAX <=
                   2147483647LL,
               "per-lane cross-KVEC dot fits int32 on AVX-512");
#        else
#            define IRS_BLK 5u
#        endif
_Static_assert((long long)IRS_BLK *IRS_S_MAX <= 32767LL,
               "blocked signed update sum fits int16");
_Static_assert(1LL * KVEC * N * IRS_S_MAX * IRS_S_MAX <= 2147483647LL,
               "autocorrelation A[d] fits int32");

/* Fused setup + V = ||sk_tilde||^2 + initial block-0 dots while z[i] and
 * ext[i] are hot in L1d. */
static void irs_load_norm2_dot0(irs_state *st, const poly y[KVEC],
                                const poly sk_tilde[KVEC], int64_t *V_out,
                                const unsigned short *j0,
                                unsigned int len0, int64_t *t0)
{
    unsigned int i, k, m;
    for (m = 0; m < len0; ++m)
        t0[m] = 0;
#        if defined(__AVX512F__)
    const __m512i vz = _mm512_setzero_si512();
    __m512i v0 = vz, v1 = vz;
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        int16_t *ei = st->ext[i];
        const int16_t *w[IRS_BLK];
        __m512i acc[IRS_BLK];
        for (k = 0; k < N; k += 64) {
            __m256i y0l = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k]));
            __m256i y0h = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k + 16]));
            __m256i y1l = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k + 32]));
            __m256i y1h = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&y[i].coeffs[k + 48]));
            _mm512_store_si512(
                (void *)(zi + k),
                _mm512_inserti64x4(_mm512_castsi256_si512(y0l), y0h, 1));
            _mm512_store_si512(
                (void *)(zi + k + 32),
                _mm512_inserti64x4(_mm512_castsi256_si512(y1l), y1h, 1));
            __m256i s0l = _mm512_cvtepi32_epi16(
                _mm512_loadu_si512((const void *)&sk_tilde[i].coeffs[k]));
            __m256i s0h = _mm512_cvtepi32_epi16(_mm512_loadu_si512(
                (const void *)&sk_tilde[i].coeffs[k + 16]));
            __m256i s1l = _mm512_cvtepi32_epi16(_mm512_loadu_si512(
                (const void *)&sk_tilde[i].coeffs[k + 32]));
            __m256i s1h = _mm512_cvtepi32_epi16(_mm512_loadu_si512(
                (const void *)&sk_tilde[i].coeffs[k + 48]));
            __m512i s0 =
                _mm512_inserti64x4(_mm512_castsi256_si512(s0l), s0h, 1);
            __m512i s1 =
                _mm512_inserti64x4(_mm512_castsi256_si512(s1l), s1h, 1);
            _mm512_store_si512((void *)(ei + N + k), s0);
            _mm512_store_si512((void *)(ei + N + k + 32), s1);
            _mm512_store_si512((void *)(ei + k), _mm512_sub_epi16(vz, s0));
            _mm512_store_si512((void *)(ei + k + 32),
                               _mm512_sub_epi16(vz, s1));
            v0 = _mm512_add_epi32(v0, _mm512_madd_epi16(s0, s0));
            v1 = _mm512_add_epi32(v1, _mm512_madd_epi16(s1, s1));
        }
        for (m = 0; m < len0; ++m) {
            w[m] = ei + (N - j0[m]);
            acc[m] = vz;
        }
        for (k = 0; k < N; k += 32) {
            __m512i zv = _mm512_load_si512((const void *)(zi + k));
            for (m = 0; m < len0; ++m)
                acc[m] = _mm512_add_epi32(
                    acc[m],
                    _mm512_madd_epi16(
                        zv, _mm512_loadu_si512((const void *)(w[m] + k))));
        }
        for (m = 0; m < len0; ++m)
            t0[m] += irs_hsum32_i64(acc[m]);
    }
    *V_out = irs_hsum32_i64(v0) + irs_hsum32_i64(v1);
#        else
    const __m256i vz = _mm256_setzero_si256();
    __m256i v0 = vz, v1 = vz;
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        int16_t *ei = st->ext[i];
        const int16_t *w[IRS_BLK];
        __m256i acc[IRS_BLK];
        for (k = 0; k < N; k += 32) {
            __m256i y0 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256((const __m256i *)&y[i].coeffs[k]),
                    _mm256_loadu_si256(
                        (const __m256i *)&y[i].coeffs[k + 8])),
                0xD8);
            __m256i y1 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&y[i].coeffs[k + 16]),
                    _mm256_loadu_si256(
                        (const __m256i *)&y[i].coeffs[k + 24])),
                0xD8);
            _mm256_store_si256((__m256i *)(zi + k), y0);
            _mm256_store_si256((__m256i *)(zi + k + 16), y1);
            __m256i s0 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k]),
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k + 8])),
                0xD8);
            __m256i s1 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k + 16]),
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_tilde[i].coeffs[k + 24])),
                0xD8);
            _mm256_store_si256((__m256i *)(ei + N + k), s0);
            _mm256_store_si256((__m256i *)(ei + N + k + 16), s1);
            _mm256_store_si256((__m256i *)(ei + k),
                               _mm256_sub_epi16(vz, s0));
            _mm256_store_si256((__m256i *)(ei + k + 16),
                               _mm256_sub_epi16(vz, s1));
            v0 = _mm256_add_epi32(v0, _mm256_madd_epi16(s0, s0));
            v1 = _mm256_add_epi32(v1, _mm256_madd_epi16(s1, s1));
        }
        for (m = 0; m < len0; ++m) {
            w[m] = ei + (N - j0[m]);
            acc[m] = vz;
        }
        for (k = 0; k < N; k += 16) {
            __m256i zv = _mm256_load_si256((const __m256i *)(zi + k));
            for (m = 0; m < len0; ++m)
                acc[m] = _mm256_add_epi32(
                    acc[m], _mm256_madd_epi16(
                                zv, _mm256_loadu_si256(
                                        (const __m256i *)(w[m] + k))));
        }
        for (m = 0; m < len0; ++m)
            t0[m] += irs_hsum32_i64(acc[m]);
    }
    *V_out = irs_hsum32_i64(v0) + irs_hsum32_i64(v1);
#        endif
}

/* Compute A[d] = <sk_tilde, sk_tilde . X^d> for a sorted list of public
 * intra-block differences d_list[0..nd-1].  Outer loop over component i
 * keeps each 4 KB st->ext[i] pinned in L1d across all differences. */
static void irs_autocorr_list(int32_t A[N], const irs_state *st,
                              const unsigned short *d_list,
                              unsigned int nd)
{
    unsigned int i, b, k;
    for (b = 0; b < nd; ++b)
        A[d_list[b]] = 0;
#        if defined(__AVX512F__)
    const __m512i vz = _mm512_setzero_si512();
    for (i = 0; i < KVEC; ++i) {
        const int16_t *sk = st->ext[i] + N;
        b = 0;
        for (; b + 8u <= nd; b += 8u) {
            const int16_t *w0 = sk - d_list[b];
            const int16_t *w1 = sk - d_list[b + 1u];
            const int16_t *w2 = sk - d_list[b + 2u];
            const int16_t *w3 = sk - d_list[b + 3u];
            const int16_t *w4 = sk - d_list[b + 4u];
            const int16_t *w5 = sk - d_list[b + 5u];
            const int16_t *w6 = sk - d_list[b + 6u];
            const int16_t *w7 = sk - d_list[b + 7u];
            __m512i a0 = vz, a1 = vz, a2 = vz, a3 = vz;
            __m512i a4 = vz, a5 = vz, a6 = vz, a7 = vz;
            for (k = 0; k < N; k += 32) {
                __m512i sv = _mm512_load_si512((const void *)(sk + k));
                a0 = _mm512_add_epi32(
                    a0,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w0 + k))));
                a1 = _mm512_add_epi32(
                    a1,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w1 + k))));
                a2 = _mm512_add_epi32(
                    a2,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w2 + k))));
                a3 = _mm512_add_epi32(
                    a3,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w3 + k))));
                a4 = _mm512_add_epi32(
                    a4,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w4 + k))));
                a5 = _mm512_add_epi32(
                    a5,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w5 + k))));
                a6 = _mm512_add_epi32(
                    a6,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w6 + k))));
                a7 = _mm512_add_epi32(
                    a7,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w7 + k))));
            }
            A[d_list[b]] += irs_hsum32(a0);
            A[d_list[b + 1u]] += irs_hsum32(a1);
            A[d_list[b + 2u]] += irs_hsum32(a2);
            A[d_list[b + 3u]] += irs_hsum32(a3);
            A[d_list[b + 4u]] += irs_hsum32(a4);
            A[d_list[b + 5u]] += irs_hsum32(a5);
            A[d_list[b + 6u]] += irs_hsum32(a6);
            A[d_list[b + 7u]] += irs_hsum32(a7);
        }
        for (; b + 4u <= nd; b += 4u) {
            const int16_t *w0 = sk - d_list[b];
            const int16_t *w1 = sk - d_list[b + 1u];
            const int16_t *w2 = sk - d_list[b + 2u];
            const int16_t *w3 = sk - d_list[b + 3u];
            __m512i a0 = vz, a1 = vz, a2 = vz, a3 = vz;
            for (k = 0; k < N; k += 32) {
                __m512i sv = _mm512_load_si512((const void *)(sk + k));
                a0 = _mm512_add_epi32(
                    a0,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w0 + k))));
                a1 = _mm512_add_epi32(
                    a1,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w1 + k))));
                a2 = _mm512_add_epi32(
                    a2,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w2 + k))));
                a3 = _mm512_add_epi32(
                    a3,
                    _mm512_madd_epi16(
                        sv, _mm512_loadu_si512((const void *)(w3 + k))));
            }
            A[d_list[b]] += irs_hsum32(a0);
            A[d_list[b + 1u]] += irs_hsum32(a1);
            A[d_list[b + 2u]] += irs_hsum32(a2);
            A[d_list[b + 3u]] += irs_hsum32(a3);
        }
        for (; b < nd; ++b) {
            const int16_t *w0 = sk - d_list[b];
            __m512i a0 = vz, a1 = vz;
            for (k = 0; k < N; k += 64) {
                a0 = _mm512_add_epi32(
                    a0, _mm512_madd_epi16(
                            _mm512_load_si512((const void *)(sk + k)),
                            _mm512_loadu_si512((const void *)(w0 + k))));
                a1 = _mm512_add_epi32(
                    a1,
                    _mm512_madd_epi16(
                        _mm512_load_si512((const void *)(sk + k + 32)),
                        _mm512_loadu_si512((const void *)(w0 + k + 32))));
            }
            A[d_list[b]] += irs_hsum32(_mm512_add_epi32(a0, a1));
        }
    }
#        else
    const __m256i vz = _mm256_setzero_si256();
    for (i = 0; i < KVEC; ++i) {
        const int16_t *sk = st->ext[i] + N;
        b = 0;
        for (; b + 4u <= nd; b += 4u) {
            const int16_t *w0 = sk - d_list[b];
            const int16_t *w1 = sk - d_list[b + 1u];
            const int16_t *w2 = sk - d_list[b + 2u];
            const int16_t *w3 = sk - d_list[b + 3u];
            __m256i a0 = vz, a1 = vz, a2 = vz, a3 = vz;
            for (k = 0; k < N; k += 16) {
                __m256i sv = _mm256_load_si256((const __m256i *)(sk + k));
                a0 = _mm256_add_epi32(
                    a0,
                    _mm256_madd_epi16(sv, _mm256_loadu_si256(
                                              (const __m256i *)(w0 + k))));
                a1 = _mm256_add_epi32(
                    a1,
                    _mm256_madd_epi16(sv, _mm256_loadu_si256(
                                              (const __m256i *)(w1 + k))));
                a2 = _mm256_add_epi32(
                    a2,
                    _mm256_madd_epi16(sv, _mm256_loadu_si256(
                                              (const __m256i *)(w2 + k))));
                a3 = _mm256_add_epi32(
                    a3,
                    _mm256_madd_epi16(sv, _mm256_loadu_si256(
                                              (const __m256i *)(w3 + k))));
            }
            A[d_list[b]] += irs_hsum32(a0);
            A[d_list[b + 1u]] += irs_hsum32(a1);
            A[d_list[b + 2u]] += irs_hsum32(a2);
            A[d_list[b + 3u]] += irs_hsum32(a3);
        }
        for (; b < nd; ++b) {
            const int16_t *w0 = sk - d_list[b];
            __m256i a0 = vz, a1 = vz;
            for (k = 0; k < N; k += 32) {
                a0 = _mm256_add_epi32(
                    a0,
                    _mm256_madd_epi16(
                        _mm256_load_si256((const __m256i *)(sk + k)),
                        _mm256_loadu_si256((const __m256i *)(w0 + k))));
                a1 = _mm256_add_epi32(
                    a1,
                    _mm256_madd_epi16(
                        _mm256_load_si256((const __m256i *)(sk + k + 16)),
                        _mm256_loadu_si256(
                            (const __m256i *)(w0 + k + 16))));
            }
            A[d_list[b]] += irs_hsum32(_mm256_add_epi32(a0, a1));
        }
    }
#        endif
}

/* Full-block fused update + dot kernel:
 *   - AVX-512 (IRS_BLK=4): vpmullw + vpsubw fuses the unaligned wp loads
 *     into memory operands with 8 ALU uops/32 coeffs and cross-KVEC
 *     deferred int64 reduction.
 *   - AVX2 (IRS_BLK=5): balanced XOR-tree avoids port-0/1 multiply
 *     contention with vpmaddwd and divides TAU=115 evenly (23x5, no tail).
 */
static void irs_updot_blk(irs_state *st, const unsigned short jp[IRS_BLK],
                          const int32_t ep[IRS_BLK],
                          const unsigned short jn[IRS_BLK],
                          int64_t t_out[IRS_BLK])
{
    unsigned int i, k;
#        if defined(__AVX512F__)
    const __m512i e0 =
        _mm512_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[0]));
    const __m512i e1 =
        _mm512_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[1]));
    const __m512i e2 =
        _mm512_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[2]));
    const __m512i e3 =
        _mm512_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[3]));
    __m512i a0 = _mm512_setzero_si512();
    __m512i a1 = a0, a2 = a0, a3 = a0;
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        const int16_t *wp0 = st->ext[i] + (N - jp[0]);
        const int16_t *wp1 = st->ext[i] + (N - jp[1]);
        const int16_t *wp2 = st->ext[i] + (N - jp[2]);
        const int16_t *wp3 = st->ext[i] + (N - jp[3]);
        const int16_t *wn0 = st->ext[i] + (N - jn[0]);
        const int16_t *wn1 = st->ext[i] + (N - jn[1]);
        const int16_t *wn2 = st->ext[i] + (N - jn[2]);
        const int16_t *wn3 = st->ext[i] + (N - jn[3]);
        for (k = 0; k < N; k += 32) {
            __m512i d01 = _mm512_add_epi16(
                _mm512_mullo_epi16(
                    e0, _mm512_loadu_si512((const void *)(wp0 + k))),
                _mm512_mullo_epi16(
                    e1, _mm512_loadu_si512((const void *)(wp1 + k))));
            __m512i d23 = _mm512_add_epi16(
                _mm512_mullo_epi16(
                    e2, _mm512_loadu_si512((const void *)(wp2 + k))),
                _mm512_mullo_epi16(
                    e3, _mm512_loadu_si512((const void *)(wp3 + k))));
            __m512i zk =
                _mm512_sub_epi16(_mm512_load_si512((const void *)(zi + k)),
                                 _mm512_add_epi16(d01, d23));
            _mm512_store_si512((void *)(zi + k), zk);
            a0 = _mm512_add_epi32(
                a0, _mm512_madd_epi16(
                        zk, _mm512_loadu_si512((const void *)(wn0 + k))));
            a1 = _mm512_add_epi32(
                a1, _mm512_madd_epi16(
                        zk, _mm512_loadu_si512((const void *)(wn1 + k))));
            a2 = _mm512_add_epi32(
                a2, _mm512_madd_epi16(
                        zk, _mm512_loadu_si512((const void *)(wn2 + k))));
            a3 = _mm512_add_epi32(
                a3, _mm512_madd_epi16(
                        zk, _mm512_loadu_si512((const void *)(wn3 + k))));
        }
    }
    t_out[0] = irs_hsum32_i64(a0);
    t_out[1] = irs_hsum32_i64(a1);
    t_out[2] = irs_hsum32_i64(a2);
    t_out[3] = irs_hsum32_i64(a3);
#        else
    int16_t m0 = (int16_t)ct_barrier_u32(0u - ((uint32_t)ep[0] >> 31));
    int16_t m1 = (int16_t)ct_barrier_u32(0u - ((uint32_t)ep[1] >> 31));
    int16_t m2 = (int16_t)ct_barrier_u32(0u - ((uint32_t)ep[2] >> 31));
    int16_t m3 = (int16_t)ct_barrier_u32(0u - ((uint32_t)ep[3] >> 31));
    int16_t m4 = (int16_t)ct_barrier_u32(0u - ((uint32_t)ep[4] >> 31));
    const __m256i mv0 = _mm256_set1_epi16(m0);
    const __m256i mv1 = _mm256_set1_epi16(m1);
    const __m256i mv2 = _mm256_set1_epi16(m2);
    const __m256i mv3 = _mm256_set1_epi16(m3);
    const __m256i mv4 = _mm256_set1_epi16(m4);
    const __m256i vms =
        _mm256_set1_epi16((int16_t)(m0 + m1 + m2 + m3 + m4));
    int64_t s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        const int16_t *wp0 = st->ext[i] + (N - jp[0]);
        const int16_t *wp1 = st->ext[i] + (N - jp[1]);
        const int16_t *wp2 = st->ext[i] + (N - jp[2]);
        const int16_t *wp3 = st->ext[i] + (N - jp[3]);
        const int16_t *wp4 = st->ext[i] + (N - jp[4]);
        const int16_t *wn0 = st->ext[i] + (N - jn[0]);
        const int16_t *wn1 = st->ext[i] + (N - jn[1]);
        const int16_t *wn2 = st->ext[i] + (N - jn[2]);
        const int16_t *wn3 = st->ext[i] + (N - jn[3]);
        const int16_t *wn4 = st->ext[i] + (N - jn[4]);
        __m256i a0 = _mm256_setzero_si256();
        __m256i a1 = a0, a2 = a0, a3 = a0, a4 = a0;
        for (k = 0; k < N; k += 16) {
            __m256i d01 = _mm256_add_epi16(
                _mm256_xor_si256(
                    _mm256_loadu_si256((const __m256i *)(wp0 + k)), mv0),
                _mm256_xor_si256(
                    _mm256_loadu_si256((const __m256i *)(wp1 + k)), mv1));
            __m256i d23 = _mm256_add_epi16(
                _mm256_xor_si256(
                    _mm256_loadu_si256((const __m256i *)(wp2 + k)), mv2),
                _mm256_xor_si256(
                    _mm256_loadu_si256((const __m256i *)(wp3 + k)), mv3));
            __m256i d = _mm256_add_epi16(
                _mm256_add_epi16(d01, d23),
                _mm256_xor_si256(
                    _mm256_loadu_si256((const __m256i *)(wp4 + k)), mv4));
            __m256i zk = _mm256_sub_epi16(
                _mm256_add_epi16(
                    _mm256_load_si256((const __m256i *)(zi + k)), vms),
                d);
            _mm256_store_si256((__m256i *)(zi + k), zk);
            a0 = _mm256_add_epi32(
                a0,
                _mm256_madd_epi16(
                    zk, _mm256_loadu_si256((const __m256i *)(wn0 + k))));
            a1 = _mm256_add_epi32(
                a1,
                _mm256_madd_epi16(
                    zk, _mm256_loadu_si256((const __m256i *)(wn1 + k))));
            a2 = _mm256_add_epi32(
                a2,
                _mm256_madd_epi16(
                    zk, _mm256_loadu_si256((const __m256i *)(wn2 + k))));
            a3 = _mm256_add_epi32(
                a3,
                _mm256_madd_epi16(
                    zk, _mm256_loadu_si256((const __m256i *)(wn3 + k))));
            a4 = _mm256_add_epi32(
                a4,
                _mm256_madd_epi16(
                    zk, _mm256_loadu_si256((const __m256i *)(wn4 + k))));
        }
        s0 += irs_hsum32_i64(a0);
        s1 += irs_hsum32_i64(a1);
        s2 += irs_hsum32_i64(a2);
        s3 += irs_hsum32_i64(a3);
        s4 += irs_hsum32_i64(a4);
    }
    t_out[0] = s0;
    t_out[1] = s1;
    t_out[2] = s2;
    t_out[3] = s3;
    t_out[4] = s4;
#        endif
}

/* Tail-block fused update (plen in 1..IRS_BLK) + dot (clen
 * in 1..IRS_BLK-1).
 */
static void irs_updot_tail(irs_state *st, const unsigned short *jp,
                           const int32_t *ep, unsigned int plen,
                           const unsigned short *jn, unsigned int clen,
                           int64_t *t_out)
{
    unsigned int i, k, m;
    for (m = 0; m < clen; ++m)
        t_out[m] = 0;
#        if defined(__AVX512F__)
    __m512i ev[IRS_BLK];
    for (m = 0; m < plen; ++m)
        ev[m] =
            _mm512_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[m]));
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        const int16_t *wp[IRS_BLK], *wn[IRS_BLK];
        __m512i acc[IRS_BLK];
        for (m = 0; m < plen; ++m)
            wp[m] = st->ext[i] + (N - jp[m]);
        for (m = 0; m < clen; ++m) {
            wn[m] = st->ext[i] + (N - jn[m]);
            acc[m] = _mm512_setzero_si512();
        }
        for (k = 0; k < N; k += 32) {
            __m512i d = _mm512_mullo_epi16(
                ev[0], _mm512_loadu_si512((const void *)(wp[0] + k)));
            for (m = 1; m < plen; ++m)
                d = _mm512_add_epi16(
                    d, _mm512_mullo_epi16(
                           ev[m],
                           _mm512_loadu_si512((const void *)(wp[m] + k))));
            __m512i zk = _mm512_sub_epi16(
                _mm512_load_si512((const void *)(zi + k)), d);
            _mm512_store_si512((void *)(zi + k), zk);
            for (m = 0; m < clen; ++m)
                acc[m] = _mm512_add_epi32(
                    acc[m],
                    _mm512_madd_epi16(zk, _mm512_loadu_si512(
                                              (const void *)(wn[m] + k))));
        }
        for (m = 0; m < clen; ++m)
            t_out[m] += irs_hsum32_i64(acc[m]);
    }
#        else
    int32_t msum = 0;
    __m256i mv[IRS_BLK];
    for (m = 0; m < plen; ++m) {
        int16_t mm = (int16_t)ct_barrier_u32(0u - ((uint32_t)ep[m] >> 31));
        msum += mm;
        mv[m] = _mm256_set1_epi16(mm);
    }
    const __m256i vms = _mm256_set1_epi16((int16_t)msum);
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->z[i];
        const int16_t *wp[IRS_BLK], *wn[IRS_BLK];
        __m256i acc[IRS_BLK];
        for (m = 0; m < plen; ++m)
            wp[m] = st->ext[i] + (N - jp[m]);
        for (m = 0; m < clen; ++m) {
            wn[m] = st->ext[i] + (N - jn[m]);
            acc[m] = _mm256_setzero_si256();
        }
        for (k = 0; k < N; k += 16) {
            __m256i d = _mm256_xor_si256(
                _mm256_loadu_si256((const __m256i *)(wp[0] + k)), mv[0]);
            for (m = 1; m < plen; ++m)
                d = _mm256_add_epi16(
                    d, _mm256_xor_si256(_mm256_loadu_si256(
                                            (const __m256i *)(wp[m] + k)),
                                        mv[m]));
            __m256i zk = _mm256_sub_epi16(
                _mm256_add_epi16(
                    _mm256_load_si256((const __m256i *)(zi + k)), vms),
                d);
            _mm256_store_si256((__m256i *)(zi + k), zk);
            for (m = 0; m < clen; ++m)
                acc[m] = _mm256_add_epi32(
                    acc[m], _mm256_madd_epi16(
                                zk, _mm256_loadu_si256(
                                        (const __m256i *)(wn[m] + k))));
        }
        for (m = 0; m < clen; ++m)
            t_out[m] += irs_hsum32_i64(acc[m]);
    }
#        endif
}

/* Fused final block update + int16 -> int32 widen store directly into
 * z_out.
 */
static void irs_update_store_blk(poly z_out[KVEC], const irs_state *st,
                                 const unsigned short *jp,
                                 const int32_t *ep, unsigned int plen)
{
    unsigned int i, k, m;
#        if defined(__AVX512F__)
    __m512i ev[IRS_BLK];
    for (m = 0; m < plen; ++m)
        ev[m] =
            _mm512_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[m]));
    for (i = 0; i < KVEC; ++i) {
        const int16_t *zi = st->z[i];
        const int16_t *wp[IRS_BLK];
        int32_t *zo = z_out[i].coeffs;
        for (m = 0; m < plen; ++m)
            wp[m] = st->ext[i] + (N - jp[m]);
        for (k = 0; k < N; k += 32) {
            __m512i d = _mm512_mullo_epi16(
                ev[0], _mm512_loadu_si512((const void *)(wp[0] + k)));
            for (m = 1; m < plen; ++m)
                d = _mm512_add_epi16(
                    d, _mm512_mullo_epi16(
                           ev[m],
                           _mm512_loadu_si512((const void *)(wp[m] + k))));
            __m512i zk = _mm512_sub_epi16(
                _mm512_load_si512((const void *)(zi + k)), d);
            _mm512_storeu_si512(
                (void *)(zo + k),
                _mm512_cvtepi16_epi32(_mm512_castsi512_si256(zk)));
            _mm512_storeu_si512(
                (void *)(zo + k + 16),
                _mm512_cvtepi16_epi32(_mm512_extracti64x4_epi64(zk, 1)));
        }
    }
#        else
    int32_t msum = 0;
    __m256i mv[IRS_BLK];
    for (m = 0; m < plen; ++m) {
        int16_t mm = (int16_t)ct_barrier_u32(0u - ((uint32_t)ep[m] >> 31));
        msum += mm;
        mv[m] = _mm256_set1_epi16(mm);
    }
    const __m256i vms = _mm256_set1_epi16((int16_t)msum);
    for (i = 0; i < KVEC; ++i) {
        const int16_t *zi = st->z[i];
        const int16_t *wp[IRS_BLK];
        int32_t *zo = z_out[i].coeffs;
        for (m = 0; m < plen; ++m)
            wp[m] = st->ext[i] + (N - jp[m]);
        for (k = 0; k < N; k += 16) {
            __m256i d = _mm256_xor_si256(
                _mm256_loadu_si256((const __m256i *)(wp[0] + k)), mv[0]);
            for (m = 1; m < plen; ++m)
                d = _mm256_add_epi16(
                    d, _mm256_xor_si256(_mm256_loadu_si256(
                                            (const __m256i *)(wp[m] + k)),
                                        mv[m]));
            __m256i zk = _mm256_sub_epi16(
                _mm256_add_epi16(
                    _mm256_load_si256((const __m256i *)(zi + k)), vms),
                d);
            _mm256_storeu_si256(
                (__m256i *)(zo + k),
                _mm256_cvtepi16_epi32(_mm256_castsi256_si128(zk)));
            _mm256_storeu_si256(
                (__m256i *)(zo + k + 8),
                _mm256_cvtepi16_epi32(_mm256_extracti128_si256(zk, 1)));
        }
    }
#        endif
}
#    endif /* N < 1024 / N >= 1024 */
#else      /* scalar kernels, identical to ref */
/*
 * V = <sk_tilde, sk_tilde> = sum over KVEC polys, n coeffs each.  sk_tilde
 * = StretchS(sk) is norm-bounded (||sk_tilde|| <= B_k ~ 296, so V ~ 88000
 * < 2^17); the int64 accumulation cannot overflow.  Computed ONCE per
 * RejectSample and reused for every shift (isometry).
 */
static int64_t sk_tilde_norm2(const poly sk_tilde[KVEC])
{
    int64_t acc = 0;
    unsigned i, k;
    for (i = 0; i < KVEC; ++i)
        for (k = 0; k < N; ++k) {
            int64_t c = (int64_t)sk_tilde[i].coeffs[k];
            acc += c * c;
        }
    return acc;
}
/* ===================================================================== *
 *  Transition kernels on a working copy of z                            *
 * ===================================================================== *
 *
 * The state holds z and, per component i, the window table
 *   ext[i][k] = -sk_tilde[i][k],  ext[i][N+k] = sk_tilde[i][k]  (k < N).
 * In R = Z[X]/(X^n+1) the k-th coefficient of sk_tilde . X^j is
 * sk_tilde[k-j] for k >= j and -sk_tilde[n+k-j] for k < j; both equal
 * ext[i][N-j+k], so sk_tilde . X^j is the contiguous window
 * ext[i] + (N - j) and no rotation is ever formed.  j is public (a
 * challenge index), so the window offsets leak nothing.  The update of one
 * transition and the inner product of the next one share a single pass
 * over z.  Each component sum of an inner product fits int32 (see the
 * value ranges above); the components are summed in int64.
 */
typedef struct {
    int32_t z[KVEC][N];
    int32_t ext[KVEC][2 * N];
} irs_state;

/* Load z = y and the window tables of sk_tilde. */
static void irs_state_load(irs_state *st, const poly y[KVEC],
                           const poly sk_tilde[KVEC])
{
    unsigned i, k;
    for (i = 0; i < KVEC; ++i)
        for (k = 0; k < N; ++k) {
            st->z[i][k] = y[i].coeffs[k];
            st->ext[i][k] = -sk_tilde[i].coeffs[k];
            st->ext[i][N + k] = sk_tilde[i].coeffs[k];
        }
}

/* Write the working z back to the output polynomials. */
static void irs_state_store(poly z[KVEC], const irs_state *st)
{
    unsigned i, k;
    for (i = 0; i < KVEC; ++i)
        for (k = 0; k < N; ++k)
            z[i].coeffs[k] = st->z[i][k];
}

/* t = <z, sk_tilde . X^j>. */
static int64_t irs_dot(const irs_state *st, unsigned int j)
{
    int64_t acc = 0;
    unsigned i, k;
    for (i = 0; i < KVEC; ++i) {
        const int32_t *z = st->z[i];
        const int32_t *w = st->ext[i] + (N - j);
        int32_t sum = 0;
        for (k = 0; k < N; ++k)
            sum += z[k] * w[k];
        acc += sum;
    }
    return acc;
}

/* z <- z - e * (sk_tilde . X^jp) for e in {-1,+1}; if jn < N, also return
 * t = <z_new, sk_tilde . X^jn> from the same pass (jn == N skips the inner
 * product and returns 0). */
static int64_t irs_update_dot(irs_state *st, unsigned int jp, int32_t e,
                              unsigned int jn)
{
    int64_t acc = 0;
    unsigned i, k;
    for (i = 0; i < KVEC; ++i) {
        int32_t *z = st->z[i];
        const int32_t *wp = st->ext[i] + (N - jp);
        /* jn is public: the branch leaks nothing. */
        if (jn < N) {
            const int32_t *wn = st->ext[i] + (N - jn);
            int32_t sum = 0;
            for (k = 0; k < N; ++k) {
                z[k] -= e * wp[k];
                sum += z[k] * wn[k];
            }
            acc += sum;
        } else {
            for (k = 0; k < N; ++k)
                z[k] -= e * wp[k];
        }
    }
    return acc;
}
#endif     /* SHUTTLE_IRS_SIMD */

/* ===================================================================== *
 *  The u fixed-point form                                                *
 * ===================================================================== */

/*
 * u_q44 = (2 r^2 ln2) * log2(U) at the pinned scale Q44, in __int128.
 * log2(U) = frac_q62/2^62 - a (the unfolded SamplerU pair).  Computed as:
 *   u_frac = round(R2LN2_QF * frac_q62 / 2^62) = (R2LN2_QF*frac + 2^61) >>
 * 62 u_a    = a * R2LN2_QF u      = u_frac - u_a frac_q62 is in [0, 2^62)
 * (nonnegative log2(b)), so R2LN2_QF*frac fits an unsigned __int128 (<
 * 2^126).  The result is a signed Q44 value.
 */
static __int128 sampler_u_to_u_q44(sampler_u_res ell)
{
    unsigned __int128 prod = (unsigned __int128)R2LN2_QF *
                             (unsigned __int128)(uint64_t)ell.frac_q62;
    /* round-to-nearest >> 62 (unbiased), then to signed Q44. */
    unsigned __int128 u_frac = (prod + ((unsigned __int128)1 << 61)) >> 62;
    __int128 u_a = (__int128)ell.a * (__int128)R2LN2_QF;
    return (__int128)u_frac - u_a;
}

/*
 * Convert u (Q44, __int128) to u_ceil = ceil(u / 2^44) in int64_t.
 * For any integer boundary B, (B * 2^44 < u) <=> (B < u_ceil) and
 * (u <= B * 2^44) <=> (u_ceil <= B), so the 15-pair boundary test runs
 * directly in int64_t without __int128 scaling or comparisons.
 * Uses an unsigned biased shift so negative values never trigger
 * signed-shift UB.
 */
static inline int64_t u_q44_to_ceil(__int128 u)
{
    unsigned __int128 biased =
        (unsigned __int128)(u + (((__int128)1 << R2LN2_QSHIFT) - 1) +
                            ((__int128)1 << (R2LN2_QSHIFT + 60)));
    return (int64_t)((biased >> R2LN2_QSHIFT) -
                     ((unsigned __int128)1 << 60));
}

/* ===================================================================== *
 *  Batched SIMD SamplerU + ApproxLog -> u_ceil pre-pass                 *
 * ===================================================================== *
 *
 * All cnt (== TAU) 18-byte coin blocks are already present in coins[] and
 * independent of each other and of the sequential inner products t.  We
 * batch their decode (CLZ80 + mantissa57 + degree-13 ApproxLog + Q44
 * multiply + ceil/2^44) ahead of the transition loop.
 *
 * Constant-time:
 *   - 4-segment table fetch uses register permutes (vpermq on AVX-512,
 *     vpermd on AVX2) over compile-time public table constants -- zero
 *     gathers, zero secret-indexed loads, zero branches.
 *   - Signed x unsigned 64x64 rounded-high-half multiply uses four
 *     vpmuludq products + exact shift/add + masked sign correction,
 *     bit-identical to scalar shuttle_log_mulhi.
 */
#if defined(SHUTTLE_IRS_SIMD)
/* Transposed copy of kShuttleLogPoly[4][14] so each degree k loads all 4
 * segment coefficients in one aligned 32-byte vector load (public table,
 * no gather). */
static const int64_t irs_log_col[SHUTTLE_LOG_POLY_DEGREE + 1]
                                [SHUTTLE_LOG_POLY_SEGMENTS]
    __attribute__((aligned(32))) = {
        {kShuttleLogPoly[0][0], kShuttleLogPoly[1][0],
         kShuttleLogPoly[2][0], kShuttleLogPoly[3][0]},
        {kShuttleLogPoly[0][1], kShuttleLogPoly[1][1],
         kShuttleLogPoly[2][1], kShuttleLogPoly[3][1]},
        {kShuttleLogPoly[0][2], kShuttleLogPoly[1][2],
         kShuttleLogPoly[2][2], kShuttleLogPoly[3][2]},
        {kShuttleLogPoly[0][3], kShuttleLogPoly[1][3],
         kShuttleLogPoly[2][3], kShuttleLogPoly[3][3]},
        {kShuttleLogPoly[0][4], kShuttleLogPoly[1][4],
         kShuttleLogPoly[2][4], kShuttleLogPoly[3][4]},
        {kShuttleLogPoly[0][5], kShuttleLogPoly[1][5],
         kShuttleLogPoly[2][5], kShuttleLogPoly[3][5]},
        {kShuttleLogPoly[0][6], kShuttleLogPoly[1][6],
         kShuttleLogPoly[2][6], kShuttleLogPoly[3][6]},
        {kShuttleLogPoly[0][7], kShuttleLogPoly[1][7],
         kShuttleLogPoly[2][7], kShuttleLogPoly[3][7]},
        {kShuttleLogPoly[0][8], kShuttleLogPoly[1][8],
         kShuttleLogPoly[2][8], kShuttleLogPoly[3][8]},
        {kShuttleLogPoly[0][9], kShuttleLogPoly[1][9],
         kShuttleLogPoly[2][9], kShuttleLogPoly[3][9]},
        {kShuttleLogPoly[0][10], kShuttleLogPoly[1][10],
         kShuttleLogPoly[2][10], kShuttleLogPoly[3][10]},
        {kShuttleLogPoly[0][11], kShuttleLogPoly[1][11],
         kShuttleLogPoly[2][11], kShuttleLogPoly[3][11]},
        {kShuttleLogPoly[0][12], kShuttleLogPoly[1][12],
         kShuttleLogPoly[2][12], kShuttleLogPoly[3][12]},
        {kShuttleLogPoly[0][13], kShuttleLogPoly[1][13],
         kShuttleLogPoly[2][13], kShuttleLogPoly[3][13]},
};

static inline uint64_t irs_be64(const uint8_t buf[8])
{
    uint64_t v;
    memcpy(&v, buf, 8);
    return __builtin_bswap64(v);
}

static inline void irs_unpack_coin(const uint8_t p[IRS_BLOCK_BYTES],
                                   uint32_t *a_out, uint32_t *sel_out,
                                   uint64_t *xq_out)
{
    uint64_t hi = irs_be64(p);
    uint32_t lo = ((uint32_t)p[8] << 8) | (uint32_t)p[9];
    uint32_t hnz = (uint32_t)(((hi | (~hi + 1)) >> 63) & 1u);
    uint32_t lnz = ((lo | (0u - lo)) >> 31) & 1u;
    uint32_t hmask = ct_barrier_u32(0u - hnz);
    uint32_t lmask = ct_barrier_u32(0u - lnz);
    unsigned int clz_hi = (unsigned int)__builtin_clzll(hi | 1u);
    unsigned int clz_lo16 = (unsigned int)__builtin_clz((lo << 16) | 1u);
    unsigned int clz = (clz_hi & hmask) |
                       ((64u + clz_lo16) & (~hmask & lmask)) |
                       (80u & (~hmask & ~lmask));
    uint64_t mb = irs_be64(p + 10);

    *a_out = (uint32_t)(clz + 1u);
    *sel_out = (uint32_t)(mb >> 62);
    *xq_out = (mb << 2) & ~UINT64_C(0x1FF);
}

#    if defined(__AVX512F__)
/* Exact bit-for-bit 8-way vector mirror of shuttle_log_mulhi(a, x):
 * floor((a * x + 2^63) / 2^64) for signed int64 a and unsigned uint64 x.
 */
static inline __m512i irs_log_mulhi_x8(__m512i a, __m512i x, __m512i x_hi,
                                       __m512i mask32, __m512i vround,
                                       __m512i vzero)
{
    __m512i a_hi = _mm512_srli_epi64(a, 32);
    __m512i p0 = _mm512_mul_epu32(a, x);
    __m512i p1 = _mm512_mul_epu32(a, x_hi);
    __m512i p2 = _mm512_mul_epu32(a_hi, x);
    __m512i p3 = _mm512_mul_epu32(a_hi, x_hi);
    __mmask8 neg = _mm512_cmplt_epi64_mask(a, vzero);

    __m512i mid = _mm512_add_epi64(
        _mm512_add_epi64(_mm512_srli_epi64(p0, 32),
                         _mm512_and_si512(p1, mask32)),
        _mm512_add_epi64(_mm512_and_si512(p2, mask32), vround));
    __m512i hi =
        _mm512_add_epi64(_mm512_add_epi64(p3, _mm512_srli_epi64(p1, 32)),
                         _mm512_add_epi64(_mm512_srli_epi64(p2, 32),
                                          _mm512_srli_epi64(mid, 32)));
    return _mm512_mask_sub_epi64(hi, neg, hi, x);
}

static void irs_decode_u_ceil_batch(int64_t *u_ceil, const uint8_t *coins,
                                    unsigned int cnt)
{
    const __m512i mask32 = _mm512_set1_epi64((long long)0xFFFFFFFFULL);
    const __m512i vround = _mm512_set1_epi64((long long)0x80000000ULL);
    const __m512i vzero = _mm512_setzero_si512();
    struct {
        uint64_t sel[16];
        uint64_t xq[16];
        int64_t frac[16];
        uint32_t a[16];
    } __attribute__((aligned(64))) tmp;
    unsigned int base;

    for (base = 0; base < cnt; base += 16) {
        unsigned int take = (cnt - base >= 16u) ? 16u : (cnt - base);
        unsigned int i;
        __m512i idx0, idx1, x0, x1, x0_hi, x1_hi, acc0, acc1, col;
        int k;

        for (i = 0; i < take; ++i) {
            uint32_t s32;
            irs_unpack_coin(coins + (size_t)(base + i) * IRS_BLOCK_BYTES,
                            &tmp.a[i], &s32, &tmp.xq[i]);
            tmp.sel[i] = s32;
        }
        for (; i < 16u; ++i) {
            tmp.a[i] = 1u;
            tmp.sel[i] = 0u;
            tmp.xq[i] = 0u;
        }

        idx0 = _mm512_load_si512((const void *)&tmp.sel[0]);
        idx1 = _mm512_load_si512((const void *)&tmp.sel[8]);
        x0 = _mm512_load_si512((const void *)&tmp.xq[0]);
        x1 = _mm512_load_si512((const void *)&tmp.xq[8]);
        x0_hi = _mm512_srli_epi64(x0, 32);
        x1_hi = _mm512_srli_epi64(x1, 32);

        col = _mm512_castsi256_si512(_mm256_load_si256(
            (const __m256i *)irs_log_col[SHUTTLE_LOG_POLY_DEGREE]));
        acc0 = _mm512_permutexvar_epi64(idx0, col);
        acc1 = _mm512_permutexvar_epi64(idx1, col);

        for (k = SHUTTLE_LOG_POLY_DEGREE - 1; k >= 0; --k) {
            col = _mm512_castsi256_si512(
                _mm256_load_si256((const __m256i *)irs_log_col[k]));
            acc0 = _mm512_add_epi64(
                _mm512_permutexvar_epi64(idx0, col),
                irs_log_mulhi_x8(acc0, x0, x0_hi, mask32, vround, vzero));
            acc1 = _mm512_add_epi64(
                _mm512_permutexvar_epi64(idx1, col),
                irs_log_mulhi_x8(acc1, x1, x1_hi, mask32, vround, vzero));
        }

        _mm512_store_si512((void *)&tmp.frac[0], acc0);
        _mm512_store_si512((void *)&tmp.frac[8], acc1);

        for (i = 0; i < take; ++i) {
            sampler_u_res ell;
            ell.frac_q62 = tmp.frac[i];
            ell.a = tmp.a[i];
            u_ceil[base + i] = u_q44_to_ceil(sampler_u_to_u_q44(ell));
        }
    }

    shuttle_zeroize(&tmp, sizeof(tmp));
}
#    else
/* Exact bit-for-bit 4-way vector mirror of shuttle_log_mulhi(a, x) for
 * AVX2. */
static inline __m256i irs_log_mulhi_x4(__m256i a, __m256i x, __m256i x_hi,
                                       __m256i mask32, __m256i vround,
                                       __m256i vzero)
{
    __m256i a_hi = _mm256_srli_epi64(a, 32);
    __m256i p0 = _mm256_mul_epu32(a, x);
    __m256i p1 = _mm256_mul_epu32(a, x_hi);
    __m256i p2 = _mm256_mul_epu32(a_hi, x);
    __m256i p3 = _mm256_mul_epu32(a_hi, x_hi);
    __m256i neg = _mm256_cmpgt_epi64(vzero, a);

    __m256i mid = _mm256_add_epi64(
        _mm256_add_epi64(_mm256_srli_epi64(p0, 32),
                         _mm256_and_si256(p1, mask32)),
        _mm256_add_epi64(_mm256_and_si256(p2, mask32), vround));
    __m256i hi =
        _mm256_add_epi64(_mm256_add_epi64(p3, _mm256_srli_epi64(p1, 32)),
                         _mm256_add_epi64(_mm256_srli_epi64(p2, 32),
                                          _mm256_srli_epi64(mid, 32)));
    return _mm256_sub_epi64(hi, _mm256_and_si256(neg, x));
}

static void irs_decode_u_ceil_batch(int64_t *u_ceil, const uint8_t *coins,
                                    unsigned int cnt)
{
    const __m256i mask32 = _mm256_set1_epi64x((long long)0xFFFFFFFFULL);
    const __m256i vround = _mm256_set1_epi64x((long long)0x80000000ULL);
    const __m256i vzero = _mm256_setzero_si256();
    struct {
        uint32_t idx[16];
        uint64_t xq[8];
        int64_t frac[8];
        uint32_t a[8];
    } __attribute__((aligned(32))) tmp;
    unsigned int base;

    for (base = 0; base < cnt; base += 8) {
        unsigned int take = (cnt - base >= 8u) ? 8u : (cnt - base);
        unsigned int i;
        __m256i idx0, idx1, x0, x1, x0_hi, x1_hi, acc0, acc1, col;
        int k;

        for (i = 0; i < take; ++i) {
            uint32_t s32;
            irs_unpack_coin(coins + (size_t)(base + i) * IRS_BLOCK_BYTES,
                            &tmp.a[i], &s32, &tmp.xq[i]);
            tmp.idx[2u * i] = 2u * s32;
            tmp.idx[2u * i + 1u] = 2u * s32 + 1u;
        }
        for (; i < 8u; ++i) {
            tmp.a[i] = 1u;
            tmp.idx[2u * i] = 0u;
            tmp.idx[2u * i + 1u] = 1u;
            tmp.xq[i] = 0u;
        }

        idx0 = _mm256_load_si256((const __m256i *)&tmp.idx[0]);
        idx1 = _mm256_load_si256((const __m256i *)&tmp.idx[8]);
        x0 = _mm256_load_si256((const __m256i *)&tmp.xq[0]);
        x1 = _mm256_load_si256((const __m256i *)&tmp.xq[4]);
        x0_hi = _mm256_srli_epi64(x0, 32);
        x1_hi = _mm256_srli_epi64(x1, 32);

        col = _mm256_load_si256(
            (const __m256i *)irs_log_col[SHUTTLE_LOG_POLY_DEGREE]);
        acc0 = _mm256_permutevar8x32_epi32(col, idx0);
        acc1 = _mm256_permutevar8x32_epi32(col, idx1);

        for (k = SHUTTLE_LOG_POLY_DEGREE - 1; k >= 0; --k) {
            col = _mm256_load_si256((const __m256i *)irs_log_col[k]);
            acc0 = _mm256_add_epi64(
                _mm256_permutevar8x32_epi32(col, idx0),
                irs_log_mulhi_x4(acc0, x0, x0_hi, mask32, vround, vzero));
            acc1 = _mm256_add_epi64(
                _mm256_permutevar8x32_epi32(col, idx1),
                irs_log_mulhi_x4(acc1, x1, x1_hi, mask32, vround, vzero));
        }

        _mm256_store_si256((__m256i *)&tmp.frac[0], acc0);
        _mm256_store_si256((__m256i *)&tmp.frac[4], acc1);

        for (i = 0; i < take; ++i) {
            sampler_u_res ell;
            ell.frac_q62 = tmp.frac[i];
            ell.a = tmp.a[i];
            u_ceil[base + i] = u_q44_to_ceil(sampler_u_to_u_q44(ell));
        }
    }

    shuttle_zeroize(&tmp, sizeof(tmp));
}
#    endif
#endif /* SHUTTLE_IRS_SIMD */

/* ===================================================================== *
 *  One R transition (Algorithm alg:Ryv)                                 *
 * ===================================================================== */

#if defined(SHUTTLE_IRS_SIMD)
/*
 * Precomputed -m^2 * V vectors for the 15 boundary pairs (m = 0..29).
 * V = ||sk_tilde||^2 is invariant across all TAU transitions, so these
 * vectors are built once per reject_sample call.
 */
#    if defined(__AVX512F__)
typedef struct {
    __m512i vsq_hi0, vsq_hi1;
    __m512i vsq_lo0, vsq_lo1;
} irs_bdry_ctx;

static inline void irs_bdry_init(irs_bdry_ctx *ctx, int64_t V)
{
    const int64_t nv = -V;
    const __m512i vnv = _mm512_set1_epi64(nv);
    const __m512i sq_hi0 =
        _mm512_set_epi64(196, 144, 100, 64, 36, 16, 4, 0);
    const __m512i sq_hi1 =
        _mm512_set_epi64(0, 784, 676, 576, 484, 400, 324, 256);
    const __m512i sq_lo0 =
        _mm512_set_epi64(225, 169, 121, 81, 49, 25, 9, 1);
    const __m512i sq_lo1 =
        _mm512_set_epi64(0, 841, 729, 625, 529, 441, 361, 289);
    ctx->vsq_hi0 = _mm512_mullo_epi64(vnv, sq_hi0);
    ctx->vsq_hi1 = _mm512_mullo_epi64(vnv, sq_hi1);
    ctx->vsq_lo0 = _mm512_mullo_epi64(vnv, sq_lo0);
    ctx->vsq_lo1 = _mm512_mullo_epi64(vnv, sq_lo1);
}

static inline int32_t R_decide_u_ceil(int64_t t, const irs_bdry_ctx *ctx,
                                      int64_t u_ceil)
{
    int64_t flagmask, t2, t4, t8, t12, t16, t32;
    __m256i q0, q1;
    __m512i h0_t, h1_t, vt2, vu, hi0, lo0, hi1, lo1;
    __mmask8 m0, m1;
    uint32_t any, hit;
    int64_t flag64;

    flagmask = (t - 1) >> 63;
    t = (t ^ flagmask) - flagmask;

    t2 = -(t + t);
    t4 = t2 + t2;
    t8 = t4 + t4;
    t12 = t8 + t4;
    t16 = t8 + t8;
    t32 = t16 + t16;

    q0 = _mm256_set_epi64x(t12, t8, t4, 0);
    q1 = _mm256_add_epi64(q0, _mm256_set1_epi64x(t16));
    h0_t = _mm512_inserti64x4(_mm512_castsi256_si512(q0), q1, 1);
    h1_t = _mm512_add_epi64(h0_t, _mm512_set1_epi64(t32));
    vt2 = _mm512_set1_epi64(t2);
    vu = _mm512_set1_epi64(u_ceil);

    hi0 = _mm512_add_epi64(h0_t, ctx->vsq_hi0);
    lo0 = _mm512_add_epi64(_mm512_add_epi64(h0_t, vt2), ctx->vsq_lo0);
    hi1 = _mm512_add_epi64(h1_t, ctx->vsq_hi1);
    lo1 = _mm512_add_epi64(_mm512_add_epi64(h1_t, vt2), ctx->vsq_lo1);

    m0 = _mm512_cmplt_epi64_mask(lo0, vu) &
         _mm512_cmple_epi64_mask(vu, hi0);
    m1 = _mm512_cmplt_epi64_mask(lo1, vu) &
         _mm512_cmple_epi64_mask(vu, hi1) & (__mmask8)0x7Fu;
    any = (uint32_t)(m0 | m1);
    /* ct: no branch */
    hit = ct_barrier_u32((any | (0u - any)) >> 31);
    flag64 = (int64_t)(hit + hit) - 1;
    return (int32_t)(flag64 * (1 + 2 * flagmask));
}
#    else
typedef struct {
    __m256i vsq_hi[4];
    __m256i vsq_lo[4];
} irs_bdry_ctx;

static inline void irs_bdry_init(irs_bdry_ctx *ctx, int64_t V)
{
    const int64_t nv = -V;
    ctx->vsq_hi[0] = _mm256_set_epi64x(36 * nv, 16 * nv, 4 * nv, 0);
    ctx->vsq_hi[1] =
        _mm256_set_epi64x(196 * nv, 144 * nv, 100 * nv, 64 * nv);
    ctx->vsq_hi[2] =
        _mm256_set_epi64x(484 * nv, 400 * nv, 324 * nv, 256 * nv);
    ctx->vsq_hi[3] = _mm256_set_epi64x(0, 784 * nv, 676 * nv, 576 * nv);

    ctx->vsq_lo[0] = _mm256_set_epi64x(49 * nv, 25 * nv, 9 * nv, nv);
    ctx->vsq_lo[1] =
        _mm256_set_epi64x(225 * nv, 169 * nv, 121 * nv, 81 * nv);
    ctx->vsq_lo[2] =
        _mm256_set_epi64x(529 * nv, 441 * nv, 361 * nv, 289 * nv);
    ctx->vsq_lo[3] = _mm256_set_epi64x(0, 841 * nv, 729 * nv, 625 * nv);
}

static inline int32_t R_decide_u_ceil(int64_t t, const irs_bdry_ctx *ctx,
                                      int64_t u_ceil)
{
    int64_t flagmask, t2, t4, t8, t12, t16;
    __m256i q0, q1, q2, q3, vt2, vt16, vu;
    __m256i hi0, lo0, hi1, lo1, hi2, lo2, hi3, lo3;
    __m256i in0, in1, in2, in3, any_v;
    const __m256i mask_lo3 = _mm256_set_epi64x(0, -1, -1, -1);
    uint32_t any, hit;
    int64_t flag64;

    flagmask = (t - 1) >> 63;
    t = (t ^ flagmask) - flagmask;

    t2 = -(t + t);
    t4 = t2 + t2;
    t8 = t4 + t4;
    t12 = t8 + t4;
    t16 = t8 + t8;

    q0 = _mm256_set_epi64x(t12, t8, t4, 0);
    vt16 = _mm256_set1_epi64x(t16);
    vt2 = _mm256_set1_epi64x(t2);
    vu = _mm256_set1_epi64x(u_ceil);

    q1 = _mm256_add_epi64(q0, vt16);
    q2 = _mm256_add_epi64(q1, vt16);
    q3 = _mm256_add_epi64(q2, vt16);

    hi0 = _mm256_add_epi64(q0, ctx->vsq_hi[0]);
    lo0 = _mm256_add_epi64(_mm256_add_epi64(q0, vt2), ctx->vsq_lo[0]);
    in0 = _mm256_andnot_si256(_mm256_cmpgt_epi64(vu, hi0),
                              _mm256_cmpgt_epi64(vu, lo0));

    hi1 = _mm256_add_epi64(q1, ctx->vsq_hi[1]);
    lo1 = _mm256_add_epi64(_mm256_add_epi64(q1, vt2), ctx->vsq_lo[1]);
    in1 = _mm256_andnot_si256(_mm256_cmpgt_epi64(vu, hi1),
                              _mm256_cmpgt_epi64(vu, lo1));

    hi2 = _mm256_add_epi64(q2, ctx->vsq_hi[2]);
    lo2 = _mm256_add_epi64(_mm256_add_epi64(q2, vt2), ctx->vsq_lo[2]);
    in2 = _mm256_andnot_si256(_mm256_cmpgt_epi64(vu, hi2),
                              _mm256_cmpgt_epi64(vu, lo2));

    hi3 = _mm256_add_epi64(q3, ctx->vsq_hi[3]);
    lo3 = _mm256_add_epi64(_mm256_add_epi64(q3, vt2), ctx->vsq_lo[3]);
    in3 = _mm256_andnot_si256(_mm256_cmpgt_epi64(vu, hi3),
                              _mm256_cmpgt_epi64(vu, lo3));
    in3 = _mm256_and_si256(in3, mask_lo3);

    any_v = _mm256_or_si256(_mm256_or_si256(in0, in1),
                            _mm256_or_si256(in2, in3));
    any = (uint32_t)_mm256_movemask_epi8(any_v);
    /* ct: no branch */
    hit = ct_barrier_u32((any | (0u - any)) >> 31);
    flag64 = (int64_t)(hit + hit) - 1;
    return (int32_t)(flag64 * (1 + 2 * flagmask));
}
#    endif

#else
/*
 * R_decide: given t = <z, v> for the unnormalized shift v = sk_tilde.X^j,
 * V = ||v||^2 and the SamplerU draw ell, return the signed step e in
 * {-1,+1} such that the transition is z <- z - e*v.
 *
 * Algorithm alg:Ryv first sign-normalizes v to sigma*v with sigma = -1 iff
 * t <= 0 (so that <z, sigma*v> > 0), then picks flag in {-1,+1} from the
 * 15 boundary-pair interval tests and applies z <- z - flag*(sigma*v).
 * Folding sigma into the returned step, e = flag*sigma, gives the same z
 * without ever negating v.
 *
 * Branchless throughout: the t<=0 flip and the flag selection use
 * two's-complement masks; the loop runs all 15 pairs with no early exit.
 */
static int32_t R_decide(int64_t t, int64_t V, sampler_u_res ell)
{
    int64_t u_ceil = u_q44_to_ceil(sampler_u_to_u_q44(ell));
    int64_t flagmask; /* sign-normalize: flip iff t <= 0 (spec uses <=) */
    int64_t flag64;
    unsigned i;

    flagmask = (t - 1) >> 63;      /* -1 iff t <= 0, else 0 */
    t = (t ^ flagmask) - flagmask; /* |t| (now t > 0) */

    flag64 = -1;
    for (i = 0; i < IRS_BDRY; ++i) {
        int64_t two_i1 = (int64_t)(2u * i + 1u);
        int64_t four_i = (int64_t)(4u * i);
        int64_t lo = -2 * two_i1 * t - two_i1 * two_i1 * V;
        int64_t hi = -four_i * t - (int64_t)(4u * i * i) * V;
        int64_t c_lo = (int64_t)((lo < u_ceil) ? 1 : 0);
        int64_t c_hi = (int64_t)((u_ceil <= hi) ? 1 : 0);
        int64_t cond = -(c_lo & c_hi);
        flag64 = (flag64 & ~cond) | ((int64_t)1 & cond);
    }

    /* e = flag * sigma with sigma = 1 + 2*flagmask in {+1,-1}. */
    return (int32_t)(flag64 * (1 + 2 * flagmask));
}
#endif /* SHUTTLE_IRS_SIMD */

/* ===================================================================== *
 *  RejectSample (Algorithm alg:RejectSample)                            *
 * ===================================================================== */

void reject_sample(const uint8_t coins[IRS_COIN_BYTES], poly z[KVEC],
                   const poly y[KVEC], const poly *c,
                   const poly sk_tilde[KVEC])
{
    int64_t V;
    unsigned cnt = 0;
    irs_state st;
    /* Support of the public challenge c in ascending order. */
    unsigned short jl[N];
#if defined(SHUTTLE_IRS_SIMD)
    int64_t u_ceil[TAU];
    irs_bdry_ctx bdry;

    cnt = irs_collect_jl(jl, c);
    if (cnt == 0u) {
        memmove(z, y, KVEC * sizeof(poly));
        return;
    }
    irs_decode_u_ceil_batch(u_ceil, coins, cnt);
#    if N >= 1024
    {
        unsigned short d_list[N];
        uint8_t seen[N];
        int32_t A[N];
        int64_t t_blk[IRS_BLK];
        int32_t e_prev[IRS_BLK], e_cur[IRS_BLK];
        unsigned int nd = 0, max_d = 0, b, d, m, r, len0, prev_b, prev_len;

        /* Collect distinct intra-block public differences d = jl[b+m] -
         * jl[b+r] into a max_d-bounded bitmap, then scan ascending for
         * sorted L1d-local autocorrelation windows. */
        for (b = 0; b < cnt; b += IRS_BLK) {
            unsigned int len = (cnt - b >= IRS_BLK) ? IRS_BLK : (cnt - b);
            if (len > 1u) {
                unsigned int span =
                    (unsigned int)(jl[b + len - 1u] - jl[b]);
                if (span > max_d)
                    max_d = span;
            }
        }
        memset(seen, 0, (size_t)(max_d + 1u));
        for (b = 0; b < cnt; b += IRS_BLK) {
            unsigned int len = (cnt - b >= IRS_BLK) ? IRS_BLK : (cnt - b);
            for (m = 1u; m < len; ++m)
                for (r = 0; r < m; ++r)
                    seen[jl[b + m] - jl[b + r]] = 1u;
        }
        for (d = 1u; d <= max_d; ++d)
            if (seen[d])
                d_list[nd++] = (unsigned short)d;

        len0 = (cnt >= IRS_BLK) ? IRS_BLK : cnt;
        irs_load_norm2_dot0(&st, y, sk_tilde, &V, jl, len0, t_blk);
        irs_bdry_init(&bdry, V);
        irs_autocorr_list(A, &st, d_list, nd);

        for (m = 0; m < len0; ++m) {
            int64_t t = t_blk[m];
            for (r = 0; r < m; ++r)
                t -= (int64_t)e_cur[r] * (int64_t)A[jl[m] - jl[r]];
            e_cur[m] = R_decide_u_ceil(t, &bdry, u_ceil[m]);
        }
        prev_b = 0;
        prev_len = len0;
        for (m = 0; m < len0; ++m)
            e_prev[m] = e_cur[m];

        for (b = len0; b + IRS_BLK <= cnt; b += IRS_BLK) {
            irs_updot_blk(&st, jl + prev_b, e_prev, jl + b, t_blk);
            for (m = 0; m < IRS_BLK; ++m) {
                int64_t t = t_blk[m];
                for (r = 0; r < m; ++r)
                    t -= (int64_t)e_cur[r] *
                         (int64_t)A[jl[b + m] - jl[b + r]];
                e_cur[m] = R_decide_u_ceil(t, &bdry, u_ceil[b + m]);
            }
            prev_b = b;
            prev_len = IRS_BLK;
            for (m = 0; m < IRS_BLK; ++m)
                e_prev[m] = e_cur[m];
        }
        if (b < cnt) {
            unsigned int clen = cnt - b;
            irs_updot_tail(&st, jl + prev_b, e_prev, prev_len, jl + b,
                           clen, t_blk);
            for (m = 0; m < clen; ++m) {
                int64_t t = t_blk[m];
                for (r = 0; r < m; ++r)
                    t -= (int64_t)e_cur[r] *
                         (int64_t)A[jl[b + m] - jl[b + r]];
                e_cur[m] = R_decide_u_ceil(t, &bdry, u_ceil[b + m]);
            }
            prev_b = b;
            prev_len = clen;
            for (m = 0; m < clen; ++m)
                e_prev[m] = e_cur[m];
        }
        irs_update_store_blk(z, &st, jl + prev_b, e_prev, prev_len);
        shuttle_zeroize(A, (size_t)(max_d + 1u) * sizeof(A[0]));
        shuttle_zeroize(t_blk, sizeof(t_blk));
        shuttle_zeroize(e_prev, sizeof(e_prev));
        shuttle_zeroize(e_cur, sizeof(e_cur));
    }
#    else
    {
        int64_t t = irs_state_load_norm2_dot(&st, y, sk_tilde, jl[0], &V);
        unsigned int s;
        irs_bdry_init(&bdry, V);
        for (s = 0; s + 1u < cnt; ++s) {
            int32_t e = R_decide_u_ceil(t, &bdry, u_ceil[s]);
            t = irs_update_dot(&st, jl[s], e, jl[s + 1u]);
        }
        {
            int32_t e = R_decide_u_ceil(t, &bdry, u_ceil[cnt - 1u]);
            irs_update_store(z, &st, jl[cnt - 1u], e);
        }
    }
#    endif
    shuttle_zeroize(&st, sizeof(st));
    shuttle_zeroize(u_ceil, (size_t)cnt * sizeof(u_ceil[0]));
    shuttle_zeroize(&bdry, sizeof(bdry));
#else
    int64_t t;
    unsigned j, s;
    /* Byte cursor into coins; advances by 18 per transition. */
    size_t cur = 0;

    /* V = <sk_tilde, sk_tilde>, computed ONCE (isometry). */
    V = sk_tilde_norm2(sk_tilde);

    /*
     * Strict ascending traversal of the indices j with c[j] == 1.  c is
     * PUBLIC, so the branch that collects them is a whitelisted
     * public-data branch (irs.h leakage note).
     */
    for (j = 0; j < N; ++j)
        if (c->coeffs[j] == 1)
            jl[cnt++] = (unsigned short)j;
    irs_state_load(&st, y, sk_tilde);
    t = (cnt > 0) ? irs_dot(&st, jl[0]) : 0;
    for (s = 0; s < cnt; ++s) {
        sampler_u_res ell =
            sampler_u_decode(coins + cur, coins + cur + 10);
        int32_t e = R_decide(t, V, ell);
        cur += IRS_BLOCK_BYTES;
        t = irs_update_dot(&st, jl[s], e, (s + 1 < cnt) ? jl[s + 1] : N);
    }
    irs_state_store(z, &st);
    shuttle_zeroize(&st, sizeof(st));
#endif
}

#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic pop
#endif
