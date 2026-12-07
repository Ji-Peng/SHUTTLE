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

#include <stddef.h>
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
/* Entries past N that the challenge-support collection may write. */
#if defined(SHUTTLE_IRS_SIMD) && defined(__AVX512F__)
#    define IRS_JL_SLACK 32
#else
#    define IRS_JL_SLACK 0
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
#    endif
_Static_assert(N % (2 * IRS_VEC) == 0,
               "N is a whole number of 2x-unrolled int16 vectors");

/* One row per component: the window table followed by the z row.  Rows
 * are contiguous, so the pass kernels walk all components as one flat
 * stream (see irs_flat_off).  64-byte alignment keeps every z row access
 * inside whole cache lines (the window loads at public offsets are
 * unaligned by design). */
typedef struct {
    int16_t ext[2 * N];
    int16_t z[N];
} irs_row;
typedef struct {
    irs_row row[KVEC];
} __attribute__((aligned(64))) irs_state;

/* Collect ascending indices j where c->coeffs[j] == 1.
 * c is PUBLIC (whitelisted in irs.h), so bit-mask scanning leaks nothing.
 */
static inline unsigned int irs_collect_jl(unsigned short *jl,
                                          const poly *c)
{
    unsigned int j, cnt = 0;
#    if defined(__AVX512F__)
    /* Branch-free: compress the 16-bit index ramp of each 32 coefficients
     * under the match mask and store all 32 lanes; only the first
     * popcount entries are kept (jl has IRS_JL_SLACK entries of slack). */
    const __m512i vone = _mm512_set1_epi32(1);
    const __m512i step = _mm512_set1_epi16(32);
    __m512i ramp = _mm512_set_epi16(31, 30, 29, 28, 27, 26, 25, 24, 23, 22,
                                    21, 20, 19, 18, 17, 16, 15, 14, 13, 12,
                                    11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    for (j = 0; j < N; j += 32) {
        __mmask32 m = _mm512_kunpackw(
            (__mmask32)_mm512_cmpeq_epi32_mask(
                _mm512_loadu_si512((const void *)&c->coeffs[j + 16]),
                vone),
            (__mmask32)_mm512_cmpeq_epi32_mask(
                _mm512_loadu_si512((const void *)&c->coeffs[j]), vone));
        _mm512_storeu_si512((void *)&jl[cnt],
                            _mm512_maskz_compress_epi16(m, ramp));
        cnt += (unsigned)_mm_popcnt_u32(_cvtmask32_u32(m));
        ramp = _mm512_add_epi16(ramp, step);
    }
#    else
    const __m256i vone = _mm256_set1_epi32(1);
    for (j = 0; j < N; j += 32) {
        __m256i e0 = _mm256_cmpeq_epi32(
            _mm256_loadu_si256((const __m256i *)&c->coeffs[j]), vone);
        __m256i e1 = _mm256_cmpeq_epi32(
            _mm256_loadu_si256((const __m256i *)&c->coeffs[j + 8]), vone);
        __m256i e2 = _mm256_cmpeq_epi32(
            _mm256_loadu_si256((const __m256i *)&c->coeffs[j + 16]), vone);
        __m256i e3 = _mm256_cmpeq_epi32(
            _mm256_loadu_si256((const __m256i *)&c->coeffs[j + 24]), vone);
        __m256i p01 =
            _mm256_permute4x64_epi64(_mm256_packs_epi32(e0, e1), 0xD8);
        __m256i p23 =
            _mm256_permute4x64_epi64(_mm256_packs_epi32(e2, e3), 0xD8);
        __m256i p =
            _mm256_permute4x64_epi64(_mm256_packs_epi16(p01, p23), 0xD8);
        uint32_t mask = (uint32_t)_mm256_movemask_epi8(p);
        while (mask) {
            jl[cnt++] =
                (unsigned short)(j + (unsigned)__builtin_ctz(mask));
            mask &= mask - 1u;
        }
    }
#    endif
    return cnt;
}

/* Setup pass: pack y -> st->z and +-sk_tilde -> st->ext, and return
 * V = <sk_tilde, sk_tilde> accumulated in the same pass. */
static int64_t irs_state_load_norm2(irs_state *st, const poly y[KVEC],
                                    const poly sk_tilde[KVEC])
{
    int64_t V = 0;
    unsigned i, k;
#    if defined(__AVX512F__)
    const __m512i vz = _mm512_setzero_si512();
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->row[i].z;
        int16_t *ei = st->row[i].ext;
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
    }
#    else
    const __m256i vz = _mm256_setzero_si256();
    for (i = 0; i < KVEC; ++i) {
        int16_t *zi = st->row[i].z;
        int16_t *ei = st->row[i].ext;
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
    }
#    endif
    return V;
}

/* ===================================================================== *
 *  Blocked transitions                                                  *
 * ===================================================================== *
 *
 * The transitions run in blocks of IRS_BLK = 2 consecutive steps.  Let z
 * be the working vector before a block and w_m = sk_tilde . X^{j_m} the
 * windows of its steps m = 0, 1.  The steps need
 *   t_0 = <z, w_0>,   t_1 = <z - e_0 w_0, w_1> = <z, w_1> - e_0 <w_0,
 * w_1>, so one pass over z that returns <z, w_0>, <z, w_1> and the cross
 * product <w_0, w_1> gives both inner products exactly; the decisions e_0
 * and e_1 then follow in scalar code.  The same pass also applies the two
 * updates of the previous block, so z is read and written once per block
 * instead of once per step, and the pipeline waits for decisions once per
 * block.  If cnt is odd the last block has one step; its second inner
 * product uses a valid dummy window and is discarded, and the final pass
 * applies a single update.
 *
 * Every window offset, block boundary and loop bound depends only on the
 * public challenge; the secret signs enter only as masks.
 *
 * Exactness: the update z - e_0 w_0 - e_1 w_1 is computed in wrapping
 * int16 arithmetic, whose result is exact because the final value lies
 * within IRS_Z_MAX < 2^15.  The inner products accumulate over all
 * components in int32 lanes and are widened to int64 only in the final
 * horizontal sum.  One lane adds at most IRS_LANE_TERMS products per
 * component: 2N/IRS_VEC products of a z coefficient and a window
 * coefficient.  Component 0 is ALPHA_1 times the constant 1, so its window
 * has a single nonzero coefficient, and the other components have
 * |coeff| <= IRS_S_MAX_SE.  The assertion below bounds the lane sum below
 * 2^31; the cross products obey the same bound with IRS_Z_MAX replaced by
 * the smaller IRS_S_MAX.
 */
#    define IRS_BLK 2u
#    define IRS_LANE_TERMS (2 * N / IRS_VEC)
_Static_assert(1LL * IRS_Z_MAX *
                       (ALPHA_1 + 1LL * (KVEC - 1) * IRS_LANE_TERMS *
                                      IRS_S_MAX_SE) <=
                   2147483647LL,
               "cross-component int32 lane sums of the inner products");
_Static_assert((N & (N - 1)) == 0, "N is a power of two");

/* Horizontal sum of int32 lanes into int64 (the lane total may exceed
 * int32). */
#    if defined(__AVX512F__)
static inline int64_t irs_hsum64(__m512i v)
{
    __m512i s = _mm512_add_epi64(
        _mm512_cvtepi32_epi64(_mm512_castsi512_si256(v)),
        _mm512_cvtepi32_epi64(_mm512_extracti64x4_epi64(v, 1)));
    return (int64_t)_mm512_reduce_add_epi64(s);
}
#    else
static inline int64_t irs_hsum64(__m256i v)
{
    __m256i s = _mm256_add_epi64(
        _mm256_cvtepi32_epi64(_mm256_castsi256_si128(v)),
        _mm256_cvtepi32_epi64(_mm256_extracti128_si256(v, 1)));
    __m128i s1 = _mm_add_epi64(_mm256_castsi256_si128(s),
                               _mm256_extracti128_si256(s, 1));
    return (int64_t)_mm_cvtsi128_si64(s1) +
           (int64_t)_mm_cvtsi128_si64(_mm_unpackhi_epi64(s1, s1));
}
#    endif

/*
 * Flat position t = i*N + k (component i, coefficient k) -> int16 offset
 * of row i plus k from the start of the state.  Rows are 3N entries long,
 * so the offset is t + 2N*i = t + 2*(t & ~(N - 1)).  Walking t over all
 * components as one loop (instead of a loop per component) leaves one
 * loop exit per pass, which the branch predictor otherwise misses once per
 * component.
 */
#    if defined(__AVX512F__)
static inline size_t irs_flat_off(unsigned t)
{
    return (size_t)t + 2u * (size_t)(t & ~(unsigned)(N - 1));
}

/* Address of flat position t in the output polynomials. */
static inline int32_t *irs_out_at(poly *z_out, unsigned t)
{
    return &z_out[t / N].coeffs[t % N];
}
#    endif

/* acc + pairwise int16 products summed into int32 lanes. */
#    if defined(__AVX512F__)
static inline __m512i irs_dot_acc(__m512i acc, __m512i a, __m512i b)
{
#        if defined(__AVX512VNNI__)
    return _mm512_dpwssd_epi32(acc, a, b);
#        else
    return _mm512_add_epi32(acc, _mm512_madd_epi16(a, b));
#        endif
}
#    else
static inline __m256i irs_dot_acc(__m256i acc, __m256i a, __m256i b)
{
    return _mm256_add_epi32(acc, _mm256_madd_epi16(a, b));
}
#    endif

/*
 * One pass over all components of z:
 *   - if UPD (1 or 2), z <- z - sum_{m < UPD} ep[m] * wp_m with wp_m the
 *     window at offset op[m] and ep[m] in {-1, +1}; if z_out is not NULL
 *     the result is widened into z_out instead of being written back;
 *   - if DOT, dot[m] = <z_new, wn_m> and cross = <wn_0, wn_1> for the
 *     windows at offsets on[m];
 * UPD and DOT are compile-time constants at every call site.  Two
 * accumulator sets, used by alternate vectors, halve the loop-carried
 * latency chain of the accumulation.
 */
static inline __attribute__((always_inline)) void irs_block_pass(
    irs_state *st, poly *z_out, unsigned comp_start, int UPD,
    const unsigned op[IRS_BLK], const int32_t ep[IRS_BLK], int DOT,
    const unsigned on[IRS_BLK], int64_t dot[IRS_BLK], int64_t *cross)
{
#    if defined(__AVX512F__)
    const unsigned T = KVEC * N;
    int16_t *base = (int16_t *)(void *)st;
    int16_t *zb = base + 2 * N;
    const int16_t *wp0 = base + op[0], *wp1 = base + op[1];
    const int16_t *wn0 = base + on[0], *wn1 = base + on[1];
    unsigned tt, u;
    (void)comp_start;
    /* Hold the stream bases in registers so that every load addresses
     * base + 2f directly. */
    __asm__("" : "+r"(zb), "+r"(wp0), "+r"(wp1), "+r"(wn0), "+r"(wn1));
    __m512i d0_0 = _mm512_setzero_si512(), d1_0 = d0_0, x_0 = d0_0;
    __m512i d0_1 = d0_0, d1_1 = d0_0, x_1 = d0_0;
    /* z - e*w is z + w with the lanes of kp (e = +1) replaced by z - w. */
    __mmask32 kp0 = 0, kp1 = 0;
    if (UPD) {
        kp0 =
            (__mmask32)ct_barrier_u32(0u - ((0u - (uint32_t)ep[0]) >> 31));
        kp1 =
            (__mmask32)ct_barrier_u32(0u - ((0u - (uint32_t)ep[1]) >> 31));
    }
    for (tt = 0; tt < T; tt += 2 * IRS_VEC) {
        size_t fp = irs_flat_off(tt);
        for (u = 0; u < 2; ++u) {
            __m512i zk, w, v0, v1;
            size_t f;
            /* Both vectors of the pair lie in the same row (N is a
             * multiple of 2*IRS_VEC), so f moves linearly within it. */
            f = fp + u * IRS_VEC;
            zk = _mm512_load_si512((const void *)(zb + f));
            if (UPD) {
                w = _mm512_loadu_si512((const void *)(wp0 + f));
                zk = _mm512_mask_sub_epi16(_mm512_add_epi16(zk, w), kp0,
                                           zk, w);
                if (UPD == 2) {
                    w = _mm512_loadu_si512((const void *)(wp1 + f));
                    zk = _mm512_mask_sub_epi16(_mm512_add_epi16(zk, w),
                                               kp1, zk, w);
                }
                if (z_out) {
                    int32_t *zo = irs_out_at(z_out, tt + u * IRS_VEC);
                    _mm512_storeu_si512(
                        (void *)zo,
                        _mm512_cvtepi16_epi32(_mm512_castsi512_si256(zk)));
                    _mm512_storeu_si512(
                        (void *)(zo + 16),
                        _mm512_cvtepi16_epi32(
                            _mm512_extracti64x4_epi64(zk, 1)));
                } else {
                    _mm512_store_si512((void *)(zb + f), zk);
                }
            }
            if (DOT) {
                v0 = _mm512_loadu_si512((const void *)(wn0 + f));
                v1 = _mm512_loadu_si512((const void *)(wn1 + f));
                if (u == 0) {
                    d0_0 = irs_dot_acc(d0_0, zk, v0);
                    d1_0 = irs_dot_acc(d1_0, zk, v1);
                    x_0 = irs_dot_acc(x_0, v0, v1);
                } else {
                    d0_1 = irs_dot_acc(d0_1, zk, v0);
                    d1_1 = irs_dot_acc(d1_1, zk, v1);
                    x_1 = irs_dot_acc(x_1, v0, v1);
                }
            }
        }
        /* Empty register constraints keep every accumulator in one
         * register across iterations (without them gcc copies each
         * accumulator through a temporary every iteration). */
        __asm__("" : "+v"(d0_0), "+v"(d1_0), "+v"(x_0));
        __asm__("" : "+v"(d0_1), "+v"(d1_1), "+v"(x_1));
    }
    if (DOT) {
        dot[0] = irs_hsum64(_mm512_add_epi32(d0_0, d0_1));
        dot[1] = irs_hsum64(_mm512_add_epi32(d1_0, d1_1));
        *cross = irs_hsum64(_mm512_add_epi32(x_0, x_1));
    }
#    else
    __m256i d0_0 = _mm256_setzero_si256(), d1_0 = d0_0, x_0 = d0_0;
    __m256i d0_1 = d0_0, d1_1 = d0_0, x_1 = d0_0;
    /* vpsignw multiplies each window entry by e = +1 or -1 without a
     * branch or a multiply. */
    __m256i se0 = _mm256_setzero_si256(), se1 = se0;
    unsigned comp;
    if (UPD) {
        se0 = _mm256_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[0]));
        se1 = _mm256_set1_epi16((int16_t)ct_barrier_u32((uint32_t)ep[1]));
    }
    for (comp = comp_start; comp < KVEC; ++comp) {
        int16_t *zi = st->row[comp].z;
        const int16_t *ei = st->row[comp].ext;
        const int16_t *p0 = ei + op[0], *p1 = ei + op[1];
        const int16_t *n0 = ei + on[0], *n1 = ei + on[1];
        int32_t *zoi = z_out ? z_out[comp].coeffs : NULL;
        unsigned k;
        for (k = 0; k < N; k += 2 * IRS_VEC) {
            __m256i zk0 = _mm256_load_si256((const __m256i *)(zi + k));
            __m256i zk1 =
                _mm256_load_si256((const __m256i *)(zi + k + IRS_VEC));
            if (UPD) {
                zk0 = _mm256_sub_epi16(
                    zk0, _mm256_sign_epi16(
                             _mm256_loadu_si256((const __m256i *)(p0 + k)),
                             se0));
                zk1 = _mm256_sub_epi16(
                    zk1, _mm256_sign_epi16(
                             _mm256_loadu_si256(
                                 (const __m256i *)(p0 + k + IRS_VEC)),
                             se0));
                if (UPD == 2) {
                    zk0 = _mm256_sub_epi16(
                        zk0,
                        _mm256_sign_epi16(
                            _mm256_loadu_si256((const __m256i *)(p1 + k)),
                            se1));
                    zk1 = _mm256_sub_epi16(
                        zk1, _mm256_sign_epi16(
                                 _mm256_loadu_si256(
                                     (const __m256i *)(p1 + k + IRS_VEC)),
                                 se1));
                }
                if (z_out) {
                    _mm256_storeu_si256((__m256i *)(zoi + k),
                                        _mm256_cvtepi16_epi32(
                                            _mm256_castsi256_si128(zk0)));
                    _mm256_storeu_si256(
                        (__m256i *)(zoi + k + 8),
                        _mm256_cvtepi16_epi32(
                            _mm256_extracti128_si256(zk0, 1)));
                    _mm256_storeu_si256((__m256i *)(zoi + k + 16),
                                        _mm256_cvtepi16_epi32(
                                            _mm256_castsi256_si128(zk1)));
                    _mm256_storeu_si256(
                        (__m256i *)(zoi + k + 24),
                        _mm256_cvtepi16_epi32(
                            _mm256_extracti128_si256(zk1, 1)));
                } else {
                    _mm256_store_si256((__m256i *)(zi + k), zk0);
                    _mm256_store_si256((__m256i *)(zi + k + IRS_VEC), zk1);
                }
            }
            if (DOT) {
                __m256i v0_0 =
                    _mm256_loadu_si256((const __m256i *)(n0 + k));
                __m256i v1_0 =
                    _mm256_loadu_si256((const __m256i *)(n1 + k));
                __m256i v0_1 = _mm256_loadu_si256(
                    (const __m256i *)(n0 + k + IRS_VEC));
                __m256i v1_1 = _mm256_loadu_si256(
                    (const __m256i *)(n1 + k + IRS_VEC));
                d0_0 = irs_dot_acc(d0_0, zk0, v0_0);
                d1_0 = irs_dot_acc(d1_0, zk0, v1_0);
                x_0 = irs_dot_acc(x_0, v0_0, v1_0);
                d0_1 = irs_dot_acc(d0_1, zk1, v0_1);
                d1_1 = irs_dot_acc(d1_1, zk1, v1_1);
                x_1 = irs_dot_acc(x_1, v0_1, v1_1);
            }
            __asm__("" : "+x"(d0_0), "+x"(d1_0), "+x"(x_0));
            __asm__("" : "+x"(d0_1), "+x"(d1_1), "+x"(x_1));
        }
    }
    if (DOT) {
        dot[0] = irs_hsum64(_mm256_add_epi32(d0_0, d0_1));
        dot[1] = irs_hsum64(_mm256_add_epi32(d1_0, d1_1));
        *cross = irs_hsum64(_mm256_add_epi32(x_0, x_1));
    }
#    endif
}
#else  /* scalar kernels, identical to ref */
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
#endif /* SHUTTLE_IRS_SIMD */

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
/* Column k of kShuttleLogPoly[4][14]: the four segment coefficients of
 * degree k in one vector (public constants, no gather). */
#    define IRS_LOG_COL(k)                                              \
        _mm256_set_epi64x(kShuttleLogPoly[3][k], kShuttleLogPoly[2][k], \
                          kShuttleLogPoly[1][k], kShuttleLogPoly[0][k])

#    if defined(__AVX512F__)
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
    unsigned int clz = ct_clz80_msb_first(p); /* ct: no branch */
    uint64_t mb = irs_be64(p + 10);

    *a_out = (uint32_t)(clz + 1u);
    *sel_out = (uint32_t)(mb >> 62);
    *xq_out = (mb << 2) & ~UINT64_C(0x1FF);
}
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
        sampler_u_res ell;
        uint32_t s32;
    } __attribute__((aligned(64))) tmp;
    unsigned int base;

    for (base = 0; base < cnt; base += 16) {
        unsigned int take = (cnt - base >= 16u) ? 16u : (cnt - base);
        unsigned int i;
        __m512i idx0, idx1, x0, x1, x0_hi, x1_hi, acc0, acc1, col;
        int k;

        for (i = 0; i < take; ++i) {
            irs_unpack_coin(coins + (size_t)(base + i) * IRS_BLOCK_BYTES,
                            &tmp.a[i], &tmp.s32, &tmp.xq[i]);
            tmp.sel[i] = tmp.s32;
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

        col = _mm512_castsi256_si512(IRS_LOG_COL(SHUTTLE_LOG_POLY_DEGREE));
        acc0 = _mm512_permutexvar_epi64(idx0, col);
        acc1 = _mm512_permutexvar_epi64(idx1, col);

        for (k = SHUTTLE_LOG_POLY_DEGREE - 1; k >= 0; --k) {
            col = _mm512_castsi256_si512(IRS_LOG_COL(k));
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
            tmp.ell.frac_q62 = tmp.frac[i];
            tmp.ell.a = tmp.a[i];
            u_ceil[base + i] = u_q44_to_ceil(sampler_u_to_u_q44(tmp.ell));
        }
    }

    shuttle_zeroize(&tmp, sizeof(tmp));
}
#    else
/* Branchless 2-way AVX2 clz80 + 1 over two 18-byte coins (each readable
 * for at least 16 bytes).  Sets a sentinel 0x80 at byte 10 so an all-zero
 * 80-bit prefix resolves to index 10 with 0 leading bits (a = 81). */
static inline void irs_clz80_x2(const uint8_t *p0, const uint8_t *p1,
                                uint32_t *a0, uint32_t *a1)
{
    const __m256i vzero = _mm256_setzero_si256();
    const __m256i vones = _mm256_set1_epi8(-1);
    const __m256i vsent = _mm256_set1_epi16(0x0080);
    const __m256i vm0f = _mm256_set1_epi8(0x0F);
    const __m256i v4 = _mm256_set1_epi8(4);
    const __m256i vlut =
        _mm256_setr_epi8(4, 3, 2, 2, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 4,
                         3, 2, 2, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0);
    const __m256i vramp = _mm256_setr_epi8(
        1, 9, 17, 25, 33, 41, 49, 57, 65, 73, 81, 0, 0, 0, 0, 0, 1, 9, 17,
        25, 33, 41, 49, 57, 65, 73, 81, 0, 0, 0, 0, 0);

    __m256i b = _mm256_inserti128_si256(
        _mm256_castsi128_si256(_mm_loadu_si128((const __m128i *)p0)),
        _mm_loadu_si128((const __m128i *)p1), 1);
    b = _mm256_blend_epi16(b, vsent, 0x20);

    __m256i nz = _mm256_andnot_si256(_mm256_cmpeq_epi8(b, vzero), vones);
    __m256i p = _mm256_or_si256(nz, _mm256_bslli_epi128(nz, 1));
    p = _mm256_or_si256(p, _mm256_bslli_epi128(p, 2));
    p = _mm256_or_si256(p, _mm256_bslli_epi128(p, 4));
    p = _mm256_or_si256(p, _mm256_bslli_epi128(p, 8));
    __m256i first = _mm256_andnot_si256(_mm256_bslli_epi128(p, 1), p);

    __m256i clz_hi = _mm256_shuffle_epi8(
        vlut, _mm256_and_si256(_mm256_srli_epi16(b, 4), vm0f));
    __m256i clz_lo = _mm256_shuffle_epi8(vlut, _mm256_and_si256(b, vm0f));
    __m256i clz8 = _mm256_add_epi8(
        clz_hi, _mm256_and_si256(_mm256_cmpeq_epi8(clz_hi, v4), clz_lo));
    __m256i pos = _mm256_and_si256(_mm256_add_epi8(clz8, vramp), first);
    __m256i sad = _mm256_sad_epu8(pos, vzero);
    __m128i lo = _mm256_castsi256_si128(sad);
    __m128i hi = _mm256_extracti128_si256(sad, 1);
    *a0 = (uint32_t)((uint64_t)_mm_cvtsi128_si64(lo) +
                     (uint64_t)_mm_extract_epi64(lo, 1));
    *a1 = (uint32_t)((uint64_t)_mm_cvtsi128_si64(hi) +
                     (uint64_t)_mm_extract_epi64(hi, 1));
}

/* Unpack 4 mantissa blocks (each 8 big-endian bytes at p_l + 10) into
 * 8x32 permute indices (idx_out) and 4x64 reduced arguments (xq_out). */
static inline void irs_mantissa_x4(const uint8_t *p0, const uint8_t *p1,
                                   const uint8_t *p2, const uint8_t *p3,
                                   __m256i *idx_out, __m256i *xq_out)
{
    const __m256i vbswap = _mm256_setr_epi8(
        7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4,
        3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8);
    const __m256i vxmask = _mm256_set1_epi64x((long long)~UINT64_C(0x1FF));
    const __m256i vshuf_hi = _mm256_set1_epi64x(0x0101010101010101LL);
    uint64_t m0, m1, m2, m3;
    memcpy(&m0, p0 + 10, 8);
    memcpy(&m1, p1 + 10, 8);
    memcpy(&m2, p2 + 10, 8);
    memcpy(&m3, p3 + 10, 8);
    __m256i mb = _mm256_shuffle_epi8(
        _mm256_set_epi64x((long long)m3, (long long)m2, (long long)m1,
                          (long long)m0),
        vbswap);
    (void)vshuf_hi;
    __m256i sel64 = _mm256_srli_epi64(mb, 62);
    __m256i sel2 = _mm256_add_epi32(sel64, sel64);
    __m256i dup = _mm256_shuffle_epi32(sel2, 0xA0);
    *idx_out =
        _mm256_add_epi32(dup, _mm256_setr_epi32(0, 1, 0, 1, 0, 1, 0, 1));
    *xq_out = _mm256_and_si256(_mm256_slli_epi64(mb, 2), vxmask);
}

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
        int64_t frac[16];
        uint32_t a[16];
        sampler_u_res ell;
    } __attribute__((aligned(32))) tmp;
    unsigned int base;

    for (base = 0; base < cnt; base += 16) {
        unsigned int take = (cnt - base >= 16u) ? 16u : (cnt - base);
        const uint8_t *ptrs[16];
        unsigned int i;
        __m256i idx0, idx1, idx2, idx3;
        __m256i x0, x1, x2, x3, x0_hi, x1_hi, x2_hi, x3_hi;
        __m256i acc0, acc1, acc2, acc3, col;
        int k;

        for (i = 0; i < 16u; ++i)
            ptrs[i] = (i < take)
                          ? (coins + (size_t)(base + i) * IRS_BLOCK_BYTES)
                          : coins;

        for (i = 0; i < 16u; i += 2u)
            irs_clz80_x2(ptrs[i], ptrs[i + 1u], &tmp.a[i], &tmp.a[i + 1u]);

        irs_mantissa_x4(ptrs[0], ptrs[1], ptrs[2], ptrs[3], &idx0, &x0);
        irs_mantissa_x4(ptrs[4], ptrs[5], ptrs[6], ptrs[7], &idx1, &x1);
        x0_hi = _mm256_srli_epi64(x0, 32);
        x1_hi = _mm256_srli_epi64(x1, 32);

        if (take > 8u) {
            irs_mantissa_x4(ptrs[8], ptrs[9], ptrs[10], ptrs[11], &idx2,
                            &x2);
            irs_mantissa_x4(ptrs[12], ptrs[13], ptrs[14], ptrs[15], &idx3,
                            &x3);
            x2_hi = _mm256_srli_epi64(x2, 32);
            x3_hi = _mm256_srli_epi64(x3, 32);

            col = IRS_LOG_COL(SHUTTLE_LOG_POLY_DEGREE);
            acc0 = _mm256_permutevar8x32_epi32(col, idx0);
            acc1 = _mm256_permutevar8x32_epi32(col, idx1);
            acc2 = _mm256_permutevar8x32_epi32(col, idx2);
            acc3 = _mm256_permutevar8x32_epi32(col, idx3);

            for (k = SHUTTLE_LOG_POLY_DEGREE - 1; k >= 0; --k) {
                col = IRS_LOG_COL(k);
                acc0 = _mm256_add_epi64(
                    _mm256_permutevar8x32_epi32(col, idx0),
                    irs_log_mulhi_x4(acc0, x0, x0_hi, mask32, vround,
                                     vzero));
                acc1 = _mm256_add_epi64(
                    _mm256_permutevar8x32_epi32(col, idx1),
                    irs_log_mulhi_x4(acc1, x1, x1_hi, mask32, vround,
                                     vzero));
                acc2 = _mm256_add_epi64(
                    _mm256_permutevar8x32_epi32(col, idx2),
                    irs_log_mulhi_x4(acc2, x2, x2_hi, mask32, vround,
                                     vzero));
                acc3 = _mm256_add_epi64(
                    _mm256_permutevar8x32_epi32(col, idx3),
                    irs_log_mulhi_x4(acc3, x3, x3_hi, mask32, vround,
                                     vzero));
            }
            _mm256_store_si256((__m256i *)&tmp.frac[0], acc0);
            _mm256_store_si256((__m256i *)&tmp.frac[4], acc1);
            _mm256_store_si256((__m256i *)&tmp.frac[8], acc2);
            _mm256_store_si256((__m256i *)&tmp.frac[12], acc3);
        } else {
            col = IRS_LOG_COL(SHUTTLE_LOG_POLY_DEGREE);
            acc0 = _mm256_permutevar8x32_epi32(col, idx0);
            acc1 = _mm256_permutevar8x32_epi32(col, idx1);
            for (k = SHUTTLE_LOG_POLY_DEGREE - 1; k >= 0; --k) {
                col = IRS_LOG_COL(k);
                acc0 = _mm256_add_epi64(
                    _mm256_permutevar8x32_epi32(col, idx0),
                    irs_log_mulhi_x4(acc0, x0, x0_hi, mask32, vround,
                                     vzero));
                acc1 = _mm256_add_epi64(
                    _mm256_permutevar8x32_epi32(col, idx1),
                    irs_log_mulhi_x4(acc1, x1, x1_hi, mask32, vround,
                                     vzero));
            }
            _mm256_store_si256((__m256i *)&tmp.frac[0], acc0);
            _mm256_store_si256((__m256i *)&tmp.frac[4], acc1);
        }

        for (i = 0; i < take; ++i) {
            tmp.ell.frac_q62 = tmp.frac[i];
            tmp.ell.a = tmp.a[i];
            u_ceil[base + i] = u_q44_to_ceil(sampler_u_to_u_q44(tmp.ell));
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
 * The decision of one transition (alg:Ryv) tests whether u_ceil lies in
 * one of the IRS_BDRY intervals (B_{2k+1}, B_{2k}], k < IRS_BDRY, with
 *   B_m = -(m^2 V + 2 m |t|).
 * V = ||sk_tilde||^2 > 0, so B_m strictly decreases in m: the indices
 * m < 2*IRS_BDRY with u_ceil <= B_m are exactly 0 .. c-1 for some c, and
 * u_ceil lies in a pair's interval iff c is odd (c = 0: above every
 * interval; c = 2*IRS_BDRY: below all of them).  The test u_ceil <= B_m
 * reads
 *   m * 2|t| <= X_m := -u_ceil - m^2 V,
 * whose right side does not depend on t; the left side is built from one
 * broadcast of |t| by shifts and adds.  This shortens the dependency
 * chain from t to the decision compared with forming the bounds B_m.
 * Lanes m >= 2*IRS_BDRY of the last vector hold a bias that makes their
 * test false.  Every value is an exact int64: |t| < 2^35 and m < 32.
 */
#    define IRS_BDRY_M (2 * IRS_BDRY)
#    define IRS_BDRY_OFF ((int64_t)1 << 62)
_Static_assert(IRS_BDRY_M <= 32,
               "boundary indices fit four 8-lane vectors");
#    if defined(__AVX512F__)
typedef struct {
    /* lane l of vector q: -(8q + l)^2 V, or -2^62 for 8q + l >= 30 */
    __m512i nsq[4];
} irs_bdry_ctx;

static inline void irs_bdry_init(irs_bdry_ctx *ctx, int64_t V)
{
    int64_t tmp[32] __attribute__((aligned(64)));
    unsigned m;
    for (m = 0; m < 32u; ++m)
        tmp[m] = (m < IRS_BDRY_M) ? -(int64_t)(m * m) * V : -IRS_BDRY_OFF;
    for (m = 0; m < 4u; ++m)
        ctx->nsq[m] = _mm512_load_si512((const void *)&tmp[8 * m]);
    shuttle_zeroize(tmp, sizeof(tmp));
}

static inline int32_t R_decide_u_ceil(int64_t t, const irs_bdry_ctx *ctx,
                                      int64_t u_ceil)
{
    int64_t flagmask = (int64_t)ct_barrier_u64((uint64_t)((t - 1) >> 63));
    /* |t| is taken after the broadcast so that the scalar sign
     * computation runs beside the vector chain. */
    __m512i va = _mm512_abs_epi64(_mm512_set1_epi64(t));
    __m512i vs = _mm512_slli_epi64(va, 1);
    __m512i v2s = _mm512_slli_epi64(va, 2);
    __m512i v4s = _mm512_slli_epi64(va, 3);
    __m512i v8s = _mm512_slli_epi64(va, 4);
    __m512i v16s = _mm512_slli_epi64(va, 5);
    /* b_q lane l = (8q + l) * 2|t|; lane l of b0 adds 2|t|, 4|t| and
     * 8|t| for the set bits of l. */
    __m512i b0, b1, b2, b3, vu, odd;
    __mmask8 k;
    uint32_t hit;

    odd = _mm512_maskz_mov_epi64(0xAA, vs);
    b0 = _mm512_add_epi64(_mm512_mask_add_epi64(odd, 0xF0, odd, v4s),
                          _mm512_maskz_mov_epi64(0xCC, v2s));
    b1 = _mm512_add_epi64(b0, v8s);
    b2 = _mm512_add_epi64(b0, v16s);
    b3 = _mm512_add_epi64(b1, v16s);

    vu = _mm512_set1_epi64(-u_ceil);
    k = _kxor_mask8(
        _kxor_mask8(
            _mm512_cmple_epi64_mask(b0, _mm512_add_epi64(vu, ctx->nsq[0])),
            _mm512_cmple_epi64_mask(b1,
                                    _mm512_add_epi64(vu, ctx->nsq[1]))),
        _kxor_mask8(
            _mm512_cmple_epi64_mask(b2, _mm512_add_epi64(vu, ctx->nsq[2])),
            _mm512_cmple_epi64_mask(b3,
                                    _mm512_add_epi64(vu, ctx->nsq[3]))));
    /* ct: no branch; the parity of k is the parity of c */
    hit = ct_barrier_u32((uint32_t)_mm_popcnt_u32(_cvtmask8_u32(k)) & 1u);
    /* e = flag * sigma with flag = 2 hit - 1 and sigma = 1 + 2 flagmask */
    return (int32_t)((((int64_t)hit + hit - 1) ^ flagmask) - flagmask);
}
#    else
/* AVX2 tests all 30 monotonic boundaries B_m = -m^2 V - 2 m |t| in eight
 * 4-lane vectors against u_ceil - 1 and reduces their boolean results by
 * XOR parity, avoiding GP-to-YMM lane packing and separate hi/lo pairs. */
typedef struct {
    __m256i nsq[8];
} irs_bdry_ctx;

static inline void irs_bdry_init(irs_bdry_ctx *ctx, int64_t V)
{
    const int64_t nv = -V;
    const int64_t s = -((int64_t)1 << 61);
    ctx->nsq[0] = _mm256_set_epi64x(9 * nv, 4 * nv, nv, 0);
    ctx->nsq[1] = _mm256_set_epi64x(49 * nv, 36 * nv, 25 * nv, 16 * nv);
    ctx->nsq[2] = _mm256_set_epi64x(121 * nv, 100 * nv, 81 * nv, 64 * nv);
    ctx->nsq[3] =
        _mm256_set_epi64x(225 * nv, 196 * nv, 169 * nv, 144 * nv);
    ctx->nsq[4] =
        _mm256_set_epi64x(361 * nv, 324 * nv, 289 * nv, 256 * nv);
    ctx->nsq[5] =
        _mm256_set_epi64x(529 * nv, 484 * nv, 441 * nv, 400 * nv);
    ctx->nsq[6] =
        _mm256_set_epi64x(729 * nv, 676 * nv, 625 * nv, 576 * nv);
    ctx->nsq[7] = _mm256_set_epi64x(s, s, 841 * nv, 784 * nv);
}

static inline int32_t R_decide_u_ceil(int64_t t, const irs_bdry_ctx *ctx,
                                      int64_t u_ceil)
{
    const __m256i vz = _mm256_setzero_si256();
    int64_t flagmask = (int64_t)ct_barrier_u64((uint64_t)((t - 1) >> 63));
    int64_t t_abs = (t ^ flagmask) - flagmask; /* ct: no branch */
    __m256i vt2 = _mm256_set1_epi64x(-2 * t_abs);
    __m256i vt4 = _mm256_add_epi64(vt2, vt2);
    __m256i vt8 = _mm256_add_epi64(vt4, vt4);
    __m256i vt16 = _mm256_add_epi64(vt8, vt8);
    __m256i vt32 = _mm256_add_epi64(vt16, vt16);
    __m256i q0 = _mm256_add_epi64(_mm256_blend_epi32(vz, vt2, 0xCC),
                                  _mm256_blend_epi32(vz, vt4, 0xF0));
    __m256i q1 = _mm256_add_epi64(q0, vt8);
    __m256i q2 = _mm256_add_epi64(q0, vt16);
    __m256i q3 = _mm256_add_epi64(q1, vt16);
    __m256i q4 = _mm256_add_epi64(q0, vt32);
    __m256i q5 = _mm256_add_epi64(q1, vt32);
    __m256i q6 = _mm256_add_epi64(q2, vt32);
    __m256i q7 = _mm256_add_epi64(q3, vt32);
    __m256i vu = _mm256_set1_epi64x(u_ceil - 1);

    __m256i c0 = _mm256_cmpgt_epi64(_mm256_add_epi64(q0, ctx->nsq[0]), vu);
    __m256i c1 = _mm256_cmpgt_epi64(_mm256_add_epi64(q1, ctx->nsq[1]), vu);
    __m256i c2 = _mm256_cmpgt_epi64(_mm256_add_epi64(q2, ctx->nsq[2]), vu);
    __m256i c3 = _mm256_cmpgt_epi64(_mm256_add_epi64(q3, ctx->nsq[3]), vu);
    __m256i c4 = _mm256_cmpgt_epi64(_mm256_add_epi64(q4, ctx->nsq[4]), vu);
    __m256i c5 = _mm256_cmpgt_epi64(_mm256_add_epi64(q5, ctx->nsq[5]), vu);
    __m256i c6 = _mm256_cmpgt_epi64(_mm256_add_epi64(q6, ctx->nsq[6]), vu);
    __m256i c7 = _mm256_cmpgt_epi64(_mm256_add_epi64(q7, ctx->nsq[7]), vu);

    __m256i xr =
        _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(c0, c1),
                                          _mm256_xor_si256(c2, c3)),
                         _mm256_xor_si256(_mm256_xor_si256(c4, c5),
                                          _mm256_xor_si256(c6, c7)));
    uint32_t msk = (uint32_t)_mm256_movemask_pd(_mm256_castsi256_pd(xr));
    /* ct: no branch */
    uint32_t hit = ct_barrier_u32((uint32_t)_mm_popcnt_u32(msk) & 1u);
    return (int32_t)((((int64_t)hit + hit - 1) ^ flagmask) - flagmask);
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

    flagmask = (int64_t)ct_barrier_u64(
        (uint64_t)((t - 1) >> 63)); /* -1 iff t <= 0, else 0 */
    t = (t ^ flagmask) - flagmask;  /* |t| (now t > 0) */

    flag64 = -1;
    for (i = 0; i < IRS_BDRY; ++i) {
        int64_t two_i1 = (int64_t)(2u * i + 1u);
        int64_t four_i = (int64_t)(4u * i);
        int64_t lo = -2 * two_i1 * t - two_i1 * two_i1 * V;
        int64_t hi = -four_i * t - (int64_t)(4u * i * i) * V;
        uint64_t c_lo = ((uint64_t)(lo - u_ceil)) >> 63;
        uint64_t c_hi = 1u ^ (((uint64_t)(hi - u_ceil)) >> 63);
        uint64_t cond = ct_mask_u64(c_lo & c_hi); /* ct: no branch */
        flag64 = (int64_t)(((uint64_t)flag64 & ~cond) |
                           (UINT64_C(1) & cond)); /* ct: no branch */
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
    unsigned cnt = 0, s;
    /* Support of the public challenge c in ascending order. */
    unsigned short jl[N + IRS_JL_SLACK];
#if defined(SHUTTLE_IRS_SIMD)
    struct {
        irs_state st;
        irs_bdry_ctx bdry;
        int64_t u_ceil[TAU];
        int64_t dot[IRS_BLK];
        int64_t cross;
        int64_t V;
        int32_t ev[IRS_BLK];
    } __attribute__((aligned(64))) ws;
    /* Window offsets (N - j) of the previous and the current block; the
     * first pass reads no previous block. */
    unsigned op[IRS_BLK] = {N, N}, on[IRS_BLK];

    cnt = irs_collect_jl(jl, c);
    if (cnt == 0u) {
        memmove(z, y, KVEC * sizeof(poly));
        return;
    }
    ws.ev[0] = 1;
    ws.ev[1] = 1;
    irs_decode_u_ceil_batch(ws.u_ceil, coins, cnt);
    ws.V = irs_state_load_norm2(&ws.st, y, sk_tilde);
    irs_bdry_init(&ws.bdry, ws.V);
    for (s = 0; s < cnt; s += IRS_BLK) {
        unsigned m;
        int64_t t1;
        /* A step past cnt gets a valid dummy window. */
        for (m = 0; m < IRS_BLK; ++m)
            on[m] = (s + m < cnt) ? N - jl[s + m] : N;
        if (s == 0)
            irs_block_pass(&ws.st, NULL, 0, 0, op, ws.ev, 1, on, ws.dot,
                           &ws.cross);
        else
            irs_block_pass(&ws.st, NULL, 0, 2, op, ws.ev, 1, on, ws.dot,
                           &ws.cross);
        ws.ev[0] = R_decide_u_ceil(ws.dot[0], &ws.bdry, ws.u_ceil[s]);
        t1 = ws.dot[1] - (int64_t)ws.ev[0] * ws.cross;
        ws.ev[1] = (s + 1 < cnt)
                       ? R_decide_u_ceil(t1, &ws.bdry, ws.u_ceil[s + 1])
                       : 1;
        for (m = 0; m < IRS_BLK; ++m)
            op[m] = on[m];
    }
    /* cnt is public: an odd count leaves one step in the last block. */
    if (cnt & 1u)
        irs_block_pass(&ws.st, z, 0, 1, op, ws.ev, 0, on, ws.dot,
                       &ws.cross);
    else
        irs_block_pass(&ws.st, z, 0, 2, op, ws.ev, 0, on, ws.dot,
                       &ws.cross);
    shuttle_zeroize(&ws, sizeof(ws));
#else
    struct {
        irs_state st;
        int64_t V;
        int64_t t;
        sampler_u_res ell;
        int32_t e;
    } ws;
    unsigned j;
    /* Byte cursor into coins; advances by 18 per transition. */
    size_t cur = 0;

    /* V = <sk_tilde, sk_tilde>, computed ONCE (isometry). */
    ws.V = sk_tilde_norm2(sk_tilde);

    /*
     * Strict ascending traversal of the indices j with c[j] == 1.  c is
     * PUBLIC, so the branch that collects them is a whitelisted
     * public-data branch (irs.h leakage note).
     */
    for (j = 0; j < N; ++j)
        if (c->coeffs[j] == 1)
            jl[cnt++] = (unsigned short)j;
    irs_state_load(&ws.st, y, sk_tilde);
    ws.t = (cnt > 0) ? irs_dot(&ws.st, jl[0]) : 0;
    for (s = 0; s < cnt; ++s) {
        ws.ell = sampler_u_decode(coins + cur, coins + cur + 10);
        ws.e = R_decide(ws.t, ws.V, ws.ell);
        cur += IRS_BLOCK_BYTES;
        ws.t = irs_update_dot(&ws.st, jl[s], ws.e,
                              (s + 1 < cnt) ? jl[s + 1] : N);
    }
    irs_state_store(z, &ws.st);
    shuttle_zeroize(&ws, sizeof(ws));
#endif
}

#if defined(SHUTTLE_IRS_SIMD) && !defined(__AVX512F__)
#    if SHUTTLE_MODE != 512
/*
 * Sign-path RejectSample specialization for modes 128 and 256:
 * sk_full[0] = 1, so sk_tilde[0] = ALPHA_1 * 1 and sk_tilde[0] * X^j has
 * a single nonzero entry +ALPHA_1 at coefficient j (0 <= j < N), with zero
 * cross inner product between distinct challenge indices on component 0.
 * Evaluates component 0 in O(1) scalar arithmetic and runs irs_block_pass
 * only over components 1..KVEC-1.
 */
void reject_sample_sign_blk(const uint8_t coins[IRS_COIN_BYTES],
                            poly z[KVEC], const poly y[KVEC],
                            const poly *c, const poly sk_full[KVEC])
{
    struct {
        irs_state st;
        irs_bdry_ctx bdry;
        int64_t u_ceil[TAU];
        int64_t dot[IRS_BLK];
        int64_t cross;
        int64_t V;
        int32_t ev[IRS_BLK];
    } __attribute__((aligned(64))) ws;
    unsigned cnt = 0, s, comp, k;
    unsigned short jl[N + IRS_JL_SLACK];
    unsigned op[IRS_BLK] = {N, N}, on[IRS_BLK];
    const __m256i vz = _mm256_setzero_si256();

    memmove(&z[0], &y[0], sizeof(poly));
    cnt = irs_collect_jl(jl, c);
    if (cnt == 0u) {
        memmove(&z[1], &y[1], (KVEC - 1) * sizeof(poly));
        return;
    }
    ws.V = (int64_t)ALPHA_1 * ALPHA_1;
    ws.ev[0] = 1;
    ws.ev[1] = 1;
    irs_decode_u_ceil_batch(ws.u_ceil, coins, cnt);

    {
        __m256i vacc = vz;
        for (comp = 1; comp < KVEC; ++comp) {
            const __m256i valpha = _mm256_set1_epi16(
                (comp < 1u + (unsigned)ELL) ? (int16_t)ALPHA_S
                                            : (int16_t)ALPHA_E);
            for (k = 0; k < N; k += 2 * IRS_VEC) {
                __m256i y0 = _mm256_permute4x64_epi64(
                    _mm256_packs_epi32(
                        _mm256_loadu_si256(
                            (const __m256i *)&y[comp].coeffs[k]),
                        _mm256_loadu_si256(
                            (const __m256i *)&y[comp].coeffs[k + 8])),
                    0xD8);
                __m256i y1 = _mm256_permute4x64_epi64(
                    _mm256_packs_epi32(
                        _mm256_loadu_si256(
                            (const __m256i *)&y[comp].coeffs[k + 16]),
                        _mm256_loadu_si256(
                            (const __m256i *)&y[comp].coeffs[k + 24])),
                    0xD8);
                _mm256_store_si256((__m256i *)(ws.st.row[comp].z + k), y0);
                _mm256_store_si256(
                    (__m256i *)(ws.st.row[comp].z + k + IRS_VEC), y1);

                __m256i s0 = _mm256_mullo_epi16(
                    _mm256_permute4x64_epi64(
                        _mm256_packs_epi32(
                            _mm256_loadu_si256(
                                (const __m256i *)&sk_full[comp].coeffs[k]),
                            _mm256_loadu_si256(
                                (const __m256i *)&sk_full[comp]
                                    .coeffs[k + 8])),
                        0xD8),
                    valpha);
                __m256i s1 = _mm256_mullo_epi16(
                    _mm256_permute4x64_epi64(
                        _mm256_packs_epi32(
                            _mm256_loadu_si256(
                                (const __m256i *)&sk_full[comp]
                                    .coeffs[k + 16]),
                            _mm256_loadu_si256(
                                (const __m256i *)&sk_full[comp]
                                    .coeffs[k + 24])),
                        0xD8),
                    valpha);
                _mm256_store_si256(
                    (__m256i *)(ws.st.row[comp].ext + N + k), s0);
                _mm256_store_si256(
                    (__m256i *)(ws.st.row[comp].ext + N + k + IRS_VEC),
                    s1);
                _mm256_store_si256((__m256i *)(ws.st.row[comp].ext + k),
                                   _mm256_sub_epi16(vz, s0));
                _mm256_store_si256(
                    (__m256i *)(ws.st.row[comp].ext + k + IRS_VEC),
                    _mm256_sub_epi16(vz, s1));
                vacc = irs_dot_acc(vacc, s0, s0);
                vacc = irs_dot_acc(vacc, s1, s1);
            }
        }
        ws.V += irs_hsum64(vacc);
    }

    irs_bdry_init(&ws.bdry, ws.V);
    for (s = 0; s < cnt; s += IRS_BLK) {
        unsigned m;
        int64_t t1;
        for (m = 0; m < IRS_BLK; ++m)
            on[m] = (s + m < cnt) ? N - jl[s + m] : N;
        if (s == 0)
            irs_block_pass(&ws.st, NULL, 1, 0, op, ws.ev, 1, on, ws.dot,
                           &ws.cross);
        else
            irs_block_pass(&ws.st, NULL, 1, 2, op, ws.ev, 1, on, ws.dot,
                           &ws.cross);
        ws.dot[0] += (int64_t)ALPHA_1 * (int64_t)z[0].coeffs[jl[s]];
        if (s + 1 < cnt)
            ws.dot[1] +=
                (int64_t)ALPHA_1 * (int64_t)z[0].coeffs[jl[s + 1]];
        ws.ev[0] = R_decide_u_ceil(ws.dot[0], &ws.bdry, ws.u_ceil[s]);
        z[0].coeffs[jl[s]] -=
            (int32_t)ALPHA_1 * (int32_t)ct_barrier_u32((uint32_t)ws.ev[0]);
        t1 = ws.dot[1] - (int64_t)ws.ev[0] * ws.cross;
        if (s + 1 < cnt) {
            ws.ev[1] = R_decide_u_ceil(t1, &ws.bdry, ws.u_ceil[s + 1]);
            z[0].coeffs[jl[s + 1]] -=
                (int32_t)ALPHA_1 *
                (int32_t)ct_barrier_u32((uint32_t)ws.ev[1]);
        } else {
            ws.ev[1] = 1;
        }
        for (m = 0; m < IRS_BLK; ++m)
            op[m] = on[m];
    }
    if (cnt & 1u)
        irs_block_pass(&ws.st, z, 1, 1, op, ws.ev, 0, on, ws.dot,
                       &ws.cross);
    else
        irs_block_pass(&ws.st, z, 1, 2, op, ws.ev, 0, on, ws.dot,
                       &ws.cross);
    shuttle_zeroize(&ws.st.row[1], sizeof(ws) - sizeof(ws.st.row[0]));
}
#    else
/*
 * Decoupled Sign-path RejectSample decision kernel for mode 512:
 *   1. Uses precomputed sk_corr[d] = <sk_tilde, sk_tilde * X^d>
 * (sk_corr[0] = V) to decouple the tau inner products from intermediate z
 * updates.
 *   2. Computes D[s] = <y, sk_tilde * X^{j_s}> component-by-component in
 *      6 KiB L1-resident working sets via 12-way read-only vpmaddwd
 * passes, evaluating component 0 (sk_tilde[0] = ALPHA_1 * 1) in O(1) per
 * step.
 *   3. Solves the tau sequential transitions via forward-accumulated
 *      delta[u] = sum_{r<u} e_r * sk_corr[j_u - j_r] and XOR-parity
 *      R_decide_u_ceil, returning the public support jl[0..cnt) and secret
 *      signs ev[0..cnt) in {-1, +1}.
 */
_Static_assert(TAU <= 128, "IRS scratch arrays assume TAU <= 128");

static inline void irs_hsum32_x12(int32_t out[12], __m256i a0, __m256i a1,
                                  __m256i a2, __m256i a3, __m256i a4,
                                  __m256i a5, __m256i a6, __m256i a7,
                                  __m256i a8, __m256i a9, __m256i a10,
                                  __m256i a11)
{
    __m256i t01 = _mm256_hadd_epi32(a0, a1);
    __m256i t23 = _mm256_hadd_epi32(a2, a3);
    __m256i t0123 = _mm256_hadd_epi32(t01, t23);
    __m128i s0 = _mm_add_epi32(_mm256_castsi256_si128(t0123),
                               _mm256_extracti128_si256(t0123, 1));
    _mm_storeu_si128((__m128i *)&out[0], s0);

    __m256i t45 = _mm256_hadd_epi32(a4, a5);
    __m256i t67 = _mm256_hadd_epi32(a6, a7);
    __m256i t4567 = _mm256_hadd_epi32(t45, t67);
    __m128i s1 = _mm_add_epi32(_mm256_castsi256_si128(t4567),
                               _mm256_extracti128_si256(t4567, 1));
    _mm_storeu_si128((__m128i *)&out[4], s1);

    __m256i t89 = _mm256_hadd_epi32(a8, a9);
    __m256i tab = _mm256_hadd_epi32(a10, a11);
    __m256i t89ab = _mm256_hadd_epi32(t89, tab);
    __m128i s2 = _mm_add_epi32(_mm256_castsi256_si128(t89ab),
                               _mm256_extracti128_si256(t89ab, 1));
    _mm_storeu_si128((__m128i *)&out[8], s2);
}

unsigned int reject_sample_sign_ev(const uint8_t coins[IRS_COIN_BYTES],
                                   int16_t ev_out[TAU],
                                   unsigned short jl_out[N],
                                   const poly y[KVEC], const poly *c,
                                   const poly sk_full[KVEC],
                                   const int32_t sk_corr[N])
{
    struct {
        int16_t yi[N];
        int16_t ext16[2 * N];
        int64_t D[128];
        int64_t u_ceil[128];
        int32_t delta[128];
        int32_t hs[12];
        irs_bdry_ctx bdry;
    } __attribute__((aligned(32))) ws;
    unsigned cnt, s, comp, k;
    const __m256i vz = _mm256_setzero_si256();

    cnt = irs_collect_jl(jl_out, c);
    if (cnt == 0u)
        return 0u;

    irs_decode_u_ceil_batch(ws.u_ceil, coins, cnt);
    irs_bdry_init(&ws.bdry, (int64_t)sk_corr[0]);

    for (s = 0; s < cnt; ++s) {
        size_t idx = jl_out[s];
        __asm__("" : "+r"(idx));
        ws.D[s] = (int64_t)ALPHA_1 * (int64_t)y[0].coeffs[idx];
    }

    for (comp = 1; comp < KVEC; ++comp) {
        const int64_t alpha = (comp < 1u + (unsigned)ELL)
                                  ? (int64_t)ALPHA_S
                                  : (int64_t)ALPHA_E;

        for (k = 0; k < N; k += 32) {
            __m256i y0 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&y[comp].coeffs[k]),
                    _mm256_loadu_si256(
                        (const __m256i *)&y[comp].coeffs[k + 8])),
                0xD8);
            __m256i y1 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&y[comp].coeffs[k + 16]),
                    _mm256_loadu_si256(
                        (const __m256i *)&y[comp].coeffs[k + 24])),
                0xD8);
            _mm256_store_si256((__m256i *)(ws.yi + k), y0);
            _mm256_store_si256((__m256i *)(ws.yi + k + 16), y1);

            __m256i s0 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_full[comp].coeffs[k]),
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_full[comp].coeffs[k + 8])),
                0xD8);
            __m256i s1 = _mm256_permute4x64_epi64(
                _mm256_packs_epi32(
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_full[comp].coeffs[k + 16]),
                    _mm256_loadu_si256(
                        (const __m256i *)&sk_full[comp].coeffs[k + 24])),
                0xD8);
            _mm256_store_si256((__m256i *)(ws.ext16 + N + k), s0);
            _mm256_store_si256((__m256i *)(ws.ext16 + N + k + 16), s1);
            _mm256_store_si256((__m256i *)(ws.ext16 + k),
                               _mm256_sub_epi16(vz, s0));
            _mm256_store_si256((__m256i *)(ws.ext16 + k + 16),
                               _mm256_sub_epi16(vz, s1));
        }

        for (s = 0; s < cnt; s += 12u) {
            const int16_t *w0 =
                ws.ext16 + ((s + 0u < cnt) ? (N - jl_out[s + 0u]) : N);
            const int16_t *w1 =
                ws.ext16 + ((s + 1u < cnt) ? (N - jl_out[s + 1u]) : N);
            const int16_t *w2 =
                ws.ext16 + ((s + 2u < cnt) ? (N - jl_out[s + 2u]) : N);
            const int16_t *w3 =
                ws.ext16 + ((s + 3u < cnt) ? (N - jl_out[s + 3u]) : N);
            const int16_t *w4 =
                ws.ext16 + ((s + 4u < cnt) ? (N - jl_out[s + 4u]) : N);
            const int16_t *w5 =
                ws.ext16 + ((s + 5u < cnt) ? (N - jl_out[s + 5u]) : N);
            const int16_t *w6 =
                ws.ext16 + ((s + 6u < cnt) ? (N - jl_out[s + 6u]) : N);
            const int16_t *w7 =
                ws.ext16 + ((s + 7u < cnt) ? (N - jl_out[s + 7u]) : N);
            const int16_t *w8 =
                ws.ext16 + ((s + 8u < cnt) ? (N - jl_out[s + 8u]) : N);
            const int16_t *w9 =
                ws.ext16 + ((s + 9u < cnt) ? (N - jl_out[s + 9u]) : N);
            const int16_t *w10 =
                ws.ext16 + ((s + 10u < cnt) ? (N - jl_out[s + 10u]) : N);
            const int16_t *w11 =
                ws.ext16 + ((s + 11u < cnt) ? (N - jl_out[s + 11u]) : N);
            __m256i a0 = vz, a1 = vz, a2 = vz, a3 = vz, a4 = vz, a5 = vz;
            __m256i a6 = vz, a7 = vz, a8 = vz, a9 = vz, a10 = vz, a11 = vz;
            unsigned m;

            for (k = 0; k < N; k += 16) {
                __m256i yk =
                    _mm256_load_si256((const __m256i *)(ws.yi + k));
                a0 = irs_dot_acc(
                    a0, yk, _mm256_loadu_si256((const __m256i *)(w0 + k)));
                a1 = irs_dot_acc(
                    a1, yk, _mm256_loadu_si256((const __m256i *)(w1 + k)));
                a2 = irs_dot_acc(
                    a2, yk, _mm256_loadu_si256((const __m256i *)(w2 + k)));
                a3 = irs_dot_acc(
                    a3, yk, _mm256_loadu_si256((const __m256i *)(w3 + k)));
                a4 = irs_dot_acc(
                    a4, yk, _mm256_loadu_si256((const __m256i *)(w4 + k)));
                a5 = irs_dot_acc(
                    a5, yk, _mm256_loadu_si256((const __m256i *)(w5 + k)));
                a6 = irs_dot_acc(
                    a6, yk, _mm256_loadu_si256((const __m256i *)(w6 + k)));
                a7 = irs_dot_acc(
                    a7, yk, _mm256_loadu_si256((const __m256i *)(w7 + k)));
                a8 = irs_dot_acc(
                    a8, yk, _mm256_loadu_si256((const __m256i *)(w8 + k)));
                a9 = irs_dot_acc(
                    a9, yk, _mm256_loadu_si256((const __m256i *)(w9 + k)));
                a10 = irs_dot_acc(
                    a10, yk,
                    _mm256_loadu_si256((const __m256i *)(w10 + k)));
                a11 = irs_dot_acc(
                    a11, yk,
                    _mm256_loadu_si256((const __m256i *)(w11 + k)));
                __asm__(""
                        : "+x"(a0), "+x"(a1), "+x"(a2), "+x"(a3), "+x"(a4),
                          "+x"(a5));
                __asm__(""
                        : "+x"(a6), "+x"(a7), "+x"(a8), "+x"(a9),
                          "+x"(a10), "+x"(a11));
            }
            irs_hsum32_x12(ws.hs, a0, a1, a2, a3, a4, a5, a6, a7, a8, a9,
                           a10, a11);
            for (m = 0; m < 12u && s + m < cnt; ++m)
                ws.D[s + m] += alpha * (int64_t)ws.hs[m];
        }
    }

    memset(ws.delta, 0, cnt * sizeof(ws.delta[0]));
    for (s = 0; s < cnt; ++s) {
        int64_t t = ws.D[s] - (int64_t)ws.delta[s];
        int32_t e = (int32_t)ct_barrier_u32(
            (uint32_t)R_decide_u_ceil(t, &ws.bdry, ws.u_ceil[s]));
        int32_t m = e >> 31; /* ct: no branch; 0 if +1, -1 if -1 */
        unsigned u;
        ev_out[s] = (int16_t)e;
        for (u = s + 1u; u < cnt; ++u) {
            size_t idx = (size_t)(jl_out[u] - jl_out[s]);
            int32_t cval;
            __asm__("" : "+r"(idx));
            cval = sk_corr[idx];
            ws.delta[u] += (cval ^ m) - m;
        }
    }

    shuttle_zeroize(&ws, sizeof(ws));
    return cnt;
}
#    endif
#endif /* SHUTTLE_IRS_SIMD && !__AVX512F__ */

#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic pop
#endif
