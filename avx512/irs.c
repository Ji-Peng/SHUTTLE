/*
 * irs.c -- SHUTTLE RejectSample / R reference (scalar, integer-only, CT).
 *
 * The rejection-free inner masking transition (Algorithms alg:RejectSample
 * and alg:Ryv).  See irs.h for the full contract: the fresh 0x09||seed_y
 * context, the ascending-j traversal, the base-2->ln multiply by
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
 * IRS needs EXACTLY tau*18 bytes off the 0x09||seed_y stream
 * (756/1044/2070 for SHUTTLE-128/256/512), DETERMINISTIC and PUBLIC in
 * length.
 *
 * Schedule: draw the WHOLE tau*18-byte buffer in ONE xof256_squeeze, then
 * decode each transition's 18-byte slice (ascending j) via
 * sampler_u_decode. This replaces the old per-transition two-squeeze (10
 * then 8) structure.
 *
 *  - Under SHA3_MODE the Keccak squeeze is a continuous rate-buffered
 *    stream, so the bulk tau*18 squeeze is BYTE-IDENTICAL to tau pairs of
 *    (squeeze 10, squeeze 8): the SHA3 IRS KAT is UNCHANGED by this
 * change.
 *  - Under NGCC_MODE each xof256_squeeze is one SM3 Hash-DRBG generate (a
 *    full SM3 block round + a 55-byte state update); the old path did
 * tau*2 generates (32 B produced / 18 used per transition, 44% waste), the
 * new path does ONE generate of ceil(tau*18/32) blocks (no per-transition
 *    state update, ~no waste).  The byte stream therefore CHANGES -- the
 *    NGCC IRS KAT is RE-RECORDED (authorized).
 *
 * The avx2/avx512 backends fill the SAME tau*18 buffer N-way and
 * BYTE-EXACT to this scalar bulk squeeze (see irs_bulk_fill below).
 */
#define IRS_BLOCK_BYTES 18 /* 10 exponent + 8 mantissa */
#define IRS_BULK_BYTES ((size_t)TAU * IRS_BLOCK_BYTES)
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

/* Constant-time big-endian byte-array increment, matching sm3xof.c. */
static void irs_inc_bn(unsigned char *bn, size_t len)
{
    /* The carry runs over every byte: an early exit would make the run
     * time depend on the secret counter value. */
    unsigned int carry = 1u;
    for (; len != 0; len--) {
        unsigned int s = (unsigned int)bn[len - 1] + carry;
        bn[len - 1] = (unsigned char)(s & 0xFFU);
        carry = s >> 8;
    }
}

/* Four-way big-number add bn1 <- bn1 + bn2 + bn3 + bn4 (mod 2^(8*len)),
 * matching sm3xof.c (the single per-squeeze state update). */
static void irs_plus_bn(unsigned char *bn1, const unsigned char *bn2,
                        const unsigned char *bn3, const unsigned char *bn4,
                        size_t len)
{
    unsigned int carry = 0;
    for (; len != 0; len--) {
        unsigned int sum = (unsigned int)bn1[len - 1] + bn2[len - 1] +
                           bn3[len - 1] + bn4[len - 1] + carry;
        carry = sum >> 8;
        bn1[len - 1] = (unsigned char)(sum & 0xFFU);
    }
}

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
    unsigned char padded_V[1 + SM3XOF_SEEDLEN];
    unsigned char H[SM3XOF_SEEDLEN];
    size_t i, b, off;

    /* Build the m messages V+i (55 bytes each). */
    memcpy(data[0], sx->V, SM3XOF_SEEDLEN);
    for (i = 1; i < m; i++) {
        memcpy(data[i], data[i - 1], SM3XOF_SEEDLEN);
        irs_inc_bn(data[i], SM3XOF_SEEDLEN);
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

    /* Single state update: V <- V + SM3(0x03||V) + C + ctr; ctr++. */
    padded_V[0] = 0x03;
    memcpy(padded_V + 1, sx->V, SM3XOF_SEEDLEN);
    {
        const unsigned char *m1[IRS_SM3_NWAY];
        unsigned char *d1[IRS_SM3_NWAY];
        unsigned k;
        for (k = 0; k < IRS_SM3_NWAY; k++) {
            m1[k] = padded_V;
            d1[k] = dgst[k % m];
        }
        irs_sm3hash_nway(m1, (unsigned long long)(1 + SM3XOF_SEEDLEN) * 8,
                         d1);
    }
    memset(H, 0, sizeof(H));
    memcpy(H + (SM3XOF_SEEDLEN - IRS_SM3_OUTLEN), dgst[0], IRS_SM3_OUTLEN);
    irs_plus_bn(sx->V, H, sx->C, sx->ctr, SM3XOF_SEEDLEN);
    irs_inc_bn(sx->ctr, SM3XOF_SEEDLEN);
    shuttle_zeroize(data, sizeof(data));
    shuttle_zeroize(dgst, sizeof(dgst));
    shuttle_zeroize(padded_V, sizeof(padded_V));
    shuttle_zeroize(H, sizeof(H));
}
#endif /* IRS_NWAY_BULK */

/* Fill the tau*18 IRS PRNG buffer.  Scalar/SHA3: one xof256_squeeze.  NGCC
 * avx2/avx512: the N-way bulk DRBG generate (byte-exact to the scalar). */
static void irs_bulk_fill(xof_ctx *ctx, uint8_t *buf, size_t L)
{
#if defined(IRS_NWAY_BULK)
    irs_bulk_fill_nway(ctx, buf, L);
#else
    xof256_squeeze(ctx, buf, L);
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

#if defined(SHUTTLE_IRS_SIMD)
/* ===================================================================== *
 *  int16 SIMD transition kernels (same interface as the scalar ones)  *
 * ===================================================================== *
 *
 * Working state, per component i (N is a multiple of 32, so every loop
 * below covers whole vectors):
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
#        define irs_load(p) _mm512_loadu_si512((const void *)(p))
#        define irs_store(p, v) _mm512_storeu_si512((void *)(p), (v))
#        define irs_set1(x) _mm512_set1_epi16(x)
#        define irs_zero() _mm512_setzero_si512()
#        define irs_xor(a, b) _mm512_xor_si512((a), (b))
#        define irs_sub16(a, b) _mm512_sub_epi16((a), (b))
#        define irs_add32(a, b) _mm512_add_epi32((a), (b))
#        define irs_madd(a, b) _mm512_madd_epi16((a), (b))
static int32_t irs_hsum32(irs_vec v)
{
    return (int32_t)_mm512_reduce_add_epi32(v);
}
#    else
#        define IRS_VEC 16
typedef __m256i irs_vec;
#        define irs_load(p) _mm256_loadu_si256((const __m256i *)(p))
#        define irs_store(p, v) _mm256_storeu_si256((__m256i *)(p), (v))
#        define irs_set1(x) _mm256_set1_epi16(x)
#        define irs_zero() _mm256_setzero_si256()
#        define irs_xor(a, b) _mm256_xor_si256((a), (b))
#        define irs_sub16(a, b) _mm256_sub_epi16((a), (b))
#        define irs_add32(a, b) _mm256_add_epi32((a), (b))
#        define irs_madd(a, b) _mm256_madd_epi16((a), (b))
static int32_t irs_hsum32(irs_vec v)
{
    __m128i s = _mm_add_epi32(_mm256_castsi256_si128(v),
                              _mm256_extracti128_si256(v, 1));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, 0x4E));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, 0xB1));
    return (int32_t)_mm_cvtsi128_si32(s);
}
#    endif
_Static_assert(N % IRS_VEC == 0, "N is a whole number of int16 vectors");

/* 64-byte alignment keeps every z16 row access inside whole cache lines
 * (the window loads at public offsets are unaligned by design). */
typedef struct {
    int16_t z[KVEC][N];
    int16_t ext[KVEC][2 * N];
} __attribute__((aligned(64))) irs_state;

/* Load z16 = y and the window tables from sk_tilde (int16 exact by the
 * value ranges above). */
static void irs_state_load(irs_state *st, const poly y[KVEC],
                           const poly sk_tilde[KVEC])
{
    unsigned i, k;
    for (i = 0; i < KVEC; ++i)
        for (k = 0; k < N; ++k) {
            int16_t s = (int16_t)sk_tilde[i].coeffs[k];
            st->z[i][k] = (int16_t)y[i].coeffs[k];
            st->ext[i][k] = (int16_t)-s;
            st->ext[i][N + k] = s;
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

/* t = <z16, sk_tilde . X^j>. */
static int64_t irs_dot(const irs_state *st, unsigned int j)
{
    int64_t acc = 0;
    unsigned i, k;
    for (i = 0; i < KVEC; ++i) {
        const int16_t *z = st->z[i];
        const int16_t *w = st->ext[i] + (N - j);
        irs_vec a = irs_zero();
        for (k = 0; k < N; k += IRS_VEC)
            a = irs_add32(a, irs_madd(irs_load(z + k), irs_load(w + k)));
        acc += irs_hsum32(a);
    }
    return acc;
}

/* z16 <- z16 - e * (sk_tilde . X^jp) for e in {-1,+1}; if jn < N, also
 * return t = <z16_new, sk_tilde . X^jn> from the same pass (jn == N skips
 * the inner product and returns 0).  The secret sign e enters only as the
 * mask m (0 for e = +1, all-ones for e = -1): e*w = (w ^ m) - m. */
static int64_t irs_update_dot(irs_state *st, unsigned int jp, int32_t e,
                              unsigned int jn)
{
    const irs_vec m = irs_set1((int16_t)(0u - ((uint32_t)e >> 31)));
    int64_t acc = 0;
    unsigned i, k;
    for (i = 0; i < KVEC; ++i) {
        int16_t *z = st->z[i];
        const int16_t *wp = st->ext[i] + (N - jp);
        /* jn is public: the branch leaks nothing. */
        if (jn < N) {
            const int16_t *wn = st->ext[i] + (N - jn);
            irs_vec a = irs_zero();
            for (k = 0; k < N; k += IRS_VEC) {
                irs_vec d = irs_sub16(irs_xor(irs_load(wp + k), m), m);
                irs_vec zk = irs_sub16(irs_load(z + k), d);
                irs_store(z + k, zk);
                a = irs_add32(a, irs_madd(zk, irs_load(wn + k)));
            }
            acc += irs_hsum32(a);
        } else {
            for (k = 0; k < N; k += IRS_VEC) {
                irs_vec d = irs_sub16(irs_xor(irs_load(wp + k), m), m);
                irs_store(z + k, irs_sub16(irs_load(z + k), d));
            }
        }
    }
    return acc;
}
#else  /* scalar kernels, identical to ref */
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

/* ===================================================================== *
 *  One R transition (Algorithm alg:Ryv)                                 *
 * ===================================================================== */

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
    __int128 u = sampler_u_to_u_q44(ell);
    int64_t flagmask; /* sign-normalize: flip iff t <= 0 (spec uses <=) */
    int64_t flag64;
    unsigned i;

    /*
     * Sign-normalize so t > 0.  The spec condition is t <= 0 (inclusive at
     * 0).  flagmask = ((t - 1) >> 63) is all-ones iff (t-1) < 0 iff t <= 0
     * (for in-range t); it MUST flip at t == 0 to match the spec's <=.
     */
    flagmask = (t - 1) >> 63;      /* -1 iff t <= 0, else 0 */
    t = (t ^ flagmask) - flagmask; /* |t| (now t > 0) */

    /*
     * 15 boundary pairs cover the N=29 truncated terms m=0..28.  Pair i
     * tests lo = -2(2i+1)t - (2i+1)^2 V   (the m=2i+1 side) hi = -4 i t -
     * 4 i^2 V        (the m=2i   side) and sets flag=1 iff (lo<<F) < u <=
     * (hi<<F).  At most one i matches, but we run ALL 15 and OR the
     * condition (CT).  flag starts at -1.
     */
    flag64 = -1;
    for (i = 0; i < IRS_BDRY; ++i) {
        int64_t two_i1 = (int64_t)(2u * i + 1u); /* 2i+1 */
        int64_t four_i = (int64_t)(4u * i);      /* 4i   */
        int64_t lo = -2 * two_i1 * t - two_i1 * two_i1 * V;
        int64_t hi = -four_i * t - (int64_t)(4u * i * i) * V;
        /* Scale by 2^R2LN2_QSHIFT with a multiplication: lo and hi are
         * negative, and left-shifting a negative signed value is undefined
         * in C.  The product is the same two's-complement value. */
        __int128 lo_s = (__int128)lo * ((__int128)1 << R2LN2_QSHIFT);
        __int128 hi_s = (__int128)hi * ((__int128)1 << R2LN2_QSHIFT);
        /* cond = (lo_s < u) && (u <= hi_s), as a 0/-1 mask. */
        int64_t c_lo = (int64_t)((lo_s < u) ? 1 : 0);
        int64_t c_hi = (int64_t)((u <= hi_s) ? 1 : 0);
        int64_t cond =
            -(c_lo & c_hi); /* -1 iff in the half-open interval */
        /* flag = cond ? 1 : flag  (branchless select). */
        flag64 = (flag64 & ~cond) | ((int64_t)1 & cond);
    }

    /* e = flag * sigma with sigma = 1 + 2*flagmask in {+1,-1}. */
    return (int32_t)(flag64 * (1 + 2 * flagmask));
}

/* ===================================================================== *
 *  RejectSample (Algorithm alg:RejectSample)                            *
 * ===================================================================== */

void reject_sample(xof_ctx *ctx, poly z[KVEC], const poly y[KVEC],
                   const poly *c, const poly sk_tilde[KVEC])
{
    int64_t V, t;
    unsigned j, cnt = 0, s;
    irs_state st;
    /* Support of the public challenge c in ascending order. */
    unsigned short jl[N];
    /* ONE bulk PRNG buffer for the whole IRS (tau*18 bytes, deterministic
     * and public in length).  Drawn once, sliced 18 bytes per transition.
     */
    uint8_t buf[IRS_BULK_BYTES];
    /* Byte cursor into buf; advances by 18 per transition. */
    size_t cur = 0;

    /* V = <sk_tilde, sk_tilde>, computed ONCE (isometry). */
    V = sk_tilde_norm2(sk_tilde);

    /* Draw the ENTIRE IRS randomness in one shot (single 0x09 ctx). The
     * buffer length tau*18 is PUBLIC (tau is the challenge weight), so the
     * single squeeze is over a data-independent length -- no
     * secret-dependent squeeze count.  Backends fill this N-way and
     * byte-exact (irs_bulk_fill).
     */
    irs_bulk_fill(ctx, buf, IRS_BULK_BYTES);

    /*
     * Strict ascending traversal of the indices j with c[j] == 1.  c is
     * PUBLIC, so the branch that collects them is a whitelisted
     * public-data branch (irs.h leakage note).  Transition s consumes the
     * NEXT 18-byte slice of buf (10 exponent + 8 mantissa), decodes it to
     * ell via sampler_u_decode (no XOF, pure CLZ/mantissa/ApproxLog),
     * decides the signed step e from t = <z, sk_tilde . X^j> and applies
     * z <- z - e * sk_tilde . X^j.  Exactly tau slices are consumed
     * (rejection-free), so the cursor ends at tau*18 == IRS_BULK_BYTES.
     * y may alias z: z is written only after the last transition.
     */
    for (j = 0; j < N; ++j)
        if (c->coeffs[j] == 1)
            jl[cnt++] = (unsigned short)j;
    irs_state_load(&st, y, sk_tilde);
    t = (cnt > 0) ? irs_dot(&st, jl[0]) : 0;
    for (s = 0; s < cnt; ++s) {
        sampler_u_res ell = sampler_u_decode(buf + cur, buf + cur + 10);
        int32_t e = R_decide(t, V, ell);
        cur += IRS_BLOCK_BYTES;
        t = irs_update_dot(&st, jl[s], e, (s + 1 < cnt) ? jl[s + 1] : N);
    }
    irs_state_store(z, &st);
    shuttle_zeroize(&st, sizeof(st));
    shuttle_zeroize(buf, sizeof(buf));
    shuttle_zeroize(ctx, sizeof(*ctx));
}

#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic pop
#endif
