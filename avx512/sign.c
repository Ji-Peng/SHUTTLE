/*
 * sign.c -- KeyGen / Sign / Verify top-level orchestration for SHUTTLE.
 *
 * This file is pure glue: it sequences the subroutines in the
 * EXACT order the spec algorithm blocks mandate (Description.tex KeyGen
 * alg:keygen-internal L416-459, Sign alg:sign-internal L473-547, Verify
 * alg:verify-internal L557-601) and owns the four structurally
 * load-bearing decisions that no subroutine can make for it:
 *
 *   1. The kappa-counter timing.  KeyGen increments kappa BEFORE the
 *      first expansion (first attempt uses kappa=1).  Sign uses the
 * CURRENT kappa to derive seed_y then increments AFTER (first iteration
 * uses kappa=0).  The two have OPPOSITE timing; an off-by-one breaks every
 *      KAT.  Both Sign restart causes (B_v norm fail, sigEncode=bottom)
 *      re-enter the loop with kappa ALREADY advanced -- there is no reset.
 *
 *   2. The derived-matrix asymmetry.  Sign multiplies the FULL matrix
 *        A-hat = [ NTT(2(a-b)+q*j) | 2*A-hat_gen | 2*I_m ]   (width KVEC)
 *      by NTT(y') (length KVEC = 1+ELL+EM).  Verify multiplies the
 * NARROWER A1-hat = [ NTT(2(a-b)+q*j) | 2*A-hat_gen ]          (width
 * Z1LEN) by NTT(z1) (length Z1LEN = 1+ELL); the 2*I_m identity block and
 * the z2 operand are absent because z2 is reconstructed from the hint,
 *      never re-multiplied.  These are wired through TWO distinct
 *      helpers -- mat_mul_2q (signer, KVEC columns + e-block) and
 *      mat_mul_z1_2q (verifier, Z1LEN columns + the -q*c*j correction) --
 *      so the asymmetry is explicit in code, not hidden in a shared
 * helper.
 *
 *   3. The cached-matrix column-0 wiring (THE subtle bit).  The
 *      mat_mul_* helpers compute t_i = -bhat_i . x0 + sum_j Ahat_ij .
 * xs_j, i.e. they put -bhat against the constant slot x0.  The spec's
 * derived matrix column 0 is 2(a_gen - b) + q*j, so to make -bhat_i . x0
 * equal (a_gen - b)_i . x0 we must pass
 *
 *          bhat[i] = NTT( (b[i] - a_gen[i]) mod q )      (NOT NTT(b)!)
 *
 *      Then -bhat_i . x0 = -(b - a_gen)_i . x0 = (a_gen - b)_i . x0,
 * exactly the spec column-0 contribution; the factor 2 and the q*j shift
 * are applied inside the mat_mul lift step.  This is the wiring the
 *      "naive reference will catch a mismatch" note warns about; a sanity
 *      derivation: at the secret, t_0 = (a_gen-b) + A_gen.s + e' and since
 *      b = a_gen + A_gen.s + e' (KeyGen), t_0 = 0, so comY_0 = q*j -- the
 *      KeyGen relation A.[1,s,e']^T == q*j (mod 2q).
 *
 *   4. The challenge-reconstruction-consistency + commitment-parity lemmas
 *      (why Verify recomputes the SAME seed_c).  (a) Commitment-parity
 *      (lem:commitment-parity): A.u == u_0 * j (mod 2) for any u with
 *      leading entry u_0, so LSB(w) = LSB(y'_0) * j on the signer side and
 *      the verifier recovers the low bit as LSB(z0 - c) * j -- only the
 *      FIRST commitment poly carries a nonzero low bit (j kills the rest).
 *      (b) Challenge-consistency (lem:challenge-consistency): the signed
 *      challenge c' recovered by IRS satisfies c' == c (mod 2) (it differs
 *      from c only in the SIGNS of nonzero coefficients), so z0 - c ==
 * y'_0 (mod 2) and w_0' = w_0.  Combined with the hint reconstructing w_h
 *      exactly when ||z2'|| is in-bound, EncodeCom(w_h,w_0') ==
 *      EncodeCom(w_h,w_0), hence seed_c' = seed_c.  An off-by-one in the
 * LSB lift (raw parity vs freeze parity) silently breaks w_0' = w_0
 *      and the signature fails to verify with no other symptom -- which is
 *      why the lift uses RAW coefficient parity, not freeze() parity.
 *      For this same reason the SIGNER reconstructs z2' through the
 * verifier path (use_hint) rather than its own +2*z2 formula, so the value
 * it gates on is byte-identical to what the verifier will reconstruct (the
 * spec deliberately mirrors verification, Description.tex L2541).
 *
 * Raw-packing rationale: -DSIG_RAW selects pack_sig_raw/unpack_sig_raw
 * (fixed-length, never-fail) so the ENTIRE algorithm is proven correct
 * end-to-end without depending on the rANS size question.  The real
 * rANS pack_sig/unpack_sig is wired too (drop -DSIG_RAW); it round-trips
 * identically, only the byte length differs.
 *
 * Constant-time discipline: the ONLY data-dependent
 * branches are the PUBLIC rejection gates -- KeyGen's norm window (over a
 * public key statistic) and Sign's B_v gate / sigEncode-bottom restart
 * (public rejection-sampling outcomes, exactly like ML-DSA's bound check).
 * The squared-norm accumulation, the lift, the hint, and the matrix
 * products are all branchless.  The seed_c compare in Verify is
 * constant-time (ct_bytes_equal).  No floating point, no secret-dependent
 * division.
 */

#include <stdint.h>
#include <string.h>
#if defined(_WIN32)
#    include <bcrypt.h>
#    include <windows.h>
#    ifdef _MSC_VER
#        pragma comment(lib, "bcrypt.lib")
#    endif
#else
#    include <stdio.h>
#endif

#include "api.h" /* crypto_sign_* prototypes (mangled via namespace.h) */
#include "ct.h"
#include "irs.h"
#include "packing.h"
#include "params.h"
#include "poly.h"
#include "poly_ntt.h"
#include "polyvec.h"
#include "rans.h" /* SIG_RAW_PACKED_BYTES / SIG_PACKED_BYTES + ENCODECOM */
#include "reduce.h"
#include "rounding.h"
#include "symmetric.h" /* xof256_init/_squeeze, xof_ctx */
#if defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
    defined(__AVX512F__)
#    include "fips202x8.h"
#endif
#include "test/prof.h" /* PROF_* probes -- all ((void)0) unless PROF_TIME/PROF_RAND */
#include "zeroize.h"

#ifdef SHUTTLE_TEST_MASK_FAULT_HOOK
/* Test-only fault-injection hook invoked immediately after the initial
 * mask gates succeed; never compiled into production or library builds. */
void shuttle_test_post_mask_gate_hook(poly y[KVEC], poly yp[KVEC]);
#endif

#if defined(USE_AVX2_NTT) || defined(USE_AVX512_NTT)
#    define SHUTTLE_SIGN_SIMD 1
#    include "simd_red.h"
void poly_ntt_simd_import(poly16 *a);
#endif

/* Defensive cap on the retry loops.  IRS is rejection-free, so the only
 * aborts are the bounded-probability B_v restart and (rANS path)
 * sigEncode=bottom; the loop terminates with overwhelming probability in a
 * handful of iterations.  The cap guards against a logic bug only and is
 * NOT a spec quantity. */
#ifndef SIGN_MAX_ITER
#    define SIGN_MAX_ITER 1000
#endif

/* EncodeCom over the full commitment VECTOR (EM polys).  The spec packs
 * the vector as PolyToBytes(w_h, d_h) || PolyToBytes(w_0, 1) applied
 * per-component and concatenated -- i.e. ALL w_h polys first, THEN all w_0
 * polys (block order, NOT interleaved).  pack_com is the per-poly
 * primitive (w_h[i] || w_0[i]); we lay the vector out in spec block order
 * here so the encoded transcript is reproducible.  ENCODECOM_VEC_BYTES is
 * the full vector length. */
#define ENCODECOM_VEC_BYTES \
    (EM * POLYWH_PACKEDBYTES + EM * POLYW0_PACKEDBYTES)

static void encode_com_vec(uint8_t *out, const poly comY_h[EM],
                           const poly *comY_0_first)
{
    int i;
    uint8_t *p = out;
    /* w_h block: EM polys, d_h bits each. */
    for (i = 0; i < EM; ++i) {
        poly_to_bytes(p, &comY_h[i], DH_BITS);
        p += POLYWH_PACKEDBYTES;
    }
    /* w_0 block: only poly 0 can carry nonzero bits (j kills slots
     * 1..EM-1, whose 1-bit encodings are identically zero). */
    poly_to_bytes(p, comY_0_first, 1);
    p += POLYW0_PACKEDBYTES;
    if (EM > 1)
        memset(p, 0, (size_t)(EM - 1) * POLYW0_PACKEDBYTES);
}

/* ===================================================================== *
 *  HashPK / HashCh                                                      *
 * ===================================================================== *
 * NGCC_MODE: one XOF call, tag || input.
 *
 * SHA3_MODE: a four-leaf SHAKE256 tree.  The input x (|x| a multiple of 4)
 * is cut into four equal chunks x_0..x_3 and
 *
 *   d_i = SHAKE256(leaf_tag || LE8(i) || x_i, TREE_CV_BYTES)  i = 0..3
 *   out = SHAKE256(root_tag || d_0 || d_1 || d_2 || d_3, outlen)
 *
 * The leaves run as one four-lane SHAKE256 (shake256_lanes4).  The
 * chaining value is 2*lambda bits, capped at 512 bits: SHAKE256's
 * capacity already bounds every output at 2^256 collision resistance, so
 * a longer chaining value would add no strength.  The leaf tags
 * (DS_HASH_PK_LEAF / DS_HASH_CH_LEAF) differ from every other SHAKE256
 * tag, so no leaf input is a root input or any other call's input. */
#if defined(SHA3_MODE)
#    define TREE_CV_BYTES \
        (CHALLENGESEEDBYTES < 64 ? (size_t)CHALLENGESEEDBYTES : (size_t)64)
/* Longest leaf chunk: a quarter of pk or of EncodeCom || mu. */
#    define TREE_PK_CHUNK ((size_t)CRYPTO_PUBLICKEYBYTES / 4)
#    define TREE_CH_CHUNK \
        (((size_t)ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES) / 4)
#    define TREE_MAX_CHUNK \
        (TREE_PK_CHUNK > TREE_CH_CHUNK ? TREE_PK_CHUNK : TREE_CH_CHUNK)
_Static_assert(CRYPTO_PUBLICKEYBYTES % 4 == 0, "pk splits into 4 leaves");
_Static_assert((ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES) % 4 == 0,
               "EncodeCom || mu splits into 4 leaves");

static void tree_hash4(uint8_t *out, size_t outlen, uint8_t root_tag,
                       uint8_t leaf_tag, const uint8_t *x, size_t xlen)
{
    struct {
        uint8_t leaf[SHAKE256_LANES]
                    [2 + TREE_MAX_CHUNK + SHAKE256_LANES_SLACK];
        uint8_t root[1 + SHAKE256_LANES * TREE_CV_BYTES];
        xof_ctx ctx;
    } s;
    uint8_t *dig[SHAKE256_LANES];
    const uint8_t *inp[SHAKE256_LANES];
    const size_t chunk = xlen / 4;
    unsigned i;

    for (i = 0; i < SHAKE256_LANES; i++) {
        s.leaf[i][0] = leaf_tag;
        s.leaf[i][1] = (uint8_t)i;
        memcpy(s.leaf[i] + 2, x + (size_t)i * chunk, chunk);
        memset(s.leaf[i] + 2 + chunk, 0, SHAKE256_LANES_SLACK);
        inp[i] = s.leaf[i];
        dig[i] = s.root + 1 + (size_t)i * TREE_CV_BYTES;
    }
    s.root[0] = root_tag;
    shake256_lanes4(dig, TREE_CV_BYTES, inp, 2 + chunk);
    xof256_init(&s.ctx, s.root, sizeof s.root);
    xof256_squeeze(&s.ctx, out, outlen);
    shuttle_zeroize(&s, sizeof s);
}
#endif

/* tr = HashPK(pk), CHALLENGESEEDBYTES bytes. */
static void hash_pk(uint8_t tr[CHALLENGESEEDBYTES],
                    const uint8_t pk[CRYPTO_PUBLICKEYBYTES])
{
#if defined(SHA3_MODE)
    tree_hash4(tr, CHALLENGESEEDBYTES, DS_HASH_PK, DS_HASH_PK_LEAF, pk,
               CRYPTO_PUBLICKEYBYTES);
#else
    uint8_t pkhash_in[1 + CRYPTO_PUBLICKEYBYTES];
    xof_ctx hctx;
    pkhash_in[0] = DS_HASH_PK;
    memcpy(pkhash_in + 1, pk, CRYPTO_PUBLICKEYBYTES);
    xof256_init(&hctx, pkhash_in, 1 + CRYPTO_PUBLICKEYBYTES);
    xof256_squeeze(&hctx, tr, CHALLENGESEEDBYTES);
#endif
}

/* seed_c = HashCh(EncodeCom(w_h, w_0) || mu).  encbuf[0] is reserved for
 * the tag; encbuf[1..] holds EncodeCom || mu. */
static void hash_ch(
    uint8_t seedC[CHALLENGESEEDBYTES],
    uint8_t encbuf[1 + ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES])
{
#if defined(SHA3_MODE)
    tree_hash4(seedC, CHALLENGESEEDBYTES, DS_HASH_CH, DS_HASH_CH_LEAF,
               encbuf + 1, ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES);
#else
    xof_ctx hctx;
    encbuf[0] = DS_HASH_CH;
    xof256_init(&hctx, encbuf,
                1 + ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES);
    xof256_squeeze(&hctx, seedC, CHALLENGESEEDBYTES);
    shuttle_zeroize(&hctx, sizeof(hctx));
#endif
}

#if defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
    defined(__AVX512F__)
/* Compute HashCh (seedC) and IRS coins together: the four HashCh tree
 * leaves occupy lanes 0..3 and the four IRS coin streams occupy lanes
 * 4..7 of one 8-way Keccak state, cutting 4->2 (128), 5->3 (256) and
 * 8->4 (512) 8-way permutations per signing attempt. */
static void hash_ch_and_irs(
    uint8_t seedC[CHALLENGESEEDBYTES], uint8_t coins[IRS_COIN_BYTES],
    const uint8_t encbuf[1 + ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES],
    const uint8_t seed_y[SECRETSEEDBYTES])
{
    struct {
        uint8_t root[1 + SHAKE256_LANES * TREE_CV_BYTES];
        xof_ctx ctx;
    } s;
    uint8_t *dig[SHAKE256_LANES];
    unsigned i;

    _Static_assert(TREE_CV_BYTES <= SHAKE256_RATE,
                   "HashCh leaf digest must fit one SHAKE256 block");
    _Static_assert(TREE_CH_CHUNK >= SHAKE256_RATE - 2,
                   "HashCh leaf chunk must fill at least block 0");
    _Static_assert((SECRETSEEDBYTES % 8) == 0 &&
                       (3 + SECRETSEEDBYTES) < SHAKE256_RATE,
                   "IRS seed_y input must fit one SHAKE256 block");

    for (i = 0; i < SHAKE256_LANES; i++)
        dig[i] = s.root + 1 + (size_t)i * TREE_CV_BYTES;
    s.root[0] = DS_HASH_CH;
    shake256_hash_ch_and_irs_x8(
        dig, TREE_CV_BYTES, DS_HASH_CH_LEAF, encbuf + 1, TREE_CH_CHUNK,
        coins, IRS_LANE_BYTES, DS_IRS, seed_y, SECRETSEEDBYTES);
    xof256_init(&s.ctx, s.root, sizeof s.root);
    xof256_squeeze(&s.ctx, seedC, CHALLENGESEEDBYTES);
    shuttle_zeroize(&s, sizeof s);
}
#endif

/* ===================================================================== *
 *  Local constant-time + small helpers                                  *
 * ===================================================================== */

/* Constant-time byte-equality: returns 1 iff a[0..len) == b[0..len), 0
 * otherwise, with NO early exit (no timing oracle on the public seed_c).
 * Used for the Verify seed_c' == seed_c compare (defense in depth: both
 * operands are public, but the audit harness scans Verify too). */
static int ct_bytes_equal(const uint8_t *a, const uint8_t *b, size_t len)
{
    uint32_t acc = 0;
    size_t i;
    for (i = 0; i < len; ++i)
        acc |= (uint32_t)(a[i] ^ b[i]);
    /* acc == 0 <=> equal.  For acc in [0,255]: (acc | (0u-acc)) has bit 31
     * set iff acc != 0 (0u-acc borrows into the high bits when acc>0); the
     * >>31 yields 1 iff not-equal, so 1 ^ that yields 1 iff equal. */
    return (int)ct_barrier_u32(
        1u ^ (((acc | (0u - acc)) >> 31) & 1u)); /* ct: no branch */
}

/* Constant-time byte non-zero check: returns 1 iff at least one byte in
 * a[0..len) is non-zero, 0 iff all bytes are zero, without early exit. */
static int ct_bytes_nonzero(const uint8_t *a, size_t len)
{
    uint32_t acc = 0;
    size_t i;
    for (i = 0; i < len; ++i)
        acc |= (uint32_t)a[i];
    return (int)ct_is_nonzero_u32(acc);
}

/* Set v to the constant polynomial "1" (coeff 0 = 1, all others 0).  This
 * is the leading slot of the full secret vector sk_full = [1, s, e']^T
 * (the "constant 1" of the spec), the multiplicative identity of R. */
static void poly_set_one(poly *v)
{
    memset(v, 0, sizeof *v);
    v->coeffs[0] = 1;
}

/* ===================================================================== *
 *  Cached public matrix build (shared by Sign and Verify setup)         *
 *                                                                       *
 *  Produces bhat[EM] = NTT((b - a_gen) mod q) and Ahat[EM*ELL] = hAgen   *
 *  (already NTT-domain from ExpandA).  This is the cached column-0 +     *
 *  A_gen block of the derived matrix; the factor-2, the q*j shift, the   *
 *  2*I_m e-block (Sign) and the -q*c*j correction (Verify) are applied   *
 *  inside the mat_mul_* lift, NOT here.  See note (3) in the file        *
 *  banner for why column 0 is (b - a_gen), negated by mat_mul.           *
 *                                                                       *
 *  The bhat forward NTT goes through poly_ntt_cache, which lands in the  *
 *  backend-native slot order (ref: canonical == native; AVX: vectorized  *
 *  NTT).  bhat is consumed only by mat_mul_*, whose SIMD path therefore  *
 *  imports it directly without a per-use nttunpack.  Ahat = hAgen stays  *
 *  canonical (ExpandA order) and is still imported inside mat_mul_*.     *
 * ===================================================================== */
static void build_cached_bhat(poly16 bhat[EM], const poly b[EM],
                              const poly16 agen[EM])
{
    int i;
    /* b = b1 * alpha_b with 0 <= b1 < CEIL_Q_ALPHA_B (range-checked in
     * both unpack_pk and unpack_sk, so b in [0, q); even for raw
     * DB_BITS-bit b1, b < 2^DB_BITS * alpha_b < 3q), agen in [0, q): d = b
     * - agen lies in
     * (-q, q) (and within (-q, 3q) unconditionally).  One conditional add
     * and two conditional subtracts of q map d to d mod q in [0, q), i.e.
     * freeze(d), on (-q, 3q); the loop is branch-free and vectorizes. */
    _Static_assert(
        (((int64_t)1 << DB_BITS) - 1) * (int64_t)ALPHA_B < 3 * (int64_t)Q,
        "b - agen must lie in (-q, 3q)");
    for (i = 0; i < EM; ++i) {
#ifdef SHUTTLE_SIGN_SIMD
        simd_sub_modq_u16(bhat[i].coeffs, b[i].coeffs, agen[i].coeffs, N);
#else
        unsigned k;
        for (k = 0; k < N; ++k) {
            int32_t d = b[i].coeffs[k] - (int32_t)agen[i].coeffs[k];
            uint32_t r = (uint32_t)(d + (Q & (d >> 31)));
            r -= (uint32_t)Q & (0u - (uint32_t)(r >= (uint32_t)Q));
            r -= (uint32_t)Q & (0u - (uint32_t)(r >= (uint32_t)Q));
            bhat[i].coeffs[k] = (uint16_t)r;
        }
#endif
        poly_ntt_cache(&bhat[i]);
    }
}

#ifdef SHUTTLE_BENCH
/* Opt-in benchmark/diagnostic attempt counters (compiled only under
 * -DSHUTTLE_BENCH and thread-local so concurrent callers never race). */
#    if defined(__GNUC__) || defined(__clang__)
#        pragma GCC diagnostic push
#        pragma GCC diagnostic ignored "-Wpedantic"
#    endif
#    if defined(_MSC_VER)
#        define SHUTTLE_TLS __declspec(thread)
#    else
#        define SHUTTLE_TLS _Thread_local
#    endif
SHUTTLE_TLS uint32_t shuttle_last_keygen_attempts = 0;
SHUTTLE_TLS uint32_t shuttle_last_sign_attempts = 0;
#    if defined(__GNUC__) || defined(__clang__)
#        pragma GCC diagnostic pop
#    endif
#endif

#ifdef SHUTTLE_PROBE
/* Opt-in parameter probe (compiled only under -DSHUTTLE_PROBE, used by
 * test/probe_sign.c): cumulative per-thread counts of every Sign restart
 * cause and the moments of the response squared norm at the B_v gate, so
 * the measured restart rates can be compared with the parameter model. */
#    include "probe.h"
_Thread_local shuttle_probe_t shuttle_probe;
#endif

/* ===================================================================== *
 *  KeyGen  (crypto_sign_keypair) -- alg:keygen-internal                 *
 * ===================================================================== *
 * Deterministic given xi.  kappa timing: kappa starts at 0 and is
 * incremented to 1 BEFORE the first ExpandSeeds (first attempt uses
 * kappa=1, OPPOSITE to Sign).  Each norm-window failure loops back with
 * kappa incremented again.  KeyGen is over a PUBLIC key statistic, so the
 * window retry is a public-data branch.
 */
static int keygen_from_xi(uint8_t *pk, uint8_t *sk,
                          const uint8_t xi[SECRETSEEDBYTES])
{
    uint32_t kappa = 0;
    int iter;

    uint8_t T[EXPAND_SEEDS_BYTES];
    const uint8_t *seedA, *seedsk, *masterK;
    poly16 agen[EM];
    poly16 hAgen[EM * ELL];
    poly s1s2[ELL + EM]; /* aliased: s = s1s2[0..ELL), e = s1s2[ELL..) */
    poly *s = s1s2;
    poly *e = s1s2 + ELL;
    poly b0[EM];
    poly b[EM];
    poly ep[EM];
    poly stretched[KVEC];
    uint8_t tr[CHALLENGESEEDBYTES];
    int j;
    int ret = -3;

    for (iter = 0; iter < SIGN_MAX_ITER; ++iter) {
        kappa += 1; /* increment BEFORE use: first attempt kappa=1 */

        /* Step 2: T = ExpandSeeds(...); slice seedA | seedsk | K. */
        expand_seeds(T, xi, kappa);
        seedA = T;
        seedsk = T + SEEDBYTES;
        masterK = T + SEEDBYTES + CHALLENGESEEDBYTES;

        /* Step 3: (a_gen, A-hat_gen) = ExpandA(seedA). */
        PROF_CTX(PC_A);
        {
            PROF_START(t_kga);
            if (expand_a(agen, hAgen, seedA) != 0) {
                PROF_STOP(PT_KG_EXPAND_A, t_kga);
                ret = -6;
                break;
            }
            PROF_STOP(PT_KG_EXPAND_A, t_kga);
        }

        /* Step 4: (s, e) = ExpandS(seedsk). */
        PROF_CTX(PC_NOISE);
        {
            PROF_START(t_kgn);
            if (expand_s(s1s2, seedsk) != 0) {
                PROF_STOP(PT_KG_NOISE, t_kgn);
                ret = -6;
                break;
            }
            PROF_STOP(PT_KG_NOISE, t_kgn);
        }
        PROF_CTX(PC_OTHER);

        /* Step 5: b_0 = a_gen + iNTT(A-hat_gen o NTT(s)) + e (mod q).
         * Routed through rounding.c keygen_bproduct: the scalar (ref)
         * build runs the canonical NTT oracle; the avx2/avx512 forks route
         * the matrix-vector product through the SIMD NTT (byte-exact). */
        {
            PROF_START(t_kgb);
            keygen_bproduct(b0, agen, hAgen, s, e);
            PROF_STOP(PT_KG_BPRODUCT, t_kgb);
        }

        /* Steps 6-9: b = RoundB(b_0); e' = e + (b-b0) bmodpm q (fused). */
        {
            PROF_START(t_kgr);
            roundB_update_s2(b, ep, b0, e);
            PROF_STOP(PT_KG_ROUNDB, t_kgr);
        }

        /* Step 10: norm-window gate over StretchS(1, s, e'). */
        {
            poly full[KVEC];
            PROF_START(t_kgs);
            poly_set_one(&full[0]);
            for (j = 0; j < ELL; ++j)
                full[1 + j] = s[j];
            for (j = 0; j < EM; ++j)
                full[1 + ELL + j] = ep[j];
            stretch_s(stretched, full);
            shuttle_zeroize(full, sizeof full);
            PROF_STOP(PT_KG_STRETCH, t_kgs);
        }
        {
            int ok;
            PROF_START(t_kgw);
            ok = keygen_norm_ok(stretched);
            PROF_STOP(PT_KG_NORM, t_kgw);
            if (!ok)
                continue; /* loop back, kappa increments again */
        }

        /* Steps 11-13: pkEncode, HashPK(tr), skEncode. */
        {
            PROF_START(t_kgp);
            /* Step 11: pk = pkEncode(seedA, b). */
            pack_pk(pk, seedA, b);

            /* Step 12: tr = HashPK(pk) over the ALREADY-ENCODED pk (0x05).
             */
            hash_pk(tr, pk);

            /* Step 13: sk = skEncode(seedA, b, K, tr, s, e'). */
            pack_sk(sk, seedA, b, masterK, tr, s, ep);
            PROF_STOP(PT_KG_PACK, t_kgp);
        }
#ifdef SHUTTLE_BENCH
        shuttle_last_keygen_attempts = kappa;
#endif
        ret = 0;
        break;
    }

    shuttle_zeroize(T, sizeof T);
    shuttle_zeroize(s1s2, sizeof s1s2);
    shuttle_zeroize(b0, sizeof b0);
    shuttle_zeroize(ep, sizeof ep);
    shuttle_zeroize(stretched, sizeof stretched);
    return ret;
}

/* Exposed xi-driven KeyGen so the NGCC adapter and the test harness can
 * inject the DRNG-drawn / KAT-fixed seed.  Mangled via namespace.h. */
int crypto_sign_keypair_xi(uint8_t *pk, uint8_t *sk,
                           const uint8_t xi[SECRETSEEDBYTES])
{
    if (pk == NULL || sk == NULL || xi == NULL)
        return -2;
    return keygen_from_xi(pk, sk, xi);
}

#ifdef SHUTTLE_EXTERNAL_RANDOMBYTES
extern int randombytes(uint8_t *out, size_t outlen);
#endif

/* Draw fresh entropy for the standalone NIST crypto_sign_keypair entry.
 * Returns 0 on success and -1 if the OS or external CSPRNG fails. */
static int shuttle_randombytes(uint8_t *out, size_t outlen)
{
    if (outlen == 0)
        return 0;
#if defined(SHUTTLE_EXTERNAL_RANDOMBYTES)
    return (randombytes(out, outlen) == 0) ? 0 : -1;
#elif defined(_WIN32)
    return (BCryptGenRandom(NULL, out, (ULONG)outlen,
                            BCRYPT_USE_SYSTEM_PREFERRED_RNG) == 0)
               ? 0
               : -1;
#else
    {
        FILE *fp = fopen("/dev/urandom", "rb");
        size_t got = 0;
        if (fp == NULL)
            return -1;
        (void)setvbuf(fp, NULL, _IONBF, 0);
        while (got < outlen) {
            size_t n = fread(out + got, 1, outlen - got, fp);
            if (n == 0) {
                fclose(fp);
                return -1;
            }
            got += n;
        }
        if (fclose(fp) != 0)
            return -1;
        return 0;
    }
#endif
}

int crypto_sign_keypair(uint8_t *pk, uint8_t *sk)
{
    uint8_t xi[SECRETSEEDBYTES];
    int rc;
    if (pk == NULL || sk == NULL)
        return -2;
    if (shuttle_randombytes(xi, sizeof xi) != 0) {
        shuttle_zeroize(xi, sizeof xi);
        return -10;
    }
    rc = keygen_from_xi(pk, sk, xi);
    shuttle_zeroize(xi, sizeof xi);
    return rc;
}

/* ===================================================================== *
 *  Sign  (crypto_sign_signature) -- alg:sign-internal                   *
 * ===================================================================== */

#if defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
    defined(__AVX512F__) && !defined(__clang__)
#    define SHUTTLE_SIGN_HYBRID9 1
#endif

static int sign_internal(uint8_t *sig, size_t *siglen, const uint8_t *m,
                         size_t mlen, const uint8_t *ctx, size_t ctxlen,
                         const uint8_t *sk, const uint8_t rnd[RNDBYTES])
{
    uint8_t seedA[SEEDBYTES];
    poly b[EM];
    uint8_t tr[CHALLENGESEEDBYTES];
    poly16 agen[EM];
    poly16 hAgen[EM * ELL];
    poly16 bhat[EM];
    uint8_t mu[CHALLENGESEEDBYTES];
    /* All secret key material and per-attempt working state live in one
     * contiguous struct wiped by a single shuttle_zeroize on every exit.
     */
    struct {
        uint8_t masterK[CHALLENGESEEDBYTES];
        poly sk_full[KVEC];
        poly sk_tilde[KVEC];
        uint8_t seedY[SECRETSEEDBYTES];
        poly y[KVEC];
        poly yp[KVEC];
        poly comY[EM];
        poly z_tilde[KVEC];
        poly z[KVEC];
        uint8_t irs_coin[IRS_COIN_BYTES];
        poly comY_h[EM];
        poly comY_0;
        uint8_t seedC[CHALLENGESEEDBYTES];
        poly c;
        poly hint[EM];
        uint8_t encbuf[1 + ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES];
#if !defined(SHUTTLE_SIGN_SIMD) || defined(SHUTTLE_PROBE)
        poly z2p[EM];
#endif
#ifndef SHUTTLE_SIGN_SIMD
        poly wh_chk[EM];
        poly comY0p_sig;
        poly comY_tilde_sig[EM];
#endif
#if defined(SHUTTLE_SIGN_HYBRID9) ||                       \
    (defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
     defined(__AVX512VL__) && (SHUTTLE_MODE == 512))
        keccak_state ess_base;
#endif
    } sec;
    poly *const z1 = sec.z;
    poly *const z2 = sec.z + Z1LEN;

    uint32_t kappa;
    int iter, j, exhausted;
    int ret = -5;

    if (sig == NULL || siglen == NULL || sk == NULL || rnd == NULL ||
        (mlen != 0 && m == NULL) || ctxlen > 255 ||
        (ctxlen != 0 && ctx == NULL))
        return -2;

    /* Pre-loop step 1-2: skDecode directly into sk_full = [1, s, e']^T. */
    PROF_CTX(PC_SETUP);
    {
        int sk_rc;
        PROF_START(t_su);
        poly_set_one(&sec.sk_full[0]);
        sk_rc = unpack_sk(seedA, b, sec.masterK, tr, &sec.sk_full[1],
                          &sec.sk_full[1 + ELL], sk);
        /* Secret-key range validity is a public malformed-key status. */
        SHUTTLE_CT_DECLASSIFY(&sk_rc, sizeof(sk_rc));
        if (sk_rc != 0) {
            /* The decoded fields hold key material even when a range
             * check failed: wipe them like every other exit. */
            ret = -2;
            goto cleanup;
        }
        /* Cached tr is NOT recomputed via HashPK(pk) on each signature:
         * the key-relation check below binds (seedA, b, s, e') to the
         * public key, and a fault in cached tr alone only alters mu,
         * which in turn alters seed_y and the derived mask, yielding
         * neither a differential signing pair nor a valid signature. */
        PROF_STOP(PT_SETUP, t_su);
    }

    /* Pre-loop step 3-5: (a_gen, A-hat_gen) = ExpandA(seedA), cached bhat,
     * and mu = HashMsg(tr || M') with M' = 0x00 || I2B(|ctx|, 1) || ctx ||
     * M (plus ExpandSigningSeeds(kappa=0)).  Under SHA3 GCC AVX-512,
     * expand_a_and_prehash interleaves the scalar GPR SHAKE256
     * permutations with ExpandA's 8-way ZMM SHAKE128 pass. */
#if defined(SHUTTLE_SIGN_HYBRID9)
    PROF_CTX(PC_A);
    {
        PROF_START(t_ea);
        shuttle_zeroize(sec.seedY, sizeof sec.seedY);
        expand_a_and_prehash((uint16_t *)agen, (uint16_t *)hAgen, seedA,
                             mu, sec.seedY, &sec.ess_base, tr, ctx, ctxlen,
                             m, mlen, sec.masterK, rnd);
        build_cached_bhat(bhat, b, agen);
        PROF_STOP(PT_EXPAND_A, t_ea);
    }
    PROF_CTX(PC_SETUP);
#else
    PROF_CTX(PC_A);
    {
        PROF_START(t_ea);
        if (expand_a(agen, hAgen, seedA) != 0) {
            PROF_STOP(PT_EXPAND_A, t_ea);
            ret = -6;
            goto cleanup;
        }
        build_cached_bhat(bhat, b, agen);
        PROF_STOP(PT_EXPAND_A, t_ea);
    }
    PROF_CTX(PC_SETUP);

    /* Pre-loop step 5: mu = HashMsg(tr || M') (0x06) with FIPS 204-style
     * pure-signing framing M' = 0x00 || I2B(|ctx|, 1) || ctx || M,
     * streamed directly without copying M onto the stack.  For SHUTTLE-512
     * SHA3 AVX-512VL, block 0 of ExpandSigningSeeds (0x01 || K ||
     * rnd[0..6], 136 B) does not depend on mu, so we run it in lane 1 of a
     * 2-way XMM permutation alongside block 0 of HashMsg (lane 0), saving
     * 1 full Keccak permutation on attempt 0 and 2 on every retry. */
#    if defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
        defined(__AVX512VL__) && (SHUTTLE_MODE == 512)
    {
        keccak_state h_mu;
        uint8_t *b0 = (uint8_t *)h_mu.s;
        uint8_t *b1 = (uint8_t *)sec.ess_base.s;
        const size_t take_c = (ctxlen < 5u) ? ctxlen : 5u;
        const size_t rem0 = 5u - take_c;

        _Static_assert(CHALLENGESEEDBYTES == 128 && RNDBYTES == 64 &&
                           SECRETSEEDBYTES == 128 && SHAKE256_RATE == 136,
                       "SHUTTLE-512 2-way HashMsg+ExpandSigningSeeds");
        memset(&h_mu, 0, sizeof h_mu);
        memset(&sec.ess_base, 0, sizeof sec.ess_base);

        b0[0] = DS_HASH_MSG;
        memcpy(b0 + 1, tr, CHALLENGESEEDBYTES);
        b0[129] = 0x00u;
        b0[130] = (uint8_t)ctxlen;
        if (mlen >= rem0) {
            if (take_c > 0)
                memcpy(b0 + 131, ctx, take_c);
            if (rem0 > 0)
                memcpy(b0 + 131 + take_c, m, rem0);
        } else {
            if (ctxlen > 0)
                memcpy(b0 + 131, ctx, ctxlen);
            if (mlen > 0)
                memcpy(b0 + 131 + ctxlen, m, mlen);
            b0[131 + ctxlen + mlen] ^= 0x1Fu;
            b0[SHAKE256_RATE - 1] ^= 0x80u;
        }

        b1[0] = DS_EXPAND_SIGNING;
        memcpy(b1 + 1, sec.masterK, CHALLENGESEEDBYTES);
        memcpy(b1 + 129, rnd, 7);

        KeccakF1600_StatePermute2x(h_mu.s, sec.ess_base.s);

        if (mlen >= rem0) {
            h_mu.pos = 0;
            if (ctxlen > take_c)
                shake256_absorb(&h_mu, ctx + take_c, ctxlen - take_c);
            if (mlen > rem0)
                shake256_absorb(&h_mu, m + rem0, mlen - rem0);
            shake256_finalize(&h_mu);
            shake256_squeeze(mu, CHALLENGESEEDBYTES, &h_mu);
        } else {
            memcpy(mu, h_mu.s, CHALLENGESEEDBYTES);
        }

        /* Absorb remaining attempt-invariant prefix of ExpandSigningSeeds:
         * rnd[7..63] (57 B) || mu[0..127] (128 B) = 136 + 49 B. */
        sec.ess_base.pos = 0;
        shake256_absorb(&sec.ess_base, rnd + 7, RNDBYTES - 7);
        shake256_absorb(&sec.ess_base, mu, CHALLENGESEEDBYTES);
    }
#    else
    {
        uint8_t ds = DS_HASH_MSG;
        uint8_t pre[2];
        const uint8_t *parts[5];
        size_t lens[5];
        xof_ctx hctx;
        pre[0] = 0x00u;
        pre[1] = (uint8_t)ctxlen;
        parts[0] = &ds;
        lens[0] = 1;
        parts[1] = tr;
        lens[1] = CHALLENGESEEDBYTES;
        parts[2] = pre;
        lens[2] = 2;
        parts[3] = ctx;
        lens[3] = ctxlen;
        parts[4] = m;
        lens[4] = mlen;
        xof256_init_parts(&hctx, parts, lens, 5);
        xof256_squeeze(&hctx, mu, CHALLENGESEEDBYTES);
    }
#    endif
#endif

    /* Pre-loop: import hAgen into backend-native NTT order ONCE (shared
     * by the key-relation check and every signing commitment), verify
     * exact KeyGen relation b == a_gen + A_gen*s + e' (mod q) in the NTT
     * domain in constant time (no inverse NTT, no second Ahat import),
     * then compute sk_tilde = StretchS(sk_full) and verify V in
     * [BK_LOW_SQ, BK_SQ]. */
    {
        int ok;
#ifdef SHUTTLE_SIGN_SIMD
        for (j = 0; j < EM * ELL; ++j)
            poly_ntt_simd_import(&hAgen[j]);
#endif
        ok = key_relation_ok_ntt(bhat, hAgen, &sec.sk_full[1],
                                 &sec.sk_full[1 + ELL]);
        SHUTTLE_CT_DECLASSIFY(&ok, sizeof(ok));
        if (!ok) {
            ret = -2;
            goto cleanup;
        }
    }
    {
        int ok;
        PROF_START(t_st);
        stretch_s(sec.sk_tilde, sec.sk_full);
        ok = keygen_norm_ok(sec.sk_tilde);
        PROF_STOP(PT_SETUP, t_st);
        /* An out-of-window key is malformed, a public status. */
        SHUTTLE_CT_DECLASSIFY(&ok, sizeof(ok));
        if (!ok) {
            ret = -2;
            goto cleanup;
        }
    }
    PROF_CTX(PC_OTHER);

    kappa = 0; /* Step 6 */
    for (iter = 0; iter < SIGN_MAX_ITER; ++iter) {
        /* Step a: seed_y = ExpandSigningSeeds(K||rnd||mu||I2B(kappa,4))
         * (0x01).  Uses the CURRENT kappa. */
        PROF_CTX(PC_GAUSS);
        {
            int seed_ok;
            PROF_START(t_sy);
            /* Zeroize seedY before each derivation and abort if it remains
             * all-zero, catching a zeroed buffer or skipped derivation. */
#if defined(SHUTTLE_SIGN_HYBRID9)
            if (iter > 0) {
                keccak_state ess = sec.ess_base;
                uint8_t kbuf[4];
                shuttle_zeroize(sec.seedY, sizeof sec.seedY);
                kbuf[0] = (uint8_t)(kappa & 0xFFu);
                kbuf[1] = (uint8_t)((kappa >> 8) & 0xFFu);
                kbuf[2] = (uint8_t)((kappa >> 16) & 0xFFu);
                kbuf[3] = (uint8_t)((kappa >> 24) & 0xFFu);
                shake256_absorb(&ess, kbuf, sizeof kbuf);
                shake256_finalize(&ess);
                shake256_squeeze(sec.seedY, SECRETSEEDBYTES, &ess);
                shuttle_zeroize(&ess, sizeof ess);
            }
#elif defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
    defined(__AVX512VL__) && (SHUTTLE_MODE == 512)
            {
                keccak_state ess = sec.ess_base;
                uint8_t kbuf[4];
                shuttle_zeroize(sec.seedY, sizeof sec.seedY);
                kbuf[0] = (uint8_t)(kappa & 0xFFu);
                kbuf[1] = (uint8_t)((kappa >> 8) & 0xFFu);
                kbuf[2] = (uint8_t)((kappa >> 16) & 0xFFu);
                kbuf[3] = (uint8_t)((kappa >> 24) & 0xFFu);
                shake256_absorb(&ess, kbuf, sizeof kbuf);
                shake256_finalize(&ess);
                shake256_squeeze(sec.seedY, SECRETSEEDBYTES, &ess);
                shuttle_zeroize(&ess, sizeof ess);
            }
#else
            shuttle_zeroize(sec.seedY, sizeof sec.seedY);
            expand_signing_seeds(sec.seedY, sec.masterK, rnd, mu, kappa);
#endif
            seed_ok = ct_bytes_nonzero(sec.seedY, sizeof sec.seedY);
            SHUTTLE_CT_DECLASSIFY(&seed_ok, sizeof(seed_ok));
            if (!seed_ok) {
                PROF_STOP(PT_SAMPLE_Y, t_sy);
                ret = -6;
                goto cleanup;
            }

            /* Step b: kappa++ AFTER use.  Both restart causes below
             * re-enter with kappa already advanced; there is NO reset. */
            kappa += 1;

            /* Step c: y = SampleY(seed_y) (0x08).  A lane whose pool ran
             * out restarts the attempt (kappa already advanced); the flag
             * depends only on this attempt's discarded randomness. */
            exhausted = sample_y(sec.y, sec.seedY);
            PROF_STOP(PT_SAMPLE_Y, t_sy);
        }
#ifdef SHUTTLE_PROBE
        shuttle_probe.attempts++;
        shuttle_probe.y_exhausted += (uint64_t)(exhausted != 0);
#endif
        /* Pool exhaustion restarts the attempt and is public in runtime; a
         * negative status indicates an XOF squeeze failure and aborts. */
        SHUTTLE_CT_DECLASSIFY(&exhausted, sizeof(exhausted));
        if (exhausted < 0) {
            ret = -6;
            goto cleanup;
        }
        if (exhausted) {
            shuttle_zeroize(sec.seedY, sizeof sec.seedY);
            continue;
        }

        /* Step d: y' = CompressY(y).  Keep BOTH live (IRS uses y). */
        compress_y(sec.yp, sec.y);

        /* Per-polynomial uncompressed zero-count and compressed lower-norm
         * mask gates (combined honest failure probability <= 2^-130 across
         * all KVEC polynomials).  A failure indicates a faulted or
         * truncated mask; wipe all secrets and abort without restarting.
         */
        {
            int zok = mask_zero_ok(sec.y);
            int nok = mask_norm_ok(sec.yp);
            int ok = zok & nok;
            SHUTTLE_CT_DECLASSIFY(&ok, sizeof(ok));
            if (!ok) {
                ret = -6;
                goto cleanup;
            }
        }
#ifdef SHUTTLE_TEST_MASK_FAULT_HOOK
        shuttle_test_post_mask_gate_hook(sec.y, sec.yp);
#endif

        /* Steps e-g: commitment via the FULL matrix.  mat_mul_2q does
         *   bar_w = iNTT(A-hat o NTT(y')) mod q, then
         *   w = LiftToModTwoQ(bar_w, LSB(y'_0)*j), in [0,2q). */
        PROF_CTX(PC_OTHER);
        {
            PROF_START(t_cm);
            mat_mul_2q_native(sec.comY, sec.yp, bhat, hAgen);
            PROF_STOP(PT_COMMIT, t_cm);
        }

        /* w_0 = LSB(w) (only slot 0 can be nonzero); w_h =
         * round(w/alpha_h) mod H_h. */
        {
            PROF_START(t_hb);
#ifdef SHUTTLE_SIGN_SIMD
            for (j = 0; j < EM; ++j)
                simd_commit_split_poly((j == 0) ? sec.comY_0.coeffs : NULL,
                                       sec.comY_h[j].coeffs,
                                       sec.comY[j].coeffs, N);
#else
            unsigned k;
            for (k = 0; k < N; ++k)
                sec.comY_0.coeffs[k] = lsb_coeff(sec.comY[0].coeffs[k]);
            for (j = 0; j < EM; ++j)
                for (k = 0; k < N; ++k)
                    sec.comY_h[j].coeffs[k] =
                        highbits_reduced(sec.comY[j].coeffs[k]);
#endif
            PROF_STOP(PT_HIGHBITS, t_hb);
        }

        /* Steps h-i: seed_c = HashCh(EncodeCom(w_h, w_0) || mu) (0x04);
         * c = SampleC(seed_c) (0x07, weight tau, all +1).  Under SHA3
         * AVX-512, HashCh's 4 leaves share one 8-way Keccak call with the
         * 4 IRS coin streams (both depend only on public encbuf / seedY).
         */
        PROF_CTX(PC_CHALLENGE);
        {
            PROF_START(t_ch);
            encode_com_vec(sec.encbuf + 1, sec.comY_h, &sec.comY_0);
            memcpy(sec.encbuf + 1 + ENCODECOM_VEC_BYTES, mu,
                   CHALLENGESEEDBYTES);
#if defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
    defined(__AVX512F__)
            hash_ch_and_irs(sec.seedC, sec.irs_coin, sec.encbuf,
                            sec.seedY);
#else
            hash_ch(sec.seedC, sec.encbuf);
#endif
            sample_c(&sec.c, sec.seedC);
            PROF_STOP(PT_CHALLENGE, t_ch);
        }

        /* Steps j-l: IRS coins from seed_y (tag 0x09); RejectSample
         * [IRS]; z = CompressY(z_tilde). */
        PROF_CTX(PC_IRS);
        {
            PROF_START(t_irs);
#if !(defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
      defined(__AVX512F__))
            irs_coins(sec.irs_coin, sec.seedY);
#endif
            /* Clear seedY once consumed so a retry cannot reuse it if the
             * iter > 0 update branch is skipped. */
            shuttle_zeroize(sec.seedY, sizeof sec.seedY);

            /* NOTE: passes y (uncompressed), NOT y'. */
            reject_sample(sec.irs_coin, sec.z_tilde, sec.y, &sec.c,
                          sec.sk_tilde);
            compress_y(sec.z, sec.z_tilde);
            PROF_STOP(PT_IRS, t_irs);
        }
        PROF_CTX(PC_OTHER);

        /* Steps m-p: z = (z1, z2) via in-place pointers; fused MakeHint,
         * UseHint z2' reconstruction, and B_v squared-norm gate. */
        {
            int bv_ok, zok, nok, mask_ok;
#ifdef SHUTTLE_SIGN_SIMD
            int64_t nsq;
            PROF_START(t_mh);
            nsq = 0;
            for (j = 0; j < EM; ++j)
                nsq += simd_sign_hint_z2p_poly(
                    sec.hint[j].coeffs,
#    ifdef SHUTTLE_PROBE
                    sec.z2p[j].coeffs,
#    else
                    NULL,
#    endif
                    sec.comY[j].coeffs, sec.comY_h[j].coeffs, z2[j].coeffs,
                    z1[0].coeffs, sec.c.coeffs, N, j == 0);
            PROF_STOP(PT_MAKEHINT, t_mh);
            PROF_START(t_nc);
            nsq += simd_sign_sqnorm_z1(z1);
            bv_ok = (nsq <= BV_SQ);
            PROF_STOP(PT_NORMCHECK, t_nc);
#    ifdef SHUTTLE_PROBE
            {
                double d = (double)nsq;
                shuttle_probe.gated++;
                shuttle_probe.bv_fail += (uint64_t)(!bv_ok);
                shuttle_probe.nsq_sum += d;
                shuttle_probe.nsq_sumsq += d * d;
                if (nsq > shuttle_probe.nsq_max)
                    shuttle_probe.nsq_max = nsq;
            }
#    endif
#else
            unsigned kk;
            {
                PROF_START(t_mh);
                make_hint(sec.hint, sec.comY, z2);
                PROF_STOP(PT_MAKEHINT, t_mh);
            }
            PROF_START(t_nc);
            recon_comY0p(&sec.comY0p_sig, &z1[0], &sec.c);
            for (j = 0; j < EM; ++j)
                for (kk = 0; kk < N; ++kk)
                    sec.comY_tilde_sig[j].coeffs[kk] = reduce_mod_2q(
                        sec.comY[j].coeffs[kk] - 2 * z2[j].coeffs[kk]);
            use_hint(sec.wh_chk, sec.z2p, sec.hint, sec.comY_tilde_sig,
                     &sec.comY0p_sig);

            /* Step p: B_v gate on (z1, z2') -- NOT z2. */
            bv_ok = response_norm_ok(z1, sec.z2p);
            PROF_STOP(PT_NORMCHECK, t_nc);
#    ifdef SHUTTLE_PROBE
            {
                int64_t nsq = poly_array_sqnorm(z1, (unsigned)Z1LEN) +
                              poly_array_sqnorm(sec.z2p, (unsigned)EM);
                double d = (double)nsq;
                shuttle_probe.gated++;
                shuttle_probe.bv_fail += (uint64_t)(!bv_ok);
                shuttle_probe.nsq_sum += d;
                shuttle_probe.nsq_sumsq += d * d;
                if (nsq > shuttle_probe.nsq_max)
                    shuttle_probe.nsq_max = nsq;
            }
#    endif
#endif
            /* Re-verify mask integrity on the exact sec.y and sec.yp
             * buffers from which the commitment and response were computed
             * before declassifying or packing the signature. */
            zok = mask_zero_ok(sec.y);
            nok = mask_norm_ok(sec.yp);
            mask_ok = zok & nok;
            SHUTTLE_CT_DECLASSIFY(&mask_ok, sizeof(mask_ok));
            if (!mask_ok) {
                ret = -6;
                goto cleanup;
            }

            /* Norm-bound rejection outcome is public through attempt
             * count. */
            SHUTTLE_CT_DECLASSIFY(&bv_ok, sizeof(bv_ok));
            if (!bv_ok)
                continue; /* kappa already advanced */
        }

        /* Step q: sigEncode.  RAW path never fails; rANS may return
         * bottom (out of support) -> restart with kappa advanced. */
#if defined(SIG_RAW)
        {
            /* Accepted response candidate is public signature output. */
            SHUTTLE_CT_DECLASSIFY(sec.seedC, sizeof(sec.seedC));
            SHUTTLE_CT_DECLASSIFY(z1, Z1LEN * sizeof(poly));
            SHUTTLE_CT_DECLASSIFY(sec.hint, sizeof(sec.hint));
            PROF_START(t_pk);
            pack_sig_raw(sig, sec.seedC, z1, sec.hint);
            PROF_STOP(PT_RANS, t_pk);
        }
        *siglen = SIG_RAW_PACKED_BYTES;
#    ifdef SHUTTLE_BENCH
        shuttle_last_sign_attempts = (uint32_t)iter + 1;
#    endif
        ret = 0;
        break;
#else
        {
            int rc;
            /* Accepted response candidate is public signature output. */
            SHUTTLE_CT_DECLASSIFY(sec.seedC, sizeof(sec.seedC));
            SHUTTLE_CT_DECLASSIFY(z1, Z1LEN * sizeof(poly));
            SHUTTLE_CT_DECLASSIFY(sec.hint, sizeof(sec.hint));
            PROF_START(t_pk);
            rc = pack_sig(sig, sec.seedC, z1, sec.hint);
            PROF_STOP(PT_RANS, t_pk);
#    ifdef SHUTTLE_PROBE
            shuttle_probe.encoded++;
            shuttle_probe.rans_fail += (uint64_t)(rc != 0);
#    endif
            if (rc == 0) {
                *siglen = SIG_PACKED_BYTES;
#    ifdef SHUTTLE_BENCH
                shuttle_last_sign_attempts = (uint32_t)iter + 1;
#    endif
                ret = 0;
                break;
            }
        }
        continue;
#endif
    }

cleanup:
    shuttle_zeroize(&sec, sizeof sec);
    return ret;
}

int crypto_sign_signature_ctx(uint8_t *sig, size_t *siglen,
                              const uint8_t *m, size_t mlen,
                              const uint8_t *ctx, size_t ctxlen,
                              const uint8_t *sk)
{
    /* Hedged signing by default: draw fresh rnd (RNDBYTES) from the same
     * CSPRNG used by crypto_sign_keypair, failing closed (-10) if the RBG
     * fails.  Use crypto_sign_signature_ctx_rnd for explicit deterministic
     * or externally seeded signing. */
    uint8_t rnd[RNDBYTES];
    int rc;
    if (sig == NULL || siglen == NULL || sk == NULL ||
        (mlen != 0 && m == NULL) || ctxlen > 255 ||
        (ctxlen != 0 && ctx == NULL))
        return -2;
    if (shuttle_randombytes(rnd, sizeof rnd) != 0) {
        shuttle_zeroize(rnd, sizeof rnd);
        return -10;
    }
    rc = sign_internal(sig, siglen, m, mlen, ctx, ctxlen, sk, rnd);
    shuttle_zeroize(rnd, sizeof rnd);
    return rc;
}

int crypto_sign_signature(uint8_t *sig, size_t *siglen, const uint8_t *m,
                          size_t mlen, const uint8_t *sk)
{
    return crypto_sign_signature_ctx(sig, siglen, m, mlen, NULL, 0, sk);
}

int crypto_sign_signature_ctx_rnd(uint8_t *sig, size_t *siglen,
                                  const uint8_t *m, size_t mlen,
                                  const uint8_t *ctx, size_t ctxlen,
                                  const uint8_t *sk,
                                  const uint8_t rnd[RNDBYTES])
{
    return sign_internal(sig, siglen, m, mlen, ctx, ctxlen, sk, rnd);
}

int crypto_sign_signature_rnd(uint8_t *sig, size_t *siglen,
                              const uint8_t *m, size_t mlen,
                              const uint8_t *sk,
                              const uint8_t rnd[RNDBYTES])
{
    return sign_internal(sig, siglen, m, mlen, NULL, 0, sk, rnd);
}

/* ===================================================================== *
 *  Verify  (crypto_sign_verify_ctx / crypto_sign_verify)                *
 * ===================================================================== *
 * Return contract: 0 valid, -1 invalid, -2..-99 other error.
 */
int crypto_sign_verify_ctx(const uint8_t *sig, size_t siglen,
                           const uint8_t *m, size_t mlen,
                           const uint8_t *ctx, size_t ctxlen,
                           const uint8_t *pk)
{
    uint8_t seedA[SEEDBYTES];
    poly b[EM];
    uint8_t tr[CHALLENGESEEDBYTES];
    uint8_t mu[CHALLENGESEEDBYTES];
    uint8_t seedC[CHALLENGESEEDBYTES];
    uint8_t seedCp[CHALLENGESEEDBYTES];
    poly z1[Z1LEN];
    poly hint[EM];
    poly c;
    poly16 agen[EM];
    poly16 hAgen[EM * ELL];
    poly16 bhat[EM];
    poly comY0p;
    poly comY_tilde[EM];
    poly comY_h[EM];
    poly z2p[EM];

#if defined(SIG_RAW)
    const size_t expected_siglen = SIG_RAW_PACKED_BYTES;
#else
    const size_t expected_siglen = SIG_PACKED_BYTES;
#endif
    if (sig == NULL || pk == NULL || (mlen != 0 && m == NULL) ||
        (ctxlen != 0 && ctx == NULL))
        return -2;
    if (ctxlen > 255)
        return -1;
    if (siglen != expected_siglen)
        return -2; /* length mismatch: usage error, not invalid-sig */

    /* Step 1: (seedA, b) = pkDecode(pk); Step 3: sigDecode(sig).
     * Any decode rejection (malformed pk or non-canonical sig) returns -1
     * (reject).  Both decode stages are timed together under PT_VF_UNPACK.
     */
    PROF_CTX(PC_OTHER);
    {
        int rc;
        PROF_START(t_up);
        rc = unpack_pk(seedA, b, pk);
        if (rc == 0) {
#if defined(SIG_RAW)
            rc = (unpack_sig_raw(seedC, z1, hint, sig) != 0) ? -1 : 0;
#else
            rc = (unpack_sig(seedC, z1, hint, sig) != 0) ? -1 : 0;
#endif
            PROF_STOP(PT_VF_UNPACK, t_up);
            if (rc != 0)
                return -1; /* sigDecode rejection */
        } else {
            PROF_STOP(PT_VF_UNPACK, t_up);
            return -1; /* pkDecode rejection */
        }
    }

    /* Step 2: tr = HashPK(pk) (0x05); mu = HashMsg(tr || M') (0x06) with
     * M' = 0x00 || I2B(|ctx|, 1) || ctx || M. */
    PROF_CTX(PC_SETUP);
    {
        PROF_START(t_su);
        hash_pk(tr, pk);
        {
            uint8_t ds = DS_HASH_MSG;
            uint8_t pre[2];
            const uint8_t *parts[5];
            size_t lens[5];
            xof_ctx hctx2;
            pre[0] = 0x00u;
            pre[1] = (uint8_t)ctxlen;
            parts[0] = &ds;
            lens[0] = 1;
            parts[1] = tr;
            lens[1] = CHALLENGESEEDBYTES;
            parts[2] = pre;
            lens[2] = 2;
            parts[3] = ctx;
            lens[3] = ctxlen;
            parts[4] = m;
            lens[4] = mlen;
            xof256_init_parts(&hctx2, parts, lens, 5);
            xof256_squeeze(&hctx2, mu, CHALLENGESEEDBYTES);
        }
        PROF_STOP(PT_VF_SETUP, t_su);
    }

    /* Step 4: c = SampleC(seed_c) (0x07). */
    PROF_CTX(PC_CHALLENGE);
    {
        PROF_START(t_sc);
        sample_c(&c, seedC);
        PROF_STOP(PT_VF_CHALLENGE, t_sc);
    }

    /* Steps 5,7: ExpandA + cached bhat build (NO 2*I_m). */
    PROF_CTX(PC_A);
    {
        PROF_START(t_va);
        if (expand_a(agen, hAgen, seedA) != 0) {
            PROF_STOP(PT_VF_A, t_va);
            return -1;
        }
        build_cached_bhat(bhat, b, agen);
        PROF_STOP(PT_VF_A, t_va);
    }
    PROF_CTX(PC_OTHER);

    /* Step 6: w_0' = LSB(z0 - c) * j (only poly 0 carries the bit). */
    recon_comY0p(&comY0p, &z1[0], &c);

    /* Step 8a: commitment reconstruction (1+ELL columns). */
    {
        PROF_START(t_mm);
        mat_mul_z1_2q(comY_tilde, z1, &c, bhat, hAgen);
        PROF_STOP(PT_VF_MATMUL, t_mm);
    }

    /* Step 8b: (w_h, z2') = UseHint(...). */
    {
        PROF_START(t_uh);
        use_hint(comY_h, z2p, hint, comY_tilde, &comY0p);
        PROF_STOP(PT_VF_HINT, t_uh);
    }

    /* Step 9: seed_c' = HashCh(EncodeCom(w_h, w_0') || mu) (0x04). */
    PROF_CTX(PC_CHALLENGE);
    {
        uint8_t encbuf[1 + ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES];
        PROF_START(t_cp);
        encode_com_vec(encbuf + 1, comY_h, &comY0p);
        memcpy(encbuf + 1 + ENCODECOM_VEC_BYTES, mu, CHALLENGESEEDBYTES);
        hash_ch(seedCp, encbuf);
        PROF_STOP(PT_VF_CHALLENGE, t_cp);
    }
    PROF_CTX(PC_OTHER);

    /* Step 10: accept iff seed_c' == seed_c (constant-time) AND
     * ||(z1,z2')||^2 <= BV_SQ. */
    {
        int ok;
        PROF_START(t_vn);
        ok = ct_bytes_equal(seedCp, seedC, CHALLENGESEEDBYTES) &&
             response_norm_ok(z1, z2p);
        PROF_STOP(PT_VF_NORM, t_vn);
        if (!ok)
            return -1;
    }
    return 0;
}

int crypto_sign_verify(const uint8_t *sig, size_t siglen, const uint8_t *m,
                       size_t mlen, const uint8_t *pk)
{
    return crypto_sign_verify_ctx(sig, siglen, m, mlen, NULL, 0, pk);
}

#if defined(SIG_RAW)
#    define SHUTTLE_SIGN_BYTES ((size_t)SIG_RAW_PACKED_BYTES)
#else
#    define SHUTTLE_SIGN_BYTES ((size_t)CRYPTO_BYTES)
#endif

int crypto_sign_ctx(uint8_t *sm, size_t *smlen, const uint8_t *m,
                    size_t mlen, const uint8_t *ctx, size_t ctxlen,
                    const uint8_t *sk)
{
    size_t siglen = 0;
    int rc;

    if (smlen != NULL)
        *smlen = 0;
    if (sm == NULL || smlen == NULL || sk == NULL ||
        (mlen != 0 && m == NULL) || ctxlen > 255 ||
        (ctxlen != 0 && ctx == NULL))
        return -2;
    if (mlen > SIZE_MAX - SHUTTLE_SIGN_BYTES)
        return -2;

    if (mlen > 0)
        memmove(sm + SHUTTLE_SIGN_BYTES, m, mlen);
    rc = crypto_sign_signature_ctx(sm, &siglen, sm + SHUTTLE_SIGN_BYTES,
                                   mlen, ctx, ctxlen, sk);
    if (rc != 0)
        return rc;
    *smlen = siglen + mlen;
    return 0;
}

int crypto_sign(uint8_t *sm, size_t *smlen, const uint8_t *m, size_t mlen,
                const uint8_t *sk)
{
    return crypto_sign_ctx(sm, smlen, m, mlen, NULL, 0, sk);
}

int crypto_sign_open_ctx(uint8_t *m, size_t *mlen, const uint8_t *sm,
                         size_t smlen, const uint8_t *ctx, size_t ctxlen,
                         const uint8_t *pk)
{
    size_t msg_len;
    int rc;

    if (mlen != NULL)
        *mlen = 0;
    if (m == NULL || mlen == NULL || sm == NULL || pk == NULL ||
        (ctxlen != 0 && ctx == NULL))
        return -2;
    if (smlen < SHUTTLE_SIGN_BYTES)
        return -1;

    msg_len = smlen - SHUTTLE_SIGN_BYTES;
    rc = crypto_sign_verify_ctx(sm, SHUTTLE_SIGN_BYTES,
                                sm + SHUTTLE_SIGN_BYTES, msg_len, ctx,
                                ctxlen, pk);
    if (rc != 0) {
        if (msg_len > 0)
            memset(m, 0, msg_len);
        return -1;
    }
    if (msg_len > 0)
        memmove(m, sm + SHUTTLE_SIGN_BYTES, msg_len);
    *mlen = msg_len;
    return 0;
}

int crypto_sign_open(uint8_t *m, size_t *mlen, const uint8_t *sm,
                     size_t smlen, const uint8_t *pk)
{
    return crypto_sign_open_ctx(m, mlen, sm, smlen, NULL, 0, pk);
}
