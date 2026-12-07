/*
 * params.h - Parameters for the SHUTTLE signature scheme.
 *
 * SHUTTLE is an MLWE Fiat-Shamir-with-aborts signature with a
 * rejection-free inner masking loop (IRS / SamplerU / ApproxLog).  Three
 * SUF parameter sets, selected via config.h by SHUTTLE_MODE:
 *
 *   SHUTTLE-128: lambda=128, n=256,  q=15361, ell=3, m=3, signed-int16 NTT
 *   SHUTTLE-256: lambda=256, n=512,  q=61441, ell=3, m=2, uint16-valley
 * NTT SHUTTLE-512: lambda=512, n=1024, q=59393, ell=3, m=2, uint16-valley
 * NTT
 *
 * EVERY value here is either (a) a PRIMARY constant copied verbatim from
 * the spec table `tab:suf-parameters` (each commented with that
 * provenance) or (b) a DERIVED constant emitted into an @@AUTOGEN@@ region
 * by a reproducible Python generator (DO NOT hand-edit a region;
 * regenerate via `make tables`, verify drift-free via `make
 * check-consts`):
 *
 *   @@AUTOGEN:params@@  <- tools/gen_params.py
 *       DQ_BITS, BQ, DB_BITS, HH, DH_BITS, ZETA, NINV, DN_BITS, BN
 *   @@AUTOGEN:bounds@@  <- tools/gen_bounds.py
 *       BK_SQ, BK_LOW_SQ, BV_SQ  (exact integer squared-norm thresholds)
 *
 * The NTT, packing, sampler, rANS, and sign modules consume these macros;
 * the ApproxExp/ApproxLog structural constants are owned by the autogen
 * headers approx_exp_poly.h / approx_log_poly.h and are NOT re-declared
 * here under shorter names.
 */

#ifndef SHUTTLE_PARAMS_H
#define SHUTTLE_PARAMS_H

#include <stdint.h>

#include "config.h"

/* ============================================================= *
 *  Primary per-set constants (verbatim from tab:suf-parameters) *
 * ============================================================= */

#if SHUTTLE_MODE == 128
#    define LAMBDA 128 /* tab:suf-parameters: security level */
#    define N 256      /* tab:suf-parameters: ring dimension n */
#    define Q 15361    /* tab:suf-parameters: prime modulus q */
#    define ELL 3      /* tab:suf-parameters: components of s (ell) */
#    define EM 3       /* tab:suf-parameters: components of e (m) */
#    define TAU 42     /* tab:suf-parameters: challenge Hamming weight */
#    define ALPHA_H \
        1024          /* tab:suf-parameters: hint high-bit compression */
#    define ALPHA_B 4 /* tab:suf-parameters: pk rounding alpha_b */
#    define ALPHA_1                                                    \
        97            /* tab:suf-parameters: CompressY/StretchS x0 div \
                       */
#    define ALPHA_S 8 /* tab:suf-parameters: CompressY/StretchS s div */
#    define ALPHA_E 5 /* tab:suf-parameters: CompressY/StretchS e div */
#    define BS_ENC 9  /* encode bound for s: sigma_1 = 0.85 table rows */
#    define BE_ENC 11 /* encode bound for e': sigma_2 = 0.85 rows + 2 */
#    define DS_BITS 5 /* tab:suf-parameters: s coeff bit-width d_s */
#    define DE_BITS 5 /* tab:suf-parameters: e' coeff bit-width d_e */

#elif SHUTTLE_MODE == 256
#    define LAMBDA 256 /* tab:suf-parameters: security level */
#    define N 512      /* tab:suf-parameters: ring dimension n */
#    define Q 61441    /* tab:suf-parameters: prime modulus q */
#    define ELL 3      /* tab:suf-parameters: components of s (ell) */
#    define EM 2       /* tab:suf-parameters: components of e (m) */
#    define TAU 58     /* tab:suf-parameters: challenge Hamming weight */
#    define ALPHA_H \
        1024          /* tab:suf-parameters: hint high-bit compression */
#    define ALPHA_B 4 /* tab:suf-parameters: pk rounding alpha_b */
#    define ALPHA_1                                                    \
        49            /* tab:suf-parameters: CompressY/StretchS x0 div \
                       */
#    define ALPHA_S 7 /* tab:suf-parameters: CompressY/StretchS s div */
#    define ALPHA_E 4 /* tab:suf-parameters: CompressY/StretchS e div */
#    define BS_ENC 9  /* encode bound for s: sigma_1 = 0.8 table rows */
#    define BE_ENC 12 /* encode bound for e': sigma_2 = 0.9 rows + 2 */
#    define DS_BITS 5 /* tab:suf-parameters: s coeff bit-width d_s */
#    define DE_BITS 5 /* tab:suf-parameters: e' coeff bit-width d_e */

#elif SHUTTLE_MODE == 512
#    define LAMBDA 512 /* tab:suf-parameters: security level */
#    define N 1024     /* tab:suf-parameters: ring dimension n */
#    define Q 59393    /* tab:suf-parameters: prime modulus q */
#    define ELL 3      /* tab:suf-parameters: components of s (ell) */
#    define EM 2       /* tab:suf-parameters: components of e (m) */
/* TAU: challenge Hamming weight (tab:suf-parameters); binom(1024, 115) >=
 * 2^512 (SUF-512). */
#    define TAU 115
#    define ALPHA_H \
        2048          /* tab:suf-parameters: hint high-bit compression */
#    define ALPHA_B 4 /* tab:suf-parameters: pk rounding alpha_b */
#    define ALPHA_1                                                    \
        123           /* tab:suf-parameters: CompressY/StretchS x0 div \
                       */
#    define ALPHA_S 4 /* tab:suf-parameters: CompressY/StretchS s div */
#    define ALPHA_E 3 /* tab:suf-parameters: CompressY/StretchS e div */
#    define BS_ENC 9  /* encode bound for s: sigma_1 = 0.8 table rows */
#    define BE_ENC 11 /* encode bound for e': sigma_2 = 0.8 rows + 2 */
#    define DS_BITS 5 /* tab:suf-parameters: s coeff bit-width d_s */
#    define DE_BITS 5 /* tab:suf-parameters: e' coeff bit-width d_e */

#else
#    error "Unsupported SHUTTLE_MODE (expected 128, 256, or 512)"
#endif

/* ---- masking / Gaussian-table selectors (shared form, per-set value)
 * ---- */
/* RY (r): masking-vector Gaussian rate r=825 for all three sets
 * (tab:suf-parameters). */
#define RY 825

/* IRS alternating-series truncation N and boundary-pair count B_bdry
 * (tab:suf-parameters; shared across all sets). */
#define IRS_N 29
#define IRS_BDRY 15 /* = ceil(IRS_N/2) */

/* SamplerU exponent/mantissa widths (tab:suf-parameters; shared).
 * ceil(KAPPA_A/8)=10 exponent bytes, ceil(KAPPA_B/8)=8 mantissa bytes. */
#define KAPPA_A 80
#define KAPPA_B 57

/* ============================================================= *
 *  Shared seed / hash length macros                            *
 * ============================================================= */
#define SEEDBYTES (2 * LAMBDA / 8) /* public seedA: 32 / 64 / 128 */
#ifndef RNDBYTES
#    define RNDBYTES (LAMBDA / 8) /* hedged signing rnd: 16 / 32 / 64 */
#endif
/* SECRETSEEDBYTES: secret seeds whose guesses can be checked against
 * public data (the KeyGen seed xi against seedA in pk; the masking seed
 * seed_y against the commitment the verifier recomputes from a signature).
 * One guess is tested against every collected key or signature at once, so
 * a lambda-bit seed falls to 2^lambda / Q work after Q signatures and to a
 * birthday collision after 2^(lambda/2) signatures.  At 2*lambda bits the
 * search costs 2^(2*lambda) / Q >= 2^lambda for every Q <= 2^lambda and a
 * collision needs 2^lambda signatures.  32 / 64 / 128. */
#define SECRETSEEDBYTES (2 * LAMBDA / 8)
#define CHALLENGESEEDBYTES \
    (LAMBDA / 4) /* seedC,tr,mu,K,seedsk: 32 / 64 / 128    */
/* NOTE: CHALLENGESEEDBYTES (a SEED byte-length) is DISTINCT from
 * CHALLENGE_PACKEDBYTES (the packed binary challenge c, defined below),
 * even where the two byte counts coincide.  Do NOT conflate them. */

/* ============================================================= *
 *  Derived constants (generated by tools/gen_params.py)         *
 *  DQ_BITS, BQ, DB_BITS, HH, DH_BITS, ZETA, NINV, DN_BITS, BN   *
 * ============================================================= */
/* @@AUTOGEN:params@@ BEGIN */
/* DERIVED per-set constants (see tools/gen_params.py +
 * tools/log/params_derivation.txt). Closed-formula functions of (N, Q,
 * alpha_b, alpha_h); asserted in the generator: ZETA^n==-1, ZETA^{2n}==1,
 * n*NINV==1 mod q, H_h integer. */
#if SHUTTLE_MODE == 128
#    define DQ_BITS 14 /* ceil(log2 q): uniform-sample mask width */
#    define BQ 2       /* ceil(DQ_BITS/8): bytes per raw Z_q candidate */
#    define DB_BITS                                                    \
        12            /* ceil(log2 ceil(q/alpha_b)): pk poly bit-width \
                       */
#    define HH 30     /* 2(q-1)/alpha_h: hint high-part range (NON-pow2) */
#    define DH_BITS 5 /* ceil(log2 H_h): EncodeCom w_h bit-width */
#    define ZETA 98   /* smallest primitive 2n-th root of unity mod q */
#    define NINV 15301 /* n^{-1} mod q: inverse-NTT scale */
#    define DN_BITS 8  /* ceil(log2 n): SampleC index bit-width */
#    define BN 1       /* ceil(DN_BITS/8): SampleC index bytes */
#endif

#if SHUTTLE_MODE == 256
#    define DQ_BITS 16 /* ceil(log2 q): uniform-sample mask width */
#    define BQ 2       /* ceil(DQ_BITS/8): bytes per raw Z_q candidate */
#    define DB_BITS                                                    \
        14            /* ceil(log2 ceil(q/alpha_b)): pk poly bit-width \
                       */
#    define HH 120    /* 2(q-1)/alpha_h: hint high-part range (NON-pow2) */
#    define DH_BITS 7 /* ceil(log2 H_h): EncodeCom w_h bit-width */
#    define ZETA 21   /* smallest primitive 2n-th root of unity mod q */
#    define NINV 61321 /* n^{-1} mod q: inverse-NTT scale */
#    define DN_BITS 9  /* ceil(log2 n): SampleC index bit-width */
#    define BN 2       /* ceil(DN_BITS/8): SampleC index bytes */
#endif

#if SHUTTLE_MODE == 512
#    define DQ_BITS 16 /* ceil(log2 q): uniform-sample mask width */
#    define BQ 2       /* ceil(DQ_BITS/8): bytes per raw Z_q candidate */
#    define DB_BITS                                                    \
        14            /* ceil(log2 ceil(q/alpha_b)): pk poly bit-width \
                       */
#    define HH 58     /* 2(q-1)/alpha_h: hint high-part range (NON-pow2) */
#    define DH_BITS 6 /* ceil(log2 H_h): EncodeCom w_h bit-width */
#    define ZETA 3    /* smallest primitive 2n-th root of unity mod q */
#    define NINV 59335 /* n^{-1} mod q: inverse-NTT scale */
#    define DN_BITS 10 /* ceil(log2 n): SampleC index bit-width */
#    define BN 2       /* ceil(DN_BITS/8): SampleC index bytes */
#endif
/* @@AUTOGEN:params@@ END */

/* ============================================================= *
 *  Norm-square bounds (generated by tools/gen_bounds.py)        *
 *  BK_SQ, BK_LOW_SQ, BV_SQ  (compare-of-squares, NO sqrt)       *
 * ============================================================= */
/* @@AUTOGEN:bounds@@ BEGIN */
/* EXACT integer squared-norm & zero-count thresholds (see
 * tools/gen_bounds.py + tools/log/bounds_derivation.txt).  Inclusive-gate
 * rule: KeyGen accept iff BK_LOW_SQ <= norm_sq <= BK_SQ  (B_k' <= ||.|| <=
 * B_k) Sign mask check iff per-poly zeros(y_j) <= BY{0,S,E}_POLY_Z_MAX (<=
 * 2^-136 each) and ||y'_j||^2 >= BY{0,S,E}_POLY_LOW_SQ (<= 2^-133 each;
 * combined union <= 2^-130) Sign/Verify accept iff norm_sq <= BV_SQ (||.||
 * <= B_v, SHARED) SHUTTLE-128: BK_LOW_SQ=84100 <= ||.||^2 <= BK_SQ=87592,
 * BV_SQ=57229073, BY_POLY=(4152, 609755, 1560965), BY_Z_MAX=(21, 21, 21)
 *   SHUTTLE-256: BK_LOW_SQ=85264 <= ||.||^2 <= BK_SQ=88411,
 * BV_SQ=105278065, BY_POLY=(54072, 2648780, 8111860), BY_Z_MAX=(25, 25,
 * 25) SHUTTLE-512: BK_LOW_SQ=84100 <= ||.||^2 <= BK_SQ=86024,
 * BV_SQ=526226165, BY_POLY=(23697, 22365784, 39761346), BY_Z_MAX=(29, 29,
 * 29)
 */
#if SHUTTLE_MODE == 128
/* B_k = 295.96  B_k' = 290  B_v = 7564.99  per-poly mask floors (<=
 * 2^-133) + zero caps (<= 2^-136), combined union <= 2^-130 */
#    define BK_SQ                                                        \
        INT64_C(87592) /* floor(B_k^2):  KeyGen upper, accept iff nsq <= \
                          BK_SQ */
#    define BK_LOW_SQ                                                    \
        INT64_C(84100) /* ceil(B_k'^2):  KeyGen lower, accept iff nsq >= \
                          BK_LOW_SQ */
#    define BV_SQ                                                       \
        INT64_C(57229073) /* floor(B_v^2):  Sign+Verify, accept iff nsq \
                             <= BV_SQ */
#    define BY0_POLY_LOW_SQ \
        INT64_C(            \
            4152) /* Chernoff lower bound on ||y'_0||^2 (Pr <= 2^-133) */
#    define BYS_POLY_LOW_SQ                                            \
        INT64_C(609755) /* Chernoff lower bound on each ||y'_{s,i}||^2 \
                           (Pr <= 2^-133) */
#    define BYE_POLY_LOW_SQ                                             \
        INT64_C(1560965) /* Chernoff lower bound on each ||y'_{e,i}||^2 \
                            (Pr <= 2^-133) */
#    define BY0_POLY_Z_MAX                                            \
        21 /* Binomial upper-tail cap on zeros in y_0 (Pr[Z > cap] <= \
              2^-136) */
#    define BYS_POLY_Z_MAX                                             \
        21 /* Binomial upper-tail cap on zeros in each y_{s,i} (Pr[Z > \
              cap] <= 2^-136) */
#    define BYE_POLY_Z_MAX                                             \
        21 /* Binomial upper-tail cap on zeros in each y_{e,i} (Pr[Z > \
              cap] <= 2^-136) */
#endif

#if SHUTTLE_MODE == 256
/* B_k = 297.34  B_k' = 292  B_v = 10260.51  per-poly mask floors (<=
 * 2^-133) + zero caps (<= 2^-136), combined union <= 2^-130 */
#    define BK_SQ                                                        \
        INT64_C(88411) /* floor(B_k^2):  KeyGen upper, accept iff nsq <= \
                          BK_SQ */
#    define BK_LOW_SQ                                                    \
        INT64_C(85264) /* ceil(B_k'^2):  KeyGen lower, accept iff nsq >= \
                          BK_LOW_SQ */
#    define BV_SQ                                                        \
        INT64_C(105278065) /* floor(B_v^2):  Sign+Verify, accept iff nsq \
                              <= BV_SQ */
#    define BY0_POLY_LOW_SQ                                         \
        INT64_C(54072) /* Chernoff lower bound on ||y'_0||^2 (Pr <= \
                          2^-133) */
#    define BYS_POLY_LOW_SQ                                             \
        INT64_C(2648780) /* Chernoff lower bound on each ||y'_{s,i}||^2 \
                            (Pr <= 2^-133) */
#    define BYE_POLY_LOW_SQ                                             \
        INT64_C(8111860) /* Chernoff lower bound on each ||y'_{e,i}||^2 \
                            (Pr <= 2^-133) */
#    define BY0_POLY_Z_MAX                                            \
        25 /* Binomial upper-tail cap on zeros in y_0 (Pr[Z > cap] <= \
              2^-136) */
#    define BYS_POLY_Z_MAX                                             \
        25 /* Binomial upper-tail cap on zeros in each y_{s,i} (Pr[Z > \
              cap] <= 2^-136) */
#    define BYE_POLY_Z_MAX                                             \
        25 /* Binomial upper-tail cap on zeros in each y_{e,i} (Pr[Z > \
              cap] <= 2^-136) */
#endif

#if SHUTTLE_MODE == 512
/* B_k = 293.30  B_k' = 290  B_v = 22939.62  per-poly mask floors (<=
 * 2^-133) + zero caps (<= 2^-136), combined union <= 2^-130 */
#    define BK_SQ                                                        \
        INT64_C(86024) /* floor(B_k^2):  KeyGen upper, accept iff nsq <= \
                          BK_SQ */
#    define BK_LOW_SQ                                                    \
        INT64_C(84100) /* ceil(B_k'^2):  KeyGen lower, accept iff nsq >= \
                          BK_LOW_SQ */
#    define BV_SQ                                                        \
        INT64_C(526226165) /* floor(B_v^2):  Sign+Verify, accept iff nsq \
                              <= BV_SQ */
#    define BY0_POLY_LOW_SQ                                         \
        INT64_C(23697) /* Chernoff lower bound on ||y'_0||^2 (Pr <= \
                          2^-133) */
#    define BYS_POLY_LOW_SQ                                              \
        INT64_C(22365784) /* Chernoff lower bound on each ||y'_{s,i}||^2 \
                             (Pr <= 2^-133) */
#    define BYE_POLY_LOW_SQ                                              \
        INT64_C(39761346) /* Chernoff lower bound on each ||y'_{e,i}||^2 \
                             (Pr <= 2^-133) */
#    define BY0_POLY_Z_MAX                                            \
        29 /* Binomial upper-tail cap on zeros in y_0 (Pr[Z > cap] <= \
              2^-136) */
#    define BYS_POLY_Z_MAX                                             \
        29 /* Binomial upper-tail cap on zeros in each y_{s,i} (Pr[Z > \
              cap] <= 2^-136) */
#    define BYE_POLY_Z_MAX                                             \
        29 /* Binomial upper-tail cap on zeros in each y_{e,i} (Pr[Z > \
              cap] <= 2^-136) */
#endif
/* @@AUTOGEN:bounds@@ END */

/* ============================================================= *
 *  Domain-separation tags (one byte each)                      *
 * ============================================================= */
#define DS_EXPAND_SEEDS 0x00   /* ExpandSeeds                    */
#define DS_EXPAND_SIGNING 0x01 /* ExpandSigningSeeds             */
#define DS_EXPAND_A 0x02       /* ExpandA (public; xof128)       */
#define DS_EXPAND_S 0x03       /* ExpandS                        */
#define DS_HASH_CH 0x04        /* HashCh                         */
#define DS_HASH_PK 0x05        /* HashPK                         */
#define DS_HASH_MSG 0x06       /* HashMsg                        */
#define DS_SAMPLE_C 0x07       /* SampleC                        */
#define DS_SAMPLE_Y 0x08       /* SampleY (seed_y)               */
#define DS_IRS 0x09            /* IRS / R / SamplerU (seed_y)    */
/* SHA3_MODE tree-hash leaves (sign.c tree_hash4): the HashPK and HashCh
 * inputs are split over four SHAKE256 leaves whose digests feed a root
 * call under the DS_HASH_PK / DS_HASH_CH tag.  Unused under NGCC_MODE. */
#define DS_HASH_PK_LEAF 0x0A /* HashPK leaf (SHA3_MODE)        */
#define DS_HASH_CH_LEAF 0x0B /* HashCh leaf (SHA3_MODE)        */

/* ============================================================= *
 *  Shared sampler / convolution constants (no #if)             *
 * ============================================================= */
#define THETA \
    96 /* BaseSampler CDT precision bits (3x32 limbs)            */

/* Wide masking sampler sigma_s = 825/256 = 3.22265625, z = 256*x + y. */
#define WIDE_SIGMA_NUM 825
#define WIDE_SIGMA_DEN 256
#define WIDE_K 256 /* k in SampleDGauss (z = WIDE_K*x + y)          */
#define WIDE_RCDT_LEN \
    36 /* wide RCDT table length = ceil(11*sigma_s)     */

/* IRS R-test constants.  TWO_RSQ = 2 r^2; TWO_RSQ_LN2 = 2 r^2 ln 2
 * (ApproxLog returns log2, a single multiply by this restores ln U).
 * TWO_RSQ_LN2 is documented here as the exact real; the Q-fixed integer
 * form is pinned in irs.c, never a runtime float. */
#define TWO_RSQ \
    (2L * RY * RY) /* = 2 * 825^2 = 1361250                    */
/* TWO_RSQ_LN2 = 943546.5995372256 (2 r^2 ln 2); stored as a fixed-point
 * integer in irs.c, reproducible from RY. */

/* ============================================================= *
 *  ApproxExp / ApproxLog structural cross-checks                *
 * ============================================================= */
/* The authoritative ApproxExp/ApproxLog structural constants live in the
 * autogen headers approx_exp_poly.h (SHUTTLE_EXP63_*) and
 * approx_log_poly.h (SHUTTLE_LOG_POLY_*).  params.h does NOT independently
 * re-declare them.  The EXPECTED-value comments below are an audit anchor
 * for the spec table; the real cross-check _Static_asserts are wired once
 * those headers are included by a TU that also includes params.h:
 *   SHUTTLE_EXP63_BETA == 4,  _B == 16,  _DEGREE == 6,
 *   _X_MAX == 36,  _Y_MAX == 255  (SampleY exp63 Q63).
 *   SHUTTLE_LOG_POLY_G == 2,  _SEGMENTS == 4,  _DEGREE == 13,  _QBITS ==
 * 62 (ApproxLog g2d13 Q62). */

/* ============================================================= *
 *  Derived structural-size macros                              *
 * ============================================================= */
#define KVEC (1 + ELL + EM) /* z / secret vector length: 7/6/6 */
#define Z1LEN (1 + ELL)     /* z_1 length: 4/4/4               */
#define CHALLENGE_PACKEDBYTES \
    ((N + 7) / 8)  /* packed BINARY challenge c       */
#define DQ (2 * Q) /* mod-2q ring modulus             */

/* Packed-poly byte sizes.  POLYPK depends on the autogen DB_BITS. */
#define POLYPK_PACKEDBYTES \
    ((N * DB_BITS + 7) / 8) /* pk poly block            */
#define POLYS_PACKEDBYTES \
    ((N * DS_BITS + 7) / 8) /* secret s block (skEncode)*/
#define POLYE_PACKEDBYTES \
    ((N * DE_BITS + 7) / 8) /* secret e' block (skEncode)*/
#define POLYWH_PACKEDBYTES \
    ((N * DH_BITS + 7) / 8)              /* EncodeCom w_h block      */
#define POLYW0_PACKEDBYTES ((N + 7) / 8) /* EncodeCom w_0 block      */

/* ---- public-key / secret-key / signature sizes ---- */
/* pk = SEEDBYTES + EM * POLYPK_PACKEDBYTES = 1184 / 1856 / 3712 (exact).
 */
#define CRYPTO_PUBLICKEYBYTES (SEEDBYTES + EM * POLYPK_PACKEDBYTES)

/* CRYPTO_SECRETKEYBYTES.  The realized skEncode layout (packing.c pack_sk)
 * sums EXACTLY to this expression, which equals 2208/3584/7168; pack_sk
 * carries a _Static_assert that its byte cursor lands here, and t_pack
 * asserts/reports the realized length per mode.  Mirrors the skEncode
 * layout: seedA(SEEDBYTES) + EM*POLYPK_PACKEDBYTES (b/alpha_b body)
 *   + K(CHALLENGESEEDBYTES) + tr(CHALLENGESEEDBYTES)
 *   + ELL*POLYS_PACKEDBYTES + EM*POLYE_PACKEDBYTES.
 */
#define CRYPTO_SECRETKEYBYTES                              \
    (SEEDBYTES + CHALLENGESEEDBYTES + CHALLENGESEEDBYTES + \
     ELL * POLYS_PACKEDBYTES + EM * POLYE_PACKEDBYTES +    \
     EM * POLYPK_PACKEDBYTES)

/* Per-set hard size pins (drift gate).  PK_SIZE_EXPECT / SK_SIZE_EXPECT
 * are the spec byte counts; the _Static_asserts below fail the build if
 * any field-width or vector-length edit silently moves a key size. */
#if SHUTTLE_MODE == 128
#    define PK_SIZE_EXPECT 1184
#    define SK_SIZE_EXPECT 2208
#elif SHUTTLE_MODE == 256
#    define PK_SIZE_EXPECT 1856
#    define SK_SIZE_EXPECT 3584
#elif SHUTTLE_MODE == 512
#    define PK_SIZE_EXPECT 3712
#    define SK_SIZE_EXPECT 7168
#endif

/* CRYPTO_BYTES: the exact fixed rANS signature length returned by
 * sig_get_sn_len_bytes().  RANS_RESERVED_BYTES is sized for a 2^-10
 * per-attempt overflow via exact Fourier-domain convolution of the
 * per-coefficient 12-bit code-length distributions (tools/SigSize.py),
 * and the rANS block is self-delimiting (no 2-byte length prefix):
 *   SIG_PACKED_BYTES = CHALLENGESEEDBYTES + RANS_RESERVED_BYTES
 *                      + POLYZ_LO_PACKEDBYTES
 *                    = 1169 / 2371 / 4784.
 * params.h precedes rans.h in the include order, so the literal is
 * mirrored here and packing.c static-asserts SIG_PACKED_BYTES ==
 * CRYPTO_BYTES as the drift gate. */
#if SHUTTLE_MODE == 128
#    define CRYPTO_BYTES 1169 /* == SIG_PACKED_BYTES */
#elif SHUTTLE_MODE == 256
#    define CRYPTO_BYTES 2371 /* == SIG_PACKED_BYTES */
#elif SHUTTLE_MODE == 512
#    define CRYPTO_BYTES 4784 /* == SIG_PACKED_BYTES */
#endif

/* ============================================================= *
 *  Structural invariants (compile-time)                         *
 * ============================================================= */
_Static_assert(KVEC == 1 + ELL + EM, "KVEC must equal 1+ELL+EM");
_Static_assert(Z1LEN == 1 + ELL, "Z1LEN must equal 1+ELL");
_Static_assert(DQ == 2 * Q, "DQ must equal 2*Q");
/* The per-lane nonce buffers (tag || seed || LE16(lane)) are sized by
 * CHALLENGESEEDBYTES, which must hold the secret seed. */
_Static_assert(SECRETSEEDBYTES <= CHALLENGESEEDBYTES,
               "nonce buffers sized by CHALLENGESEEDBYTES hold seed_y");

/* Packed-field byte-alignment: every PolyToBytes output field in
 * this scheme is a whole number of bytes with NO padding bits (N*d % 8 ==
 * 0 for d in {d_b, d_s, d_e, d_h, 1}).  The generic zero-pad flush in
 * poly_to_bytes is implemented anyway for any future d, but these assert
 * the exactness for the audit trail. */
_Static_assert(N* DB_BITS % 8 == 0,
               "pk poly field (N*d_b) has no padding bits");
_Static_assert(N* DS_BITS % 8 == 0 && N * DE_BITS % 8 == 0,
               "noise fields (N*d_s, N*d_e) have no padding bits");
_Static_assert(N* DH_BITS % 8 == 0,
               "comY_h field (N*d_h) has no padding bits");
_Static_assert(N % 8 == 0, "comY_0 field (N*1) has no padding bits");

/* Hard size pins (drift gate): a field-width / vector-length edit that
 * moves pk or sk away from the spec byte count fails the build here.
 */
_Static_assert(CRYPTO_PUBLICKEYBYTES == PK_SIZE_EXPECT,
               "pk size must match the spec table (1184/1856/3712)");
_Static_assert(CRYPTO_SECRETKEYBYTES == SK_SIZE_EXPECT,
               "sk size must match the spec table (2208/3584/7168)");

#endif /* SHUTTLE_PARAMS_H */
