/*
 * bench_phases.c -- isolated per-phase cycle microbenchmark of the Sign
 * path phases other than SampleY and IRS.
 *
 * The file includes sign.c directly so the static helpers (expand + bhat
 * build, mat_mul, EncodeCom, HashCh, SampleC, MakeHint) are callable with
 * exactly the operands sign_internal feeds them.  Each phase runs NREP
 * times and the median rdtsc count is reported; the whole sweep repeats
 * NROUND times and the median over rounds is printed, so two builds can be
 * compared by running their binaries alternately.
 *
 * Build (from avx512/, per mode m and NTT set qs):
 *   $(CC) $(CFLAGS) -DSHA3_MODE -DSHUTTLE_MODE=m -I../ref/ntt/qs \
 *     test/bench_phases.c <SCHEME_SRC minus sign.c> $(KAT_XOF) \
 *     qs/ntt_avx512.S qs/ntt_consts_avx512.c ../ref/ntt/qs/ntt_ref.c \
 *     $(NWAY_XOF) -lm
 * or `make bench_phases MODE=SHA3`.
 */
#include "../sign.c"
/* rounding.c is included as well so its static NTT bridges can be timed.
 */
#include <stdio.h>
#include <stdlib.h>

#include "../rounding.c"
#include "cpucycles.h"

/* Initial ExpandA SHAKE128 blocks per lane, mirroring polyvec.c. */
#define BENCH_EA_BLKS ((size_t)UNIFORM_DRAW / (size_t)SHAKE128_RATE)
#if SHUTTLE_MODE == 512
#    define BENCH_EA_BLOCKS (BENCH_EA_BLKS > 7u ? 7u : BENCH_EA_BLKS)
#else
#    define BENCH_EA_BLOCKS BENCH_EA_BLKS
#endif

#ifndef NREP
#    define NREP 301
#endif
#ifndef NROUND
#    define NROUND 15
#endif

static int cmp_u64(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static uint64_t median(uint64_t *v, size_t n)
{
    qsort(v, n, sizeof *v, cmp_u64);
    return v[n / 2];
}

#define TIME_PHASE(dst, stmt)           \
    do {                                \
        uint64_t s_[NREP];              \
        int r_;                         \
        for (r_ = 0; r_ < NREP; r_++) { \
            uint64_t t0_ = cpucycles(); \
            stmt;                       \
            s_[r_] = cpucycles() - t0_; \
        }                               \
        (dst) = median(s_, NREP);       \
    } while (0)

enum {
    PH_SETUP,
    PH_UNPACK,
    PH_EXPAND,
    PH_EXPAND_PLAIN,
    PH_EXPAND_SQZ,
    PH_BHAT,
    PH_COMMIT,
    PH_C_IMPORT,
    PH_C_FWD,
    PH_C_FWDNTT,
    PH_C_PW,
    PH_C_INV,
    PH_HIGHBITS,
    PH_ENCODE,
    PH_HASHCH,
    PH_SAMPLEC,
    PH_HINT,
    PH_HINT_ONLY,
    PH_SIGN,
    PH_COUNT
};
static const char *ph_name[PH_COUNT] = {"setup (unpack_sk+stretch)",
                                        "  unpack_sk only",
                                        "expand_A+prehash",
                                        "  expand_A alone",
                                        "  its 8-way squeezes",
                                        "bhat build",
                                        "commit (mat_mul_2q)",
                                        "  1 Ahat import",
                                        "  1 fwd NTT (+freeze)",
                                        "  1 fwd NTT alone",
                                        "  1 pointwise",
                                        "  1 inv NTT",
                                        "highbits split",
                                        "encode_com",
                                        "hash_ch(+irs coins)",
                                        "sample_c",
                                        "hint+normcheck",
                                        "  hint part only",
                                        "full sign"};

int main(void)
{
    static uint8_t pk[CRYPTO_PUBLICKEYBYTES], sk[CRYPTO_SECRETKEYBYTES];
    static uint8_t sig[CRYPTO_BYTES];
    uint8_t xi[SECRETSEEDBYTES], rnd[RNDBYTES], m[64];
    uint8_t seedA[SEEDBYTES], tr[CHALLENGESEEDBYTES],
        mu[CHALLENGESEEDBYTES];
    uint8_t masterK[CHALLENGESEEDBYTES], seedY[SECRETSEEDBYTES];
    uint8_t seedC[CHALLENGESEEDBYTES];
    uint8_t encbuf[1 + ENCODECOM_VEC_BYTES + CHALLENGESEEDBYTES];
    static uint8_t coins[IRS_COIN_BYTES];
    static poly b[EM], sk_full[KVEC], sk_tilde[KVEC], y[KVEC], yp[KVEC];
    static poly comY[EM], comY_h[EM], comY_0, c, hint[EM], z[KVEC];
    static poly16 agen[EM], hAgen[EM * ELL], bhat[EM];
    keccak_state ess;
    uint64_t res[NROUND][PH_COUNT], col[NROUND];
    size_t siglen;
    volatile int64_t sink = 0;
    int i, r, j;

    for (i = 0; i < (int)sizeof xi; i++)
        xi[i] = (uint8_t)(3 * i + 1);
    for (i = 0; i < (int)sizeof rnd; i++)
        rnd[i] = (uint8_t)(7 * i + 5);
    memset(m, 0xA5, sizeof m);
    if (keygen_from_xi(pk, sk, xi) != 0)
        return 1;

    poly_set_one(&sk_full[0]);
    if (unpack_sk(seedA, b, masterK, tr, &sk_full[1], &sk_full[1 + ELL],
                  sk) != 0)
        return 1;
    stretch_s(sk_tilde, sk_full);
#if defined(SHUTTLE_SIGN_HYBRID9)
    expand_a_and_prehash((uint16_t *)agen, (uint16_t *)hAgen, seedA, mu,
                         seedY, &ess, tr, NULL, 0, m, sizeof m, masterK,
                         rnd);
#else
    (void)ess;
    expand_a(agen, hAgen, seedA);
    memset(mu, 0x3C, sizeof mu);
    memset(seedY, 0x5A, sizeof seedY);
#endif
    build_cached_bhat(bhat, b, agen);
    (void)sample_y(y, seedY);
    compress_y(yp, y);
    /* z: a plausible response (z = y' itself is in range for the hint). */
    memcpy(z, yp, sizeof z);
    {
        int rc =
            crypto_sign_signature_rnd(sig, &siglen, m, sizeof m, sk, rnd);
        if (rc != 0) {
            fprintf(stderr, "bench_phases: sign failed (%d)\n", rc);
            return 1;
        }
    }

    for (r = 0; r < NROUND; r++) {
        uint64_t *o = res[r];
        TIME_PHASE(o[PH_SETUP], {
            poly_set_one(&sk_full[0]);
            sink += unpack_sk(seedA, b, masterK, tr, &sk_full[1],
                              &sk_full[1 + ELL], sk);
            stretch_s(sk_tilde, sk_full);
        });
        TIME_PHASE(o[PH_UNPACK],
                   sink += unpack_sk(seedA, b, masterK, tr, &sk_full[1],
                                     &sk_full[1 + ELL], sk));
#if defined(SHUTTLE_SIGN_HYBRID9)
        TIME_PHASE(o[PH_EXPAND], expand_a_and_prehash(
                                     (uint16_t *)agen, (uint16_t *)hAgen,
                                     seedA, mu, seedY, &ess, tr, NULL, 0,
                                     m, sizeof m, masterK, rnd));
#else
        TIME_PHASE(o[PH_EXPAND], expand_a(agen, hAgen, seedA));
#endif
        TIME_PHASE(o[PH_EXPAND_PLAIN], expand_a(agen, hAgen, seedA));
#if defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY)
        TIME_PHASE(o[PH_EXPAND_SQZ], {
            static uint8_t sb[8][BENCH_EA_BLOCKS * SHAKE128_RATE];
            keccakx8_state st8;
            int p_;
            memset(&st8, 0, sizeof st8);
            for (p_ = 0; p_ < 2; p_++)
                shake128x8_squeezeblocks(sb[0], sb[1], sb[2], sb[3], sb[4],
                                         sb[5], sb[6], sb[7],
                                         BENCH_EA_BLOCKS, &st8);
        });
#else
        o[PH_EXPAND_SQZ] = 0;
#endif
        TIME_PHASE(o[PH_BHAT], build_cached_bhat(bhat, b, agen));
        TIME_PHASE(o[PH_COMMIT], mat_mul_2q(comY, yp, bhat, hAgen));
#ifdef SHUTTLE_ROUNDING_SIMD
        {
            static poly16 tmp16, tmp16b;
            TIME_PHASE(o[PH_C_IMPORT], import_cached(&tmp16, &hAgen[0]));
            TIME_PHASE(o[PH_C_FWD], poly_to_ntt_dom(&tmp16b, &yp[1]));
            TIME_PHASE(o[PH_C_FWDNTT], poly_ntt_simd(&tmp16b));
            poly_to_ntt_dom(&tmp16b, &yp[1]);
            TIME_PHASE(o[PH_C_PW], poly_pointwise_montgomery_simd(
                                       &tmp16, &tmp16b, &bhat[0]));
            TIME_PHASE(o[PH_C_INV], poly_invntt_tomont_simd(&tmp16));
        }
#endif
        TIME_PHASE(o[PH_HIGHBITS], {
            for (j = 0; j < EM; ++j)
                simd_commit_split_poly((j == 0) ? comY_0.coeffs : NULL,
                                       comY_h[j].coeffs, comY[j].coeffs,
                                       N);
        });
        TIME_PHASE(o[PH_ENCODE], {
            encode_com_vec(encbuf + 1, comY_h, &comY_0);
            memcpy(encbuf + 1 + ENCODECOM_VEC_BYTES, mu,
                   CHALLENGESEEDBYTES);
        });
#if defined(SHA3_MODE) && defined(USE_AVX512_XOF_NWAY) && \
    defined(__AVX512F__)
        TIME_PHASE(o[PH_HASHCH],
                   hash_ch_and_irs(seedC, coins, encbuf, seedY));
#else
        TIME_PHASE(o[PH_HASHCH], hash_ch(seedC, encbuf));
#endif
        TIME_PHASE(o[PH_SAMPLEC], sample_c(&c, seedC));
        TIME_PHASE(o[PH_HINT], {
            int64_t nsq = 0;
            for (j = 0; j < EM; ++j)
                nsq += simd_sign_hint_z2p_poly(
                    hint[j].coeffs, NULL, comY[j].coeffs, comY_h[j].coeffs,
                    z[Z1LEN + j].coeffs, z[0].coeffs, c.coeffs, N, j == 0);
#ifdef SIGN_Y_MAX
            nsq += simd_sign_sqnorm_z1(z);
#else
            nsq += poly_array_sqnorm(z, (unsigned)Z1LEN);
#endif
            sink += nsq;
        });
        TIME_PHASE(o[PH_HINT_ONLY], {
            int64_t nsq = 0;
            for (j = 0; j < EM; ++j)
                nsq += simd_sign_hint_z2p_poly(
                    hint[j].coeffs, NULL, comY[j].coeffs, comY_h[j].coeffs,
                    z[Z1LEN + j].coeffs, z[0].coeffs, c.coeffs, N, j == 0);
            sink += nsq;
        });
        TIME_PHASE(o[PH_SIGN], sink += crypto_sign_signature_rnd(
                                   sig, &siglen, m, sizeof m, sk, rnd));
    }
    printf("mode=%d %s  median of %d rounds x %d reps (rdtsc)\n",
           (int)LAMBDA,
#if defined(SHA3_MODE)
           "SHA3",
#else
           "NGCC",
#endif
           NROUND, NREP);
    for (i = 0; i < PH_COUNT; i++) {
        for (r = 0; r < NROUND; r++)
            col[r] = res[r][i];
        printf("  %-28s %8llu\n", ph_name[i],
               (unsigned long long)median(col, NROUND));
    }
    (void)pk;
    return (int)(sink & 0);
}
