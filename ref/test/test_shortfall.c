/*
 * test_shortfall.c -- forced continuation-squeeze unit test for ExpandA
 *                     and SampleC.  Pure C99.
 *
 * Built with tiny -DUNIFORM_DRAW=XOF_SQUEEZE_GRANULARITY_BYTES and
 * -DSAMPLEC_DRAW=32 so that EVERY ExpandA lane and EVERY SampleC call is
 * guaranteed at compile time to exhaust its initial slice and execute the
 * continuation-squeeze path (including the AVX2/AVX-512 lazy ctx init +
 * fast-forward skip past `drawn` bytes).
 *
 * Verifies:
 *   1. Compile-time guarantee that UNIFORM_DRAW < minimum lane bytes and
 *      SAMPLEC_DRAW < minimum challenge bytes.
 *   2. expand_a() matches an independent pure-scalar oracle byte-for-byte
 *      across multiple seeds (under SHA3_MODE the oracle squeezes a single
 *      continuous stream, proving slice-size invariance; under NGCC_MODE
 *      it chains fixed UNIFORM_DRAW squeezes, proving ref==avx2==avx512
 *      continuation exactness).
 *   3. All ExpandA coefficients stay in [0, q) and pass uniformity checks
 *      (range, mean, 16-bucket chi-square) across multiple seeds.
 *   4. sample_c() matches an independent pure-scalar oracle byte-for-byte
 *      and produces exact Hamming weight TAU binary challenges across
 *      multiple seeds.
 */
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "params.h"
#include "polyvec.h"
#include "xof.h"

_Static_assert(UNIFORM_DRAW < UNIFORM_LANE_COEFFS * (size_t)BQ,
               "test_shortfall must force ExpandA continuation squeezes");
_Static_assert(SAMPLEC_DRAW < (size_t)TAU * (size_t)BN,
               "test_shortfall must force SampleC continuation squeezes");

static long double ld_abs(long double x)
{
    return x < 0 ? -x : x;
}

static void put_le16(uint8_t *p, uint16_t x)
{
    p[0] = (uint8_t)(x & 0xFFu);
    p[1] = (uint8_t)((x >> 8) & 0xFFu);
}

static uint32_t get_le_masked(const uint8_t *p, unsigned nbytes,
                              uint32_t mask)
{
    uint32_t x = 0;
    unsigned i;
    for (i = 0; i < nbytes; i++)
        x |= (uint32_t)p[i] << (8 * i);
    return x & mask;
}

static void fill_seed(uint8_t *p, size_t len, uint8_t salt)
{
    size_t i;
    for (i = 0; i < len; i++)
        p[i] = (uint8_t)(0x31u + salt * 13u + (uint8_t)(i * 17u));
}

/* Independent scalar oracle for ExpandA.  Under SHA3_MODE it squeezes
 * candidate-by-candidate (BQ bytes at a time) off the continuous SHAKE128
 * stream, proving slice-boundary invariance.  Under NGCC_MODE it chains
 * UNIFORM_DRAW squeezes directly via scalar xof128_squeeze, proving the
 * AVX2/AVX-512 N-way initial fill + lazy fast-forward skip is byte-exact
 * to scalar continuation. */
static void oracle_expand_a(poly16 agen[EM], poly16 hAgen[EM * ELL],
                            const uint8_t seedA[SEEDBYTES],
                            size_t *total_refills)
{
    uint16_t *abar = (uint16_t *)agen;
    uint16_t *hbar = (uint16_t *)hAgen;
    const size_t wa = (size_t)EM * N / XOF_STREAMS;
    const size_t wh = (size_t)EM * ELL * N / XOF_STREAMS;
    const uint32_t mask = (1u << DQ_BITS) - 1u;
    unsigned t;

    *total_refills = 0;
    for (t = 0; t < XOF_STREAMS; t++) {
        uint8_t nonce[1 + SEEDBYTES + 2];
        uint8_t buf[UNIFORM_DRAW];
        size_t pos = 0, avail = 0;
        size_t slices = 0;
        size_t k;
        xof_ctx ctx;

        nonce[0] = DS_EXPAND_A;
        memcpy(nonce + 1, seedA, SEEDBYTES);
        put_le16(nonce + 1 + SEEDBYTES, (uint16_t)t);
        xof128_init(&ctx, nonce, sizeof(nonce));

        for (k = 0; k < wa + wh; k++) {
            uint16_t a;
            do {
#if defined(SHA3_MODE)
                uint8_t raw[BQ];
                xof128_squeeze(&ctx, raw, BQ);
                a = (uint16_t)get_le_masked(raw, BQ, mask);
                if (pos + BQ > avail) {
                    pos = 0;
                    avail = UNIFORM_DRAW;
                    slices++;
                }
                pos += BQ;
#else
                if (pos + BQ > avail) {
                    xof128_squeeze(&ctx, buf, UNIFORM_DRAW);
                    pos = 0;
                    avail = UNIFORM_DRAW;
                    slices++;
                }
                a = (uint16_t)get_le_masked(buf + pos, BQ, mask);
                pos += BQ;
#endif
            } while (a >= (uint16_t)Q);
            if (k < wa)
                abar[(size_t)t * wa + k] = a;
            else
                hbar[(size_t)t * wh + (k - wa)] = a;
        }
        (void)buf;
        if (slices > 1)
            *total_refills += slices - 1;
    }
}

/* Independent scalar oracle for SampleC. */
static void oracle_sample_c(poly *c,
                            const uint8_t seedC[CHALLENGESEEDBYTES],
                            size_t *refills)
{
    uint8_t nonce[1 + CHALLENGESEEDBYTES + 2];
    uint8_t buf[SAMPLEC_DRAW];
    size_t pos = 0, avail = 0;
    size_t slices = 0;
    const uint32_t mask = (1u << DN_BITS) - 1u;
    xof_ctx ctx;
    int i;

    nonce[0] = DS_SAMPLE_C;
    memcpy(nonce + 1, seedC, CHALLENGESEEDBYTES);
    put_le16(nonce + 1 + CHALLENGESEEDBYTES, 0u);
    xof256_init(&ctx, nonce, sizeof(nonce));

    for (i = 0; i < N; i++)
        c->coeffs[i] = 0;

    for (i = N - TAU; i < N; i++) {
        uint32_t j;
        do {
#if defined(SHA3_MODE)
            uint8_t raw[BN];
            xof256_squeeze(&ctx, raw, BN);
            j = get_le_masked(raw, BN, mask);
            if (pos + BN > avail) {
                pos = 0;
                avail = SAMPLEC_DRAW;
                slices++;
            }
            pos += BN;
#else
            if (pos + BN > avail) {
                xof256_squeeze(&ctx, buf, SAMPLEC_DRAW);
                pos = 0;
                avail = SAMPLEC_DRAW;
                slices++;
            }
            j = get_le_masked(buf + pos, BN, mask);
            pos += BN;
#endif
        } while (j > (uint32_t)i);
        c->coeffs[i] = c->coeffs[j];
        c->coeffs[j] = 1;
    }
    (void)buf;
    *refills = (slices > 1) ? (slices - 1) : 0;
}

int main(void)
{
    static poly16 a_got[EM], h_got[EM * ELL];
    static poly16 a_ref[EM], h_ref[EM * ELL];
    static poly c_got, c_ref;
    uint8_t seedA[SEEDBYTES];
    uint8_t seedC[CHALLENGESEEDBYTES];
    long bucket[16];
    long total_coeffs = 0;
    long double mean = 0.0L;
    long double chi2 = 0.0L;
    size_t total_a_refills = 0;
    size_t total_c_refills = 0;
    int fail = 0;
    int s, b, p, i;

    for (b = 0; b < 16; b++)
        bucket[b] = 0;

    for (s = 0; s < 8; s++) {
        size_t a_refills = 0;
        size_t c_refills = 0;
        int wt = 0;

        fill_seed(seedA, SEEDBYTES, (uint8_t)s);
        if (expand_a(a_got, h_got, seedA) != 0) {
            printf("FAIL: ExpandA returned nonzero status (seed %d)\n", s);
            fail = 1;
        }
        oracle_expand_a(a_ref, h_ref, seedA, &a_refills);
        total_a_refills += a_refills;

        if (a_refills < XOF_STREAMS) {
            printf("FAIL: ExpandA seed %d did not exercise continuation\n",
                   s);
            fail = 1;
        }
        if (memcmp(a_got, a_ref, sizeof(a_got)) != 0 ||
            memcmp(h_got, h_ref, sizeof(h_got)) != 0) {
            printf(
                "FAIL: ExpandA shortfall mismatch vs oracle (seed %d)\n",
                s);
            fail = 1;
        }

        for (p = 0; p < EM; p++) {
            for (i = 0; i < N; i++) {
                uint16_t v = a_got[p].coeffs[i];
                if (v >= (uint16_t)Q) {
                    printf("FAIL: agen coeff out of range: %u\n",
                           (unsigned)v);
                    fail = 1;
                }
                mean += (long double)v;
                bucket[(int)((long long)v * 16 / (long long)Q)]++;
                total_coeffs++;
            }
        }
        for (p = 0; p < EM * ELL; p++) {
            for (i = 0; i < N; i++) {
                uint16_t v = h_got[p].coeffs[i];
                if (v >= (uint16_t)Q) {
                    printf("FAIL: hAgen coeff out of range: %u\n",
                           (unsigned)v);
                    fail = 1;
                }
                mean += (long double)v;
                bucket[(int)((long long)v * 16 / (long long)Q)]++;
                total_coeffs++;
            }
        }

        fill_seed(seedC, CHALLENGESEEDBYTES, (uint8_t)(s + 0x40));
        sample_c(&c_got, seedC);
        oracle_sample_c(&c_ref, seedC, &c_refills);
        total_c_refills += c_refills;

        if (c_refills == 0) {
            printf("FAIL: SampleC seed %d did not exercise continuation\n",
                   s);
            fail = 1;
        }
        if (memcmp(&c_got, &c_ref, sizeof(c_got)) != 0) {
            printf(
                "FAIL: SampleC shortfall mismatch vs oracle (seed %d)\n",
                s);
            fail = 1;
        }
        for (i = 0; i < N; i++) {
            int v = c_got.coeffs[i];
            if (v != 0 && v != 1) {
                printf("FAIL: SampleC non-binary coeff %d\n", v);
                fail = 1;
            }
            wt += v;
        }
        if (wt != (int)TAU) {
            printf("FAIL: SampleC weight %d != TAU %d\n", wt, (int)TAU);
            fail = 1;
        }
    }

    mean /= (long double)total_coeffs;
    {
        long double exp_ct = (long double)total_coeffs / 16.0L;
        for (b = 0; b < 16; b++) {
            long double d = (long double)bucket[b] - exp_ct;
            chi2 += d * d / exp_ct;
        }
    }
    if (ld_abs(mean - (long double)Q / 2.0L) > (long double)Q * 0.02L) {
        printf("FAIL: ExpandA mean %.1Lf off from q/2=%d\n", mean,
               (int)(Q / 2));
        fail = 1;
    }
    if (chi2 > 60.0L) {
        printf("FAIL: ExpandA chi2=%.2Lf > 60\n", chi2);
        fail = 1;
    }

    printf(
        "test_shortfall (SHUTTLE-%d, UNIFORM_DRAW=%zu, SAMPLEC_DRAW=%zu): "
        "ExpandA refills=%zu chi2=%.2Lf, SampleC refills=%zu -> %s\n",
        (int)SHUTTLE_MODE, (size_t)UNIFORM_DRAW, (size_t)SAMPLEC_DRAW,
        total_a_refills, chi2, total_c_refills, fail ? "FAIL" : "PASS");
    return fail ? 1 : 0;
}
