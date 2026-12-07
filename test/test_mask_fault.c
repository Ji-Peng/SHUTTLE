/*
 * test_mask_fault.c -- linker --wrap fault-injection regression test for
 * the per-polynomial compressed-mask lower-norm gate.
 *
 * Wraps `sample_y` (using -Wl,--wrap=<namespaced sample_y>) to zero out
 * trailing coefficients [g_keep..N) of every mask polynomial, simulating a
 * loop-abort or RNG-zeroing fault on y.  Verifies:
 *   (1) Honest signing (g_keep < 0) succeeds and verifies.
 *   (2) Zeroed (g_keep = 0) and heavily truncated (g_keep = 1, 4, 16, N/4)
 *       masks cause signing to abort immediately on the first attempt
 *       (rc == -6, sample_y invoked exactly once -- no silent restart).
 */
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "api.h"
#include "params.h"
#include "poly.h"
#include "polyvec.h"

int crypto_sign_keypair_xi(uint8_t *pk, uint8_t *sk,
                           const uint8_t xi[SECRETSEEDBYTES]);
int crypto_sign_signature_rnd(uint8_t *sig, size_t *siglen,
                              const uint8_t *m, size_t mlen,
                              const uint8_t *sk,
                              const uint8_t rnd[RNDBYTES]);

#define REAL_(x) __real_##x
#define WRAP_(x) __wrap_##x
#define REAL(x) REAL_(x)
#define WRAP(x) WRAP_(x)

static int g_keep = -1;
static int g_zero_poly = -1;
static int g_sample_y_calls = 0;

int REAL(sample_y)(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES]);

int WRAP(sample_y)(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES])
{
    int r = REAL(sample_y)(y, seedY);
    g_sample_y_calls++;
    if (g_keep >= 0) {
        int i;
        unsigned k;
        for (i = 0; i < KVEC; ++i)
            for (k = (unsigned)g_keep; k < N; ++k)
                y[i].coeffs[k] = 0;
    }
    if (g_zero_poly >= 0 && g_zero_poly < KVEC)
        memset(&y[g_zero_poly], 0, sizeof(y[0]));
    return r;
}

int main(void)
{
    static uint8_t pk[CRYPTO_PUBLICKEYBYTES];
    static uint8_t sk[CRYPTO_SECRETKEYBYTES];
    static uint8_t sig[CRYPTO_BYTES];
    static uint8_t xi[SECRETSEEDBYTES];
    static uint8_t rnd[RNDBYTES];
    const uint8_t msg[] = "mask-fault-regression-message";
    const int keeps[] = {0, 1, 4, 16, N / 4};
    size_t siglen = 0;
    int fails = 0;
    unsigned i;

    for (i = 0; i < SECRETSEEDBYTES; ++i)
        xi[i] = (uint8_t)(0x31u + i * 7u);
    for (i = 0; i < RNDBYTES; ++i)
        rnd[i] = (uint8_t)(0xA5u ^ (i * 11u));

    if (crypto_sign_keypair_xi(pk, sk, xi) != 0) {
        printf("FAIL: keygen failed (mode=%d)\n", SHUTTLE_MODE);
        return 1;
    }

    /* (1) Honest signing must succeed and verify. */
    g_keep = -1;
    g_sample_y_calls = 0;
    if (crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg - 1, sk,
                                  rnd) != 0) {
        printf("FAIL: honest sign failed (mode=%d)\n", SHUTTLE_MODE);
        return 1;
    }
    if (crypto_sign_verify(sig, siglen, msg, sizeof msg - 1, pk) != 0) {
        printf("FAIL: honest verify failed (mode=%d)\n", SHUTTLE_MODE);
        return 1;
    }

    /* (2) Zeroed and heavily truncated masks must abort immediately with
     * rc == -6 without restarting (sample_y called exactly once). */
    for (i = 0; i < sizeof(keeps) / sizeof(keeps[0]); ++i) {
        int rc;
        g_keep = keeps[i];
        g_sample_y_calls = 0;
        siglen = 999999;
        rc = crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg - 1,
                                       sk, rnd);
        if (rc != -6) {
            printf("FAIL: mode=%d keep=%d expected rc=-6 got rc=%d\n",
                   SHUTTLE_MODE, keeps[i], rc);
            fails++;
        }
        if (g_sample_y_calls != 1) {
            printf("FAIL: mode=%d keep=%d expected 1 attempt, got %d\n",
                   SHUTTLE_MODE, keeps[i], g_sample_y_calls);
            fails++;
        }
    }
    g_keep = -1;

    /* (3) Zeroing any single mask polynomial (including y[0] alone) must
     * also abort immediately with rc == -6 on the first attempt. */
    for (i = 0; i < KVEC; ++i) {
        int rc;
        g_zero_poly = (int)i;
        g_sample_y_calls = 0;
        siglen = 999999;
        rc = crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg - 1,
                                       sk, rnd);
        if (rc != -6 || g_sample_y_calls != 1) {
            printf("FAIL: mode=%d zero_poly=%u rc=%d calls=%d\n",
                   SHUTTLE_MODE, i, rc, g_sample_y_calls);
            fails++;
        }
    }
    g_zero_poly = -1;

    printf("test_mask_fault (mode=%d): %s (fails=%d)\n", SHUTTLE_MODE,
           fails ? "FAIL" : "PASS", fails);
    return fails ? 1 : 0;
}
