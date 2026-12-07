/*
 * test_mask_fault.c -- fault-injection regression test for the
 * per-polynomial mask zero-count gate, lower-norm floor gate, and
 * pre-output re-check.
 *
 * Build with `-DSHUTTLE_TEST_MASK_FAULT_HOOK` and `-Wl,--wrap=<sample_y>`
 * (under `-DDISABLE_NAMESPACE=1`, `-Wl,--wrap=sample_y`).  Exercises:
 *   (1) Honest signing succeeds and verifies.
 *   (2) Pre-gate truncation in `sample_y` keeping `g_keep` coefficients
 *       (including N/2, 5N/8, 3N/4, 7N/8, and N - (BY0_POLY_Z_MAX + 1)),
 *       across all polynomials or any single polynomial, aborts
 * immediately on attempt 1 with rc == -6. (3) Pre-gate zeroing of any
 * single polynomial y[i] aborts immediately on attempt 1 with rc == -6.
 *   (4) Post-first-gate faults injected via
 * `shuttle_test_post_mask_gate_hook` (zeroing both y and yp, zeroing y
 * alone, zeroing yp alone, zeroing any single polynomial of y or yp, or
 * truncating y to N/2 or 5N/8 after the initial mask check passed) abort
 * immediately on attempt 1 with rc == -6 before emitting a signature.
 */
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "api.h"
#include "params.h"
#include "poly.h"
#include "polyvec.h"

#ifndef SHUTTLE_TEST_MASK_FAULT_HOOK
#    error "Build test_mask_fault.c with -DSHUTTLE_TEST_MASK_FAULT_HOOK"
#endif

int crypto_sign_keypair_xi(uint8_t *pk, uint8_t *sk,
                           const uint8_t xi[SECRETSEEDBYTES]);
int crypto_sign_signature_rnd(uint8_t *sig, size_t *siglen,
                              const uint8_t *m, size_t mlen,
                              const uint8_t *sk,
                              const uint8_t rnd[RNDBYTES]);
void shuttle_test_post_mask_gate_hook(poly y[KVEC], poly yp[KVEC]);

#define REAL_(x) __real_##x
#define WRAP_(x) __wrap_##x
#define REAL(x) REAL_(x)
#define WRAP(x) WRAP_(x)

enum {
    POST_NONE = 0,
    POST_ZERO_Y_AND_YP = 1,
    POST_ZERO_Y_ONLY = 2,
    POST_ZERO_YP_ONLY = 3,
    POST_ZERO_SINGLE_Y = 4,
    POST_ZERO_SINGLE_YP = 5,
    POST_TRUNC_Y = 6
};

static int g_keep = -1;
static int g_keep_poly = -1; /* -1 = all KVEC polys, else 0..KVEC-1 */
static int g_zero_poly = -1;
static int g_post_mode = POST_NONE;
static int g_post_arg = 0;
static int g_sample_y_calls = 0;
static int g_hook_calls = 0;

int REAL(sample_y)(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES]);

int WRAP(sample_y)(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES])
{
    int r = REAL(sample_y)(y, seedY);
    g_sample_y_calls++;
    if (g_keep >= 0) {
        int i;
        unsigned k;
        for (i = 0; i < KVEC; ++i) {
            if (g_keep_poly >= 0 && i != g_keep_poly)
                continue;
            for (k = (unsigned)g_keep; k < N; ++k)
                y[i].coeffs[k] = 0;
        }
    }
    if (g_zero_poly >= 0 && g_zero_poly < KVEC)
        memset(&y[g_zero_poly], 0, sizeof(y[0]));
    return r;
}

void shuttle_test_post_mask_gate_hook(poly y[KVEC], poly yp[KVEC])
{
    int i;
    unsigned k;
    g_hook_calls++;
    switch (g_post_mode) {
        case POST_NONE:
            break;
        case POST_ZERO_Y_AND_YP:
            memset(y, 0, KVEC * sizeof(y[0]));
            memset(yp, 0, KVEC * sizeof(yp[0]));
            break;
        case POST_ZERO_Y_ONLY:
            memset(y, 0, KVEC * sizeof(y[0]));
            break;
        case POST_ZERO_YP_ONLY:
            memset(yp, 0, KVEC * sizeof(yp[0]));
            break;
        case POST_ZERO_SINGLE_Y:
            if (g_post_arg >= 0 && g_post_arg < KVEC)
                memset(&y[g_post_arg], 0, sizeof(y[0]));
            break;
        case POST_ZERO_SINGLE_YP:
            if (g_post_arg >= 0 && g_post_arg < KVEC)
                memset(&yp[g_post_arg], 0, sizeof(yp[0]));
            break;
        case POST_TRUNC_Y:
            for (i = 0; i < KVEC; ++i)
                for (k = (unsigned)g_post_arg; k < N; ++k)
                    y[i].coeffs[k] = 0;
            break;
    }
}

int main(void)
{
    static uint8_t pk[CRYPTO_PUBLICKEYBYTES];
    static uint8_t sk[CRYPTO_SECRETKEYBYTES];
    static uint8_t sig[CRYPTO_BYTES];
    static uint8_t xi[SECRETSEEDBYTES];
    static uint8_t rnd[RNDBYTES];
    const uint8_t msg[] = "mask-fault-regression-message";
    const int keeps[] = {0,           1,
                         4,           16,
                         N / 4,       N / 2,
                         (5 * N) / 8, (3 * N) / 4,
                         (7 * N) / 8, N - (BY0_POLY_Z_MAX + 1)};
    const int partial_keeps[] = {N / 2, (5 * N) / 8};
    size_t siglen = 0;
    int fails = 0;
    unsigned i, p;

    for (i = 0; i < SECRETSEEDBYTES; ++i)
        xi[i] = (uint8_t)(0x31u + i * 7u);
    for (i = 0; i < RNDBYTES; ++i)
        rnd[i] = (uint8_t)(0xA5u ^ (i * 11u));

    if (crypto_sign_keypair_xi(pk, sk, xi) != 0) {
        printf("FAIL: keygen failed (mode=%d)\n", SHUTTLE_MODE);
        return 1;
    }

    /* (1) Honest signing must succeed, invoke the post-gate hook once, and
     * verify. */
    g_keep = -1;
    g_keep_poly = -1;
    g_zero_poly = -1;
    g_post_mode = POST_NONE;
    g_sample_y_calls = 0;
    g_hook_calls = 0;
    if (crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg - 1, sk,
                                  rnd) != 0) {
        printf("FAIL: honest sign failed (mode=%d)\n", SHUTTLE_MODE);
        return 1;
    }
    if (g_hook_calls < 1) {
        printf(
            "FAIL: honest sign did not reach post-gate hook (mode=%d)\n",
            SHUTTLE_MODE);
        return 1;
    }
    if (crypto_sign_verify(sig, siglen, msg, sizeof msg - 1, pk) != 0) {
        printf("FAIL: honest verify failed (mode=%d)\n", SHUTTLE_MODE);
        return 1;
    }

    /* (2a) Pre-gate truncation across all KVEC polynomials (including N/2
     * and 5N/8) must abort immediately with rc == -6 without restarting.
     */
    for (i = 0; i < sizeof(keeps) / sizeof(keeps[0]); ++i) {
        int rc;
        g_keep = keeps[i];
        g_keep_poly = -1;
        g_sample_y_calls = 0;
        g_hook_calls = 0;
        siglen = 999999;
        rc = crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg - 1,
                                       sk, rnd);
        if (rc != -6 || g_sample_y_calls != 1 || g_hook_calls != 0) {
            printf("FAIL: mode=%d keep=%d rc=%d calls=%d hook=%d\n",
                   SHUTTLE_MODE, keeps[i], rc, g_sample_y_calls,
                   g_hook_calls);
            fails++;
        }
    }

    /* (2b) Pre-gate truncation of any single polynomial keeping N/2 or
     * 5N/8 coefficients must also abort immediately on attempt 1 with rc
     * == -6. */
    for (i = 0; i < sizeof(partial_keeps) / sizeof(partial_keeps[0]);
         ++i) {
        for (p = 0; p < KVEC; ++p) {
            int rc;
            g_keep = partial_keeps[i];
            g_keep_poly = (int)p;
            g_sample_y_calls = 0;
            g_hook_calls = 0;
            siglen = 999999;
            rc = crypto_sign_signature_rnd(sig, &siglen, msg,
                                           sizeof msg - 1, sk, rnd);
            if (rc != -6 || g_sample_y_calls != 1 || g_hook_calls != 0) {
                printf(
                    "FAIL: mode=%d single_poly=%u keep=%d rc=%d calls=%d "
                    "hook=%d\n",
                    SHUTTLE_MODE, p, partial_keeps[i], rc,
                    g_sample_y_calls, g_hook_calls);
                fails++;
            }
        }
    }
    g_keep = -1;
    g_keep_poly = -1;

    /* (3) Pre-gate zeroing of any single mask polynomial must abort
     * immediately on attempt 1 with rc == -6. */
    for (p = 0; p < KVEC; ++p) {
        int rc;
        g_zero_poly = (int)p;
        g_sample_y_calls = 0;
        g_hook_calls = 0;
        siglen = 999999;
        rc = crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg - 1,
                                       sk, rnd);
        if (rc != -6 || g_sample_y_calls != 1 || g_hook_calls != 0) {
            printf("FAIL: mode=%d zero_poly=%u rc=%d calls=%d hook=%d\n",
                   SHUTTLE_MODE, p, rc, g_sample_y_calls, g_hook_calls);
            fails++;
        }
    }
    g_zero_poly = -1;

    /* (4) Post-first-gate faults (zeroing y+yp, y only, yp only, single
     * polynomial of y or yp, or truncating y to N/2 or 5N/8 after the
     * initial mask gate succeeds) must be caught by the pre-output
     * re-check and abort immediately with rc == -6 on attempt 1. */
    {
        const int post_modes[] = {POST_ZERO_Y_AND_YP, POST_ZERO_Y_ONLY,
                                  POST_ZERO_YP_ONLY};
        for (i = 0; i < sizeof(post_modes) / sizeof(post_modes[0]); ++i) {
            int rc;
            g_post_mode = post_modes[i];
            g_post_arg = 0;
            g_sample_y_calls = 0;
            g_hook_calls = 0;
            siglen = 999999;
            rc = crypto_sign_signature_rnd(sig, &siglen, msg,
                                           sizeof msg - 1, sk, rnd);
            if (rc != -6 || g_sample_y_calls != 1 || g_hook_calls != 1) {
                printf(
                    "FAIL: mode=%d post_mode=%d rc=%d calls=%d hook=%d\n",
                    SHUTTLE_MODE, post_modes[i], rc, g_sample_y_calls,
                    g_hook_calls);
                fails++;
            }
        }
        for (p = 0; p < KVEC; ++p) {
            int rc;
            g_post_mode = POST_ZERO_SINGLE_Y;
            g_post_arg = (int)p;
            g_sample_y_calls = 0;
            g_hook_calls = 0;
            rc = crypto_sign_signature_rnd(sig, &siglen, msg,
                                           sizeof msg - 1, sk, rnd);
            if (rc != -6 || g_sample_y_calls != 1 || g_hook_calls != 1) {
                printf(
                    "FAIL: mode=%d post_zero_y[%u] rc=%d calls=%d "
                    "hook=%d\n",
                    SHUTTLE_MODE, p, rc, g_sample_y_calls, g_hook_calls);
                fails++;
            }
            g_post_mode = POST_ZERO_SINGLE_YP;
            g_post_arg = (int)p;
            g_sample_y_calls = 0;
            g_hook_calls = 0;
            rc = crypto_sign_signature_rnd(sig, &siglen, msg,
                                           sizeof msg - 1, sk, rnd);
            if (rc != -6 || g_sample_y_calls != 1 || g_hook_calls != 1) {
                printf(
                    "FAIL: mode=%d post_zero_yp[%u] rc=%d calls=%d "
                    "hook=%d\n",
                    SHUTTLE_MODE, p, rc, g_sample_y_calls, g_hook_calls);
                fails++;
            }
        }
        for (i = 0; i < sizeof(partial_keeps) / sizeof(partial_keeps[0]);
             ++i) {
            int rc;
            g_post_mode = POST_TRUNC_Y;
            g_post_arg = partial_keeps[i];
            g_sample_y_calls = 0;
            g_hook_calls = 0;
            rc = crypto_sign_signature_rnd(sig, &siglen, msg,
                                           sizeof msg - 1, sk, rnd);
            if (rc != -6 || g_sample_y_calls != 1 || g_hook_calls != 1) {
                printf(
                    "FAIL: mode=%d post_trunc_y keep=%d rc=%d calls=%d "
                    "hook=%d\n",
                    SHUTTLE_MODE, partial_keeps[i], rc, g_sample_y_calls,
                    g_hook_calls);
                fails++;
            }
        }
        g_post_mode = POST_NONE;
        g_post_arg = 0;
    }

    printf("test_mask_fault (mode=%d): %s (fails=%d)\n", SHUTTLE_MODE,
           fails ? "FAIL" : "PASS", fails);
    return fails ? 1 : 0;
}
