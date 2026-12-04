/*
 * test_tsan_mt.c -- 4-thread concurrent KeyGen / Sign / Verify smoke test.
 *
 * Releases 4 worker threads simultaneously from cold start (before any
 * main-thread scheme call) so ThreadSanitizer catches any unsynchronized
 * lazy table initialization or shared mutable state across KeyGen, Sign,
 * rANS encode/decode, NTT, and Verify.
 *
 * Build example (from repo root, per backend and SHUTTLE_MODE m):
 *   gcc -std=c99 -O1 -g -fsanitize=thread -pthread \
 *       -Iref -Iref/test -Itools -Iref/ntt/<qset> -DSHUTTLE_MODE=<m> \
 *       test/test_tsan_mt.c ref/SIG_AlgorithmInstance.c ref/sign.c \
 *       ref/polyvec.c ref/sampler.c ref/sampler_u.c ref/irs.c \
 *       ref/rounding.c ref/packing.c ref/poly.c ref/poly_ntt.c \
 *       ref/reduce.c ref/rans.c ref/approx_exp.c ref/approx_log.c \
 *       ref/symmetric.c ref/sm3xof.c ref/ntt/<qset>/ntt_ref.c \
 *       ref/drng.c ref/auxfunc.c -o /var/tmp/test_tsan_mt
 */
#define _POSIX_C_SOURCE 200112L

#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "SIG_AlgorithmInstance.h"
#include "api.h"
#include "drng.h"
#include "params.h"
#include "rans.h"
#include "zeroize.h"

#define NTHREADS 4
#define ITERS_PER_THREAD 8

int crypto_sign_keypair_xi(uint8_t *pk, uint8_t *sk,
                           const uint8_t xi[SECRETSEEDBYTES]);
int crypto_sign_signature_rnd(uint8_t *sig, size_t *siglen,
                              const uint8_t *m, size_t mlen,
                              const uint8_t *sk,
                              const uint8_t rnd[SEEDBYTES]);

/* Harness global required only to link SIG_AlgorithmInstance.c so
 * concurrent lock-free sig_verify calls can also be exercised. */
DRNG_ctx drng_algorithm;

typedef struct {
    pthread_mutex_t mtx;
    pthread_cond_t cv;
    int arrived;
    int go;
} start_gate_t;

typedef struct {
    int tid;
    int fails;
    start_gate_t *gate;
} worker_arg_t;

static void gate_wait(start_gate_t *g)
{
    pthread_mutex_lock(&g->mtx);
    g->arrived++;
    if (g->arrived == NTHREADS) {
        g->go = 1;
        pthread_cond_broadcast(&g->cv);
    } else {
        while (!g->go)
            pthread_cond_wait(&g->cv, &g->mtx);
    }
    pthread_mutex_unlock(&g->mtx);
}

static void *worker_fn(void *vp)
{
    worker_arg_t *arg = (worker_arg_t *)vp;
    uint8_t *pk = (uint8_t *)malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk = (uint8_t *)malloc(CRYPTO_SECRETKEYBYTES);
    uint8_t *pk_det = (uint8_t *)malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk_det = (uint8_t *)malloc(CRYPTO_SECRETKEYBYTES);
    uint8_t *pk_det2 = (uint8_t *)malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk_det2 = (uint8_t *)malloc(CRYPTO_SECRETKEYBYTES);
    uint8_t *sig = (uint8_t *)malloc(SIG_PACKED_BYTES);
    uint8_t *sig_det = (uint8_t *)malloc(SIG_PACKED_BYTES);
    uint8_t *bad_sig = (uint8_t *)malloc(SIG_PACKED_BYTES);
    uint8_t xi[SECRETSEEDBYTES];
    uint8_t rnd[SEEDBYTES];
    uint8_t msg[96];
    int it;
    size_t i;

    if (!pk || !sk || !pk_det || !sk_det || !pk_det2 || !sk_det2 || !sig ||
        !sig_det || !bad_sig) {
        arg->fails++;
        goto done;
    }

    for (i = 0; i < sizeof(xi); i++)
        xi[i] = (uint8_t)(0x31u * (unsigned)(arg->tid + 1) + (unsigned)i);

    /* Synchronize so all 4 threads enter scheme code simultaneously. */
    gate_wait(arg->gate);

    if (crypto_sign_keypair(pk, sk) != 0) {
        arg->fails++;
        goto done;
    }
    if (crypto_sign_keypair_xi(pk_det, sk_det, xi) != 0) {
        arg->fails++;
        goto done;
    }

    for (it = 0; it < ITERS_PER_THREAD; it++) {
        size_t siglen = 0;
        size_t siglen_det = 0;

        for (i = 0; i < sizeof(msg); i++)
            msg[i] = (uint8_t)((unsigned)(arg->tid * 37 + it * 13) ^
                               (unsigned)(i * 5));
        for (i = 0; i < SEEDBYTES; i++)
            rnd[i] = (uint8_t)((unsigned)(arg->tid * 19 + it * 7) +
                               (unsigned)i);

        if (crypto_sign_signature_rnd(sig, &siglen, msg, sizeof(msg), sk,
                                      rnd) != 0 ||
            siglen != SIG_PACKED_BYTES) {
            arg->fails++;
            break;
        }
        if (crypto_sign_verify(sig, siglen, msg, sizeof(msg), pk) != 0) {
            arg->fails++;
            break;
        }
        if (sig_verify(pk, (unsigned long long)CRYPTO_PUBLICKEYBYTES, sig,
                       (unsigned long long)siglen, msg,
                       (unsigned long long)sizeof(msg)) != 0) {
            arg->fails++;
            break;
        }

        memcpy(bad_sig, sig, siglen);
        bad_sig[siglen / 2] ^= 0x01u;
        if (crypto_sign_verify(bad_sig, siglen, msg, sizeof(msg), pk) !=
                -1 ||
            sig_verify(pk, (unsigned long long)CRYPTO_PUBLICKEYBYTES,
                       bad_sig, (unsigned long long)siglen, msg,
                       (unsigned long long)sizeof(msg)) != -1) {
            arg->fails++;
            break;
        }

        if (crypto_sign_signature(sig_det, &siglen_det, msg, sizeof(msg),
                                  sk_det) != 0 ||
            crypto_sign_verify(sig_det, siglen_det, msg, sizeof(msg),
                               pk_det) != 0) {
            arg->fails++;
            break;
        }
    }

    if (crypto_sign_keypair_xi(pk_det2, sk_det2, xi) != 0 ||
        memcmp(pk_det, pk_det2, CRYPTO_PUBLICKEYBYTES) != 0 ||
        memcmp(sk_det, sk_det2, CRYPTO_SECRETKEYBYTES) != 0) {
        arg->fails++;
    }

done:
    shuttle_zeroize(sk, sk ? CRYPTO_SECRETKEYBYTES : 0);
    shuttle_zeroize(sk_det, sk_det ? CRYPTO_SECRETKEYBYTES : 0);
    shuttle_zeroize(sk_det2, sk_det2 ? CRYPTO_SECRETKEYBYTES : 0);
    shuttle_zeroize(xi, sizeof(xi));
    shuttle_zeroize(rnd, sizeof(rnd));
    free(pk);
    free(sk);
    free(pk_det);
    free(sk_det);
    free(pk_det2);
    free(sk_det2);
    free(sig);
    free(sig_det);
    free(bad_sig);
    return NULL;
}

int main(void)
{
    pthread_t th[NTHREADS];
    worker_arg_t args[NTHREADS];
    start_gate_t gate;
    int t;
    int total_fails = 0;

    pthread_mutex_init(&gate.mtx, NULL);
    pthread_cond_init(&gate.cv, NULL);
    gate.arrived = 0;
    gate.go = 0;

    for (t = 0; t < NTHREADS; t++) {
        args[t].tid = t;
        args[t].fails = 0;
        args[t].gate = &gate;
        if (pthread_create(&th[t], NULL, worker_fn, &args[t]) != 0) {
            fprintf(stderr, "pthread_create failed for thread %d\n", t);
            return 2;
        }
    }

    for (t = 0; t < NTHREADS; t++) {
        pthread_join(th[t], NULL);
        total_fails += args[t].fails;
    }

    pthread_cond_destroy(&gate.cv);
    pthread_mutex_destroy(&gate.mtx);

    printf("test_tsan_mt (SHUTTLE-%d, %d threads x %d iters): %s\n",
           (int)LAMBDA, NTHREADS, ITERS_PER_THREAD,
           total_fails == 0 ? "PASS" : "FAIL");
    return total_fails == 0 ? 0 : 1;
}
