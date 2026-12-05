/*
 * probe_sign.c -- parameter probe: measured KeyGen acceptance and Sign
 * restart rates for the built parameter set.
 *
 * Build (any backend; sign.c must be compiled with -DSHUTTLE_PROBE
 * -DSHUTTLE_BENCH, and probe.h must be on the include path):
 *   cc ... -DSHUTTLE_PROBE -DSHUTTLE_BENCH -DSHUTTLE_MODE=<m>
 *       test/probe_sign.c <scheme sources> -o probe_sign_<m>
 * Run:
 *   probe_sign_<m> <signatures> <seed> [signatures-per-key]
 *
 * One fresh key per `signatures-per-key` signatures (default 64), random
 * 32-byte messages.  Prints the KeyGen acceptance rate, the mean number of
 * Sign attempts per signature, the per-attempt B_v, rANS-overflow and
 * SampleY-exhaustion restart rates, and the mean, standard deviation and
 * maximum of the response squared norm at the B_v gate together with the
 * normal-tail estimate of the B_v restart rate.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "params.h"
#include "probe.h"

int crypto_sign_keypair_xi(uint8_t *pk, uint8_t *sk,
                           const uint8_t xi[SECRETSEEDBYTES]);
int crypto_sign_signature_rnd(uint8_t *sig, size_t *siglen,
                              const uint8_t *m, size_t mlen,
                              const uint8_t *sk, const uint8_t rnd[]);
#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic push
#    pragma GCC diagnostic ignored "-Wpedantic"
#endif
extern _Thread_local uint32_t shuttle_last_keygen_attempts;
#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic pop
#endif

static uint64_t rng_state;
static uint64_t xrand(void)
{
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    rng_state = x;
    return x;
}
static void fill_rand(uint8_t *p, size_t n)
{
    size_t i;
    for (i = 0; i < n; ++i)
        p[i] = (uint8_t)(xrand() >> 24);
}

int main(int argc, char **argv)
{
    unsigned long nsig, per_key, i, keys = 0, kg_attempts = 0;
    uint8_t *pk = malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk = malloc(CRYPTO_SECRETKEYBYTES);
    uint8_t *sig = malloc(CRYPTO_BYTES);
    uint8_t xi[SECRETSEEDBYTES], rnd[SEEDBYTES], msg[32];
    size_t siglen;
    double n, mean, sd, z, p_tail;
    const shuttle_probe_t *P = &shuttle_probe;

    if (argc < 3) {
        fprintf(stderr, "usage: %s <signatures> <seed> [sigs-per-key]\n",
                argv[0]);
        return 2;
    }
    nsig = strtoul(argv[1], NULL, 10);
    rng_state = 0x9e3779b97f4a7c15ULL ^ strtoull(argv[2], NULL, 10);
    per_key = argc > 3 ? strtoul(argv[3], NULL, 10) : 64;
    if (!pk || !sk || !sig || per_key == 0)
        return 2;

    for (i = 0; i < nsig; ++i) {
        if (i % per_key == 0) {
            fill_rand(xi, sizeof xi);
            if (crypto_sign_keypair_xi(pk, sk, xi) != 0)
                return 1;
            keys++;
            kg_attempts += shuttle_last_keygen_attempts;
        }
        fill_rand(msg, sizeof msg);
        fill_rand(rnd, sizeof rnd);
        if (crypto_sign_signature_rnd(sig, &siglen, msg, sizeof msg, sk,
                                      rnd) != 0)
            return 1;
        if (i == 0 && crypto_sign_verify(sig, siglen, msg, sizeof msg, pk))
            return 1;
    }

    n = (double)P->gated;
    mean = P->nsq_sum / n;
    sd = sqrt(P->nsq_sumsq / n - mean * mean);
    z = ((double)BV_SQ - mean) / sd;
    p_tail = 0.5 * erfc(z / sqrt(2.0));
    printf("SHUTTLE-%d probe: signatures=%lu keys=%lu\n", (int)LAMBDA,
           nsig, keys);
    printf("  keygen: attempts=%lu acceptance=%.4f\n", kg_attempts,
           (double)keys / (double)kg_attempts);
    printf("  sign: attempts=%llu attempts/sig=%.6f\n",
           (unsigned long long)P->attempts,
           (double)P->attempts / (double)nsig);
    printf("  y_exhausted=%llu (rate %.3e)\n",
           (unsigned long long)P->y_exhausted,
           (double)P->y_exhausted / (double)P->attempts);
    printf("  bv_fail=%llu of %llu gated (rate %.3e)\n",
           (unsigned long long)P->bv_fail, (unsigned long long)P->gated,
           (double)P->bv_fail / n);
    printf("  rans_fail=%llu of %llu encoded (rate %.4e = 2^%.3f)\n",
           (unsigned long long)P->rans_fail,
           (unsigned long long)P->encoded,
           (double)P->rans_fail / (double)P->encoded,
           log2((double)P->rans_fail / (double)P->encoded));
    printf(
        "  nsq: mean=%.1f sd=%.1f max=%lld BV_SQ=%lld z=%.3f "
        "normal-tail=2^%.2f max/BV_SQ=%.4f\n",
        mean, sd, (long long)P->nsq_max, (long long)BV_SQ, z, log2(p_tail),
        (double)P->nsq_max / (double)BV_SQ);
    printf(
        "  raw: %llu %llu %llu %llu %llu %llu %.17g %.17g %lld %lu %lu\n",
        (unsigned long long)P->attempts,
        (unsigned long long)P->y_exhausted, (unsigned long long)P->gated,
        (unsigned long long)P->bv_fail, (unsigned long long)P->encoded,
        (unsigned long long)P->rans_fail, P->nsq_sum, P->nsq_sumsq,
        (long long)P->nsq_max, keys, kg_attempts);
    free(pk);
    free(sk);
    free(sig);
    return 0;
}
