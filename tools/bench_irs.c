/*
 * bench_irs.c -- isolated cycle benchmark of reject_sample.
 *
 * Includes the backend irs.c (path in IRS_SRC, default "irs.c" on the
 * include path) so that the static transition kernels are visible, builds
 * synthetic inputs with the value ranges of real signing (|y| <= IRS_Y_MAX,
 * sk_tilde = [ALPHA_1, ALPHA_S*s, ALPHA_E*e] with small s, e, a weight-TAU
 * public challenge), and prints:
 *   - the median (and quartiles of) rdtsc cycles of one full
 *     reject_sample call over [reps] calls;
 *   - a 64-bit checksum of the outputs over all inputs, which must agree
 *     between kernel variants (byte-identical outputs).
 *
 * Build (from a backend directory, MODE m):
 *   cc <backend CFLAGS> -DSHUTTLE_MODE=m [-DSHA3_MODE] -I. -I../ref \
 *      ../tools/bench_irs.c sampler_u.c approx_exp.c approx_log.c \
 *      reduce.c <xof sources> -o bench_irs_m
 * Run pinned: taskset -c 2 ./bench_irs_m [reps]
 * Compare kernels by alternating runs of their binaries and taking the
 * median of the per-run medians (the machine may be shared).
 */
#ifndef IRS_SRC
#    define IRS_SRC "irs.c"
#endif
#include IRS_SRC

#include <stdio.h>
#include <stdlib.h>

#define NIN 64

static uint64_t rng_state = 0x9E3779B97F4A7C15ull;
static uint64_t rng(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}

static inline uint64_t rdtsc(void)
{
    uint32_t lo, hi;
    __asm__ volatile("lfence; rdtsc; lfence" : "=a"(lo), "=d"(hi));
    return ((uint64_t)hi << 32) | lo;
}

static int cmp_u64(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static int32_t small(void)
{
    /* roughly a sigma ~ 0.8 discrete Gaussian, clipped to |v| <= 4 */
    static const int8_t tab[16] = {0, 0, 0, 0, 0, 0, 1, -1,
                                   1, -1, 1, -1, 2, -2, 3, -4};
    return tab[rng() & 15];
}

static poly ys[NIN][KVEC], sks[NIN][KVEC], cs[NIN], zo[KVEC];
static uint8_t coins[NIN][IRS_COIN_BYTES];

int main(int argc, char **argv)
{
    int reps = (argc > 1) ? atoi(argv[1]) : 2000;
    unsigned n, i, k, r;
    uint64_t chk = 0;
    uint64_t *t_rs;

    t_rs = malloc(sizeof(uint64_t) * (size_t)reps);
    for (n = 0; n < NIN; ++n) {
        for (i = 0; i < KVEC; ++i)
            for (k = 0; k < N; ++k) {
                ys[n][i].coeffs[k] =
                    (int32_t)(rng() % (2 * 3000 + 1)) - 3000;
                if (i == 0)
                    sks[n][i].coeffs[k] = (k == 0) ? ALPHA_1 : 0;
                else
                    sks[n][i].coeffs[k] =
                        small() * ((i <= ELL) ? ALPHA_S : ALPHA_E);
            }
        memset(&cs[n], 0, sizeof(poly));
        for (k = 0; k < TAU;) {
            unsigned j = (unsigned)(rng() % N);
            if (cs[n].coeffs[j] == 0) {
                cs[n].coeffs[j] = (rng() & 1) ? 1 : -1;
                if (cs[n].coeffs[j] == -1)
                    cs[n].coeffs[j] = 1; /* all support counts */
                ++k;
            }
        }
        for (k = 0; k < IRS_COIN_BYTES; ++k)
            coins[n][k] = (uint8_t)rng();
    }

    /* checksum over all inputs */
    for (n = 0; n < NIN; ++n) {
        reject_sample(coins[n], zo, ys[n], &cs[n], sks[n]);
        for (i = 0; i < KVEC; ++i)
            for (k = 0; k < N; ++k)
                chk = chk * 0x100000001B3ull ^ (uint32_t)zo[i].coeffs[k];
    }

    for (r = 0; r < 200; ++r)
        reject_sample(coins[r % NIN], zo, ys[r % NIN], &cs[r % NIN],
                      sks[r % NIN]);
    for (r = 0; r < (unsigned)reps; ++r) {
        n = r % NIN;
        uint64_t t0 = rdtsc();
        reject_sample(coins[n], zo, ys[n], &cs[n], sks[n]);
        t_rs[r] = rdtsc() - t0;
    }
    qsort(t_rs, (size_t)reps, sizeof(uint64_t), cmp_u64);
    printf("mode=%d reject_sample median=%llu p25=%llu p75=%llu "
           "chk=%016llx\n",
           SHUTTLE_MODE, (unsigned long long)t_rs[reps / 2],
           (unsigned long long)t_rs[reps / 4],
           (unsigned long long)t_rs[3 * reps / 4],
           (unsigned long long)chk);
    free(t_rs);
    return 0;
}
