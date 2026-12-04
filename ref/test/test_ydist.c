/*
 * test_ydist.c -- large-sample distribution gate for SampleY (pool format).
 *
 * Draws YDIST_SAMPLES wide-Gaussian coefficients through sample_y (fresh
 * seed per call) and compares them with the EXACT emitted law of the
 * full-width sampler, computed from the RCDT_Z rows and the Q64 ApproxExp
 * thresholds:
 *
 *   P(z = +-(256x + y)) proportional to P_cdt(x) * p_hat(x, y) / 2^64,
 *   halved at z = 0 (fold) and split evenly between the two signs,
 *
 * with P_cdt(x) = (Z_{x-1} - Z_x) / 2^96 (Z_{-1} = 2^96, Z_36 = 0).  The pool
 * format must emit exactly this law (no exhaustion occurs at this sample
 * size), so the gate checks:
 *   (1) a chi-square test over 2 x 37 x 8 bins (sign, x, y >> 5), bins with
 *       expected count below 50 merged into one; |X^2 - dof| / sqrt(2 dof)
 *       must stay below 5;
 *   (2) the empirical mean, E[z^2] and E[z^4] against the exact values,
 *       each within 6 standard errors;
 *   (3) no pool exhaustion.
 * Not part of `make check` (it runs for tens of seconds); `make check-ydist`.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "approx_exp.h"
#include "params.h"
#include "polyvec.h"
#include "rcdt_tables.h"
#include "sampler.h"

#ifndef YDIST_SAMPLES
#    define YDIST_SAMPLES 100000000L
#endif

#define ZMAX (WIDE_K * RCDT_Z_ENTRIES + WIDE_K - 1) /* 9471 */
#define NBIN (2 * (RCDT_Z_ENTRIES + 1) * 8)

static long double ld_sqrt(long double x)
{
    long double r;
    int it;
    if (x <= 0)
        return 0;
    r = x > 1 ? x : 1;
    for (it = 0; it < 200; it++)
        r = 0.5L * (r + x / r);
    return r;
}

static long double row_value(int i)
{
    const long double two32 = 4294967296.0L;
    if (i < 0)
        return two32 * two32 * two32;
    if (i >= RCDT_Z_ENTRIES)
        return 0.0L;
    return (long double)SHUTTLE_RCDT_Z[i][0] +
           (long double)SHUTTLE_RCDT_Z[i][1] * two32 +
           (long double)SHUTTLE_RCDT_Z[i][2] * two32 * two32;
}

static int bin_of(int32_t z)
{
    int a = z < 0 ? -z : z;
    int sgn = z < 0 ? 1 : 0;
    return (sgn * (RCDT_Z_ENTRIES + 1) + (a >> 8)) * 8 + ((a & 255) >> 5);
}

int main(void)
{
    static long double prob[2 * ZMAX + 1];
    static long cnt[2 * ZMAX + 1];
    long double pbin[NBIN], ebin[NBIN], acc = 0.0L, tot = 0.0L;
    long double m1 = 0, m2 = 0, m4 = 0, m8 = 0, e1 = 0, e2 = 0, e4 = 0;
    long double chi = 0.0L, std1, std2, std4, merged_e = 0.0L;
    long cbin[NBIN], merged_c = 0, n = 0, calls = 0, exhausted = 0;
    int x, y, b, dof = 0, fail = 0;
    const long double two64 = 18446744073709551616.0L;
    static poly ybuf[KVEC];
    uint8_t seed[SECRETSEEDBYTES];

    /* exact emitted law */
    memset(prob, 0, sizeof(prob));
    for (x = 0; x <= RCDT_Z_ENTRIES; x++) {
        long double px = (row_value(x - 1) - row_value(x)) /
                         (row_value(-1));
        for (y = 0; y < WIDE_K; y++) {
            long double w = px * (long double)approx_exp_accept_q64(x, y) /
                            two64 / (long double)WIDE_K;
            int z = WIDE_K * x + y;
            if (z == 0) {
                prob[ZMAX] += w / 2;
                acc += w / 2;
            } else {
                prob[ZMAX + z] += w / 2;
                prob[ZMAX - z] += w / 2;
                acc += w;
            }
        }
    }
    for (b = 0; b < 2 * ZMAX + 1; b++) {
        prob[b] /= acc;
        tot += prob[b];
    }

    /* sample */
    memset(cnt, 0, sizeof(cnt));
    while (n < YDIST_SAMPLES) {
        int p, i;
        long c = calls++;
        for (i = 0; i < SECRETSEEDBYTES; i++)
            seed[i] = (uint8_t)(c >> (8 * (i & 7))) ^ (uint8_t)(0x5A + i);
        exhausted += sample_y(ybuf, seed);
        for (p = 0; p < KVEC; p++)
            for (i = 0; i < N; i++) {
                int32_t z = ybuf[p].coeffs[i];
                if (z < -ZMAX || z > ZMAX) {
                    printf("value out of support: %d\n", (int)z);
                    return 1;
                }
                cnt[ZMAX + z]++;
            }
        n += (long)KVEC * N;
    }

    /* (1) chi-square */
    memset(pbin, 0, sizeof(pbin));
    memset(cbin, 0, sizeof(cbin));
    for (b = -ZMAX; b <= ZMAX; b++) {
        pbin[bin_of(b)] += prob[ZMAX + b];
        cbin[bin_of(b)] += cnt[ZMAX + b];
    }
    for (b = 0; b < NBIN; b++) {
        ebin[b] = pbin[b] * (long double)n;
        if (ebin[b] < 50.0L) {
            merged_e += ebin[b];
            merged_c += cbin[b];
            continue;
        }
        chi += ((long double)cbin[b] - ebin[b]) *
               ((long double)cbin[b] - ebin[b]) / ebin[b];
        dof++;
    }
    if (merged_e > 0) {
        chi += ((long double)merged_c - merged_e) *
               ((long double)merged_c - merged_e) / merged_e;
        dof++;
    }
    dof -= 1;
    {
        long double zs = (chi - dof) / ld_sqrt(2.0L * dof);
        printf("SHUTTLE-%d SampleY: n=%ld samples (%ld calls), "
               "exhausted=%ld\n",
               SHUTTLE_MODE, n, calls, exhausted);
        printf("  chi-square = %.1Lf, dof = %d, z = %.2Lf (merged tail: "
               "exp %.1Lf obs %ld)\n",
               chi, dof, zs, merged_e, merged_c);
        if (zs > 5.0L || zs < -5.0L)
            fail = 1;
    }

    /* (2) moments */
    for (b = -ZMAX; b <= ZMAX; b++) {
        long double z = (long double)b, z2 = z * z;
        e1 += prob[ZMAX + b] * z;
        e2 += prob[ZMAX + b] * z2;
        e4 += prob[ZMAX + b] * z2 * z2;
        m8 += prob[ZMAX + b] * z2 * z2 * z2 * z2;
        m1 += (long double)cnt[ZMAX + b] * z;
        m2 += (long double)cnt[ZMAX + b] * z2;
        m4 += (long double)cnt[ZMAX + b] * z2 * z2;
    }
    m1 /= n;
    m2 /= n;
    m4 /= n;
    std1 = ld_sqrt(e2 / n);
    std2 = ld_sqrt((e4 - e2 * e2) / n);
    std4 = ld_sqrt((m8 - e4 * e4) / n);
    printf("  mean   %.4Lf (exact %.4Lf, %.2Lf se)\n", m1, e1,
           (m1 - e1) / std1);
    printf("  E[z^2] %.2Lf (exact %.2Lf, %.2Lf se)\n", m2, e2,
           (m2 - e2) / std2);
    printf("  E[z^4] %.6Le (exact %.6Le, %.2Lf se)\n", m4, e4,
           (m4 - e4) / std4);
    if ((m1 - e1) / std1 > 6 || (m1 - e1) / std1 < -6 ||
        (m2 - e2) / std2 > 6 || (m2 - e2) / std2 < -6 ||
        (m4 - e4) / std4 > 6 || (m4 - e4) / std4 < -6)
        fail = 1;
    if (exhausted != 0)
        fail = 1;
    printf("  total probability %.15Lf, acceptance %.10Lf\n", tot, acc);
    printf("%s\n", fail ? "test_ydist: FAIL" : "test_ydist: PASS");
    return fail;
}
