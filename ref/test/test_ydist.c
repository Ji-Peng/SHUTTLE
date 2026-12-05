/*
 * test_ydist.c -- large-sample distribution gate for SampleY.
 *
 * Draws YDIST_SAMPLES wide-Gaussian coefficients through sample_y (fresh
 * seed per call) and validates the empirical output against BOTH: (A) the
 * exact emitted law of the pool-format sampler (derived from
 *       SHUTTLE_RCDT_Z and min(shuttle_exp63_thr(x, y), 2^63) / 2^63,
 * halved at z = 0 and split evenly across +/-), and (B) the ideal discrete
 * Gaussian D_{Z, 825} (rho(z) = exp(-z^2 / (2*825^2))).
 *
 * Checks:
 *   (1) L1 / total-variation distance between the emitted law and D_{Z,
 * 825} is below 1e-16 (~2^-53); (2) chi-square over 2 x 37 x 8 bins (bins
 * with expected count < 50 merged) has |X^2 - dof| / sqrt(2 dof) < 5
 * against both the exact emitted law and ideal D_{Z, 825}; (3) empirical
 * mean, E[z^2], and E[z^4] lie within 6 standard errors of both the exact
 * emitted moments and the ideal D_{Z, 825} moments; (4) zero pool or cap
 * exhaustions across all calls.
 *
 * Pure C99 and libm-free (uses long-double Newton sqrt and Taylor+squaring
 * exp so the reference build links with empty LDLIBS).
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

static long double ld_abs(long double x)
{
    return x < 0.0L ? -x : x;
}

static long double ld_sqrt(long double x)
{
    long double r;
    int it;
    if (x <= 0.0L)
        return 0.0L;
    r = x > 1.0L ? x : 1.0L;
    for (it = 0; it < 200; it++)
        r = 0.5L * (r + x / r);
    return r;
}

/* exp(-t) for t >= 0 in long double without -lm: scale u = -t / 1024 (|u|
 * < 0.1 across the entire Gaussian tail), sum 32 Taylor terms, and square
 * 10 times. */
static long double ld_exp_neg(long double t)
{
    long double u = -t / 1024.0L;
    long double term = 1.0L;
    long double sum = 1.0L;
    int k;
    for (k = 1; k <= 32; k++) {
        term *= u / (long double)k;
        sum += term;
    }
    for (k = 0; k < 10; k++)
        sum *= sum;
    return sum;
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

static int check_law(const char *label, const long double *prob,
                     long double tail_mass, const long *cnt, long n)
{
    long double pbin[NBIN], ebin[NBIN];
    long double m1 = 0, m2 = 0, m4 = 0, m8 = 0, e1 = 0, e2 = 0, e4 = 0;
    long double chi = 0.0L, std1, std2, std4,
                merged_e = tail_mass * (long double)n;
    long cbin[NBIN], merged_c = 0;
    int b, dof = 0, fail = 0;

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
    if (merged_e > 0.0L) {
        chi += ((long double)merged_c - merged_e) *
               ((long double)merged_c - merged_e) / merged_e;
        dof++;
    }
    dof -= 1;
    {
        long double zs = (chi - dof) / ld_sqrt(2.0L * dof);
        printf(
            "  [%s] chi-square = %.1Lf, dof = %d, z = %.2Lf "
            "(merged tail: exp %.1Lf obs %ld)\n",
            label, chi, dof, zs, merged_e, merged_c);
        if (zs > 5.0L || zs < -5.0L)
            fail = 1;
    }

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
    printf("  [%s] mean   %.4Lf (ref %.4Lf, %.2Lf se)\n", label, m1, e1,
           (m1 - e1) / std1);
    printf("  [%s] E[z^2] %.2Lf (ref %.2Lf, %.2Lf se)\n", label, m2, e2,
           (m2 - e2) / std2);
    printf("  [%s] E[z^4] %.6Le (ref %.6Le, %.2Lf se)\n", label, m4, e4,
           (m4 - e4) / std4);
    if (ld_abs((m1 - e1) / std1) > 6.0L ||
        ld_abs((m2 - e2) / std2) > 6.0L || ld_abs((m4 - e4) / std4) > 6.0L)
        fail = 1;
    return fail;
}

int main(void)
{
    static long double prob_emit[2 * ZMAX + 1];
    static long double prob_ideal[2 * ZMAX + 1];
    static long cnt[2 * ZMAX + 1];
    long double acc = 0.0L, tot = 0.0L, z_norm = 1.0L, tail_ideal = 0.0L;
    long double tvd = 0.0L;
    long n = 0, calls = 0, exhausted = 0;
    int x, y, b, fail = 0;
    const uint64_t scale63 = UINT64_C(1) << 63;
    const long double two63 = 9223372036854775808.0L;
    const long double two_r2 = 2.0L * (long double)RY * (long double)RY;
    static poly ybuf[KVEC];
    uint8_t seed[SECRETSEEDBYTES];

    /* (A) Exact emitted law of SampleY (exp63 Q63 + 96-bit RCDT_Z). */
    memset(prob_emit, 0, sizeof(prob_emit));
    for (x = 0; x <= RCDT_Z_ENTRIES; x++) {
        long double px = (row_value(x - 1) - row_value(x)) / row_value(-1);
        for (y = 0; y < WIDE_K; y++) {
            uint64_t thr = shuttle_exp63_thr((uint32_t)x, (uint32_t)y);
            if (thr > scale63)
                thr = scale63;
            long double w =
                px * ((long double)thr / two63) / (long double)WIDE_K;
            int z = WIDE_K * x + y;
            if (z == 0) {
                prob_emit[ZMAX] += w / 2.0L;
                acc += w / 2.0L;
            } else {
                prob_emit[ZMAX + z] += w / 2.0L;
                prob_emit[ZMAX - z] += w / 2.0L;
                acc += w;
            }
        }
    }
    for (b = 0; b < 2 * ZMAX + 1; b++) {
        prob_emit[b] /= acc;
        tot += prob_emit[b];
    }

    /* (B) Ideal discrete Gaussian D_{Z, 825}. */
    for (b = 1; b <= 15000; b++) {
        long double w =
            ld_exp_neg((long double)b * (long double)b / two_r2);
        z_norm += 2.0L * w;
        if (b > ZMAX)
            tail_ideal += 2.0L * w;
    }
    tail_ideal /= z_norm;
    prob_ideal[ZMAX] = 1.0L / z_norm;
    for (b = 1; b <= ZMAX; b++) {
        long double p =
            ld_exp_neg((long double)b * (long double)b / two_r2) / z_norm;
        prob_ideal[ZMAX + b] = p;
        prob_ideal[ZMAX - b] = p;
    }

    for (b = -ZMAX; b <= ZMAX; b++)
        tvd += ld_abs(prob_emit[ZMAX + b] - prob_ideal[ZMAX + b]);
    tvd = 0.5L * (tvd + tail_ideal);

    /* Sample through production sample_y. */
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

    printf(
        "SHUTTLE-%d SampleY: n=%ld samples (%ld calls), exhausted=%ld\n",
        SHUTTLE_MODE, n, calls, exhausted);
    printf(
        "  TVD(emitted, D_{Z,%d}) = %.3Le, acceptance = %.10Lf, sum = "
        "%.15Lf\n",
        (int)RY, tvd, acc, tot);

    if (tvd > 1.0e-16L)
        fail = 1;
    fail |= check_law("emitted", prob_emit, 0.0L, cnt, n);
    fail |= check_law("D_{Z,825}", prob_ideal, tail_ideal, cnt, n);
    if (exhausted != 0)
        fail = 1;

    printf("%s\n", fail ? "test_ydist: FAIL" : "test_ydist: PASS");
    return fail;
}
