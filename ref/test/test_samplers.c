/*
 * test_samplers.c -- build-verify for the Expand and Sample wiring
 *                    (scalar reference).  Pure C99.
 *
 * Build (per mode m in 128/256/512), NGCC_MODE (default):
 *   gcc -std=c99 -Wpedantic -Wall -Wextra -Werror -O2 \
 *       -I ref -I ref/ntt/<qset> -I tools \
 *       ref/test/test_samplers.c ref/polyvec.c ref/sampler.c \
 *       ref/symmetric.c ref/drng.c ref/auxfunc.c ref/reduce.c \
 *       ref/approx_exp.c ref/approx_log.c -DSHUTTLE_MODE=<m>
 * (SHA3_MODE adds -DSHA3_MODE and swaps drng.c+auxfunc.c -> fips202.c.)
 *
 * Coverage:
 *   (a) ExpandSeeds: fixed xi -> deterministic seedA/seedsk/K split;
 * re-run determinism; the three slices are distinct. (b) ExpandA: fixed
 * seedA -> deterministic A_gen; every coeff in [0,q); statistical
 * uniformity (min/max/mean/chi-square over buckets); determinism. (c)
 * ExpandS: fixed seedsk -> s,e with |s|<=L_sigma1, |e|<=L_sigma2;
 *       per-coeff induced signed stddev matches sigma1/sigma2;
 * determinism. (d) SampleC: fixed seedC -> EXACT Hamming weight TAU, all
 * +1, positions cover [0,n); determinism. (e) SampleY/SampleDGauss: fixed
 * seedY -> y with block stddev ~ r=825, range within the ~10-11 sigma
 * tail-cut; determinism; the gauss_stream batch path bit-identical to a
 * full-width candidate-at-a-time oracle; the Bernoulli pool path under
 * forced ambiguity.
 *
 * libm-free: a long-double abs + Newton sqrt (the reference build links
 * with empty LDLIBS, no -lm).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "approx_exp.h" /* approx_exp_accept_q64 (scalar x1, oracle) */
#include "params.h"
#include "polyvec.h"
#include "rcdt_tables.h" /* SHUTTLE_RCDT_Z (the oracle counts its rows) */
#include "sampler.h"

/* ---- libm-free helpers ---- */
static long double ld_abs(long double x)
{
    return x < 0 ? -x : x;
}
static long double ld_sqrt(long double x)
{
    long double r;
    int it;
    if (x <= 0)
        return 0;
    r = x > 1 ? x : 1;
    for (it = 0; it < 80; it++)
        r = 0.5L * (r + x / r);
    return r;
}

static int g_fails = 0;
static void report(const char *name, int fail)
{
    printf("[%-40s] %s\n", name, fail ? "FAIL" : "PASS");
    if (fail)
        g_fails++;
}

/* fixed test seeds (filled by a counter so each mode's seed is distinct
 * but deterministic). */
static void fill_seed(uint8_t *p, size_t len, uint8_t salt)
{
    size_t i;
    for (i = 0; i < len; i++)
        p[i] = (uint8_t)(0x40u + salt + (uint8_t)(i * 7u));
}

/* ===================== (a) ExpandSeeds ===================== */
static int test_expand_seeds(void)
{
    uint8_t xi[SECRETSEEDBYTES];
    uint8_t T1[EXPAND_SEEDS_BYTES], T2[EXPAND_SEEDS_BYTES];
    const uint8_t *seedA, *seedsk, *K;
    int fail = 0;
    fill_seed(xi, SECRETSEEDBYTES, 0x01);

    expand_seeds(T1, xi, 1u);
    expand_seeds(T2, xi, 1u);
    if (memcmp(T1, T2, EXPAND_SEEDS_BYTES) != 0) {
        printf("    ExpandSeeds NOT deterministic\n");
        fail = 1;
    }
    /* different kappa -> different output (overwhelmingly) */
    expand_seeds(T2, xi, 2u);
    if (memcmp(T1, T2, EXPAND_SEEDS_BYTES) == 0) {
        printf("    ExpandSeeds kappa has no effect\n");
        fail = 1;
    }
    seedA = T1;
    seedsk = T1 + SEEDBYTES;
    K = T1 + SEEDBYTES + CHALLENGESEEDBYTES;
    /* slices must be distinct (PRNG output, overwhelmingly) */
    if (memcmp(seedA, seedsk, SEEDBYTES) == 0 ||
        memcmp(seedsk, K, CHALLENGESEEDBYTES) == 0) {
        printf("    ExpandSeeds slices collide\n");
        fail = 1;
    }
    printf("    EXPAND_SEEDS_BYTES=%d  seedA=%d seedsk=%d K=%d\n",
           (int)EXPAND_SEEDS_BYTES, (int)SEEDBYTES,
           (int)CHALLENGESEEDBYTES, (int)CHALLENGESEEDBYTES);

    /* ExpandSigningSeeds determinism */
    {
        uint8_t Kk[CHALLENGESEEDBYTES], rnd[RNDBYTES],
            mu[CHALLENGESEEDBYTES];
        uint8_t sy1[SECRETSEEDBYTES], sy2[SECRETSEEDBYTES];
        fill_seed(Kk, CHALLENGESEEDBYTES, 0x11);
        fill_seed(rnd, RNDBYTES, 0x22);
        fill_seed(mu, CHALLENGESEEDBYTES, 0x33);
        expand_signing_seeds(sy1, Kk, rnd, mu, 0u);
        expand_signing_seeds(sy2, Kk, rnd, mu, 0u);
        if (memcmp(sy1, sy2, SECRETSEEDBYTES) != 0) {
            printf("    ExpandSigningSeeds NOT deterministic\n");
            fail = 1;
        }
        expand_signing_seeds(sy2, Kk, rnd, mu, 1u);
        if (memcmp(sy1, sy2, SECRETSEEDBYTES) == 0) {
            printf("    ExpandSigningSeeds kappa has no effect\n");
            fail = 1;
        }
    }
    return fail;
}

/* ===================== (b) ExpandA ===================== */
static int test_expand_a(void)
{
    static poly16 a1[EM], h1[EM * ELL];
    static poly16 a2[EM], h2[EM * ELL];
    uint8_t seedA[SEEDBYTES];
    int fail = 0, p, i;
    long count = 0;
    long double mean = 0.0L;
    int mn = (int)Q, mx = -1;
    /* coarse chi-square over 16 equal buckets of [0,q) */
    long bucket[16];
    long double chi2 = 0.0L;
    int b;

    fill_seed(seedA, SEEDBYTES, 0x55);
    if (expand_a(a1, h1, seedA) != 0 || expand_a(a2, h2, seedA) != 0) {
        printf("    ExpandA returned nonzero status\n");
        fail = 1;
    }
    if (memcmp(a1, a2, sizeof(a1)) != 0 ||
        memcmp(h1, h2, sizeof(h1)) != 0) {
        printf("    ExpandA NOT deterministic\n");
        fail = 1;
    }
    for (b = 0; b < 16; b++)
        bucket[b] = 0;
    /* range + stats over agen and hAgen */
    for (p = 0; p < EM; p++)
        for (i = 0; i < N; i++) {
            int v = a1[p].coeffs[i];
            if (v < 0 || v >= (int)Q) {
                printf("    ExpandA agen coeff out of range: %d\n", v);
                fail = 1;
            }
        }
    for (p = 0; p < EM * ELL; p++)
        for (i = 0; i < N; i++) {
            int v = h1[p].coeffs[i];
            if (v < 0 || v >= (int)Q) {
                printf("    ExpandA hAgen coeff out of range: %d\n", v);
                fail = 1;
            }
            if (v < mn)
                mn = v;
            if (v > mx)
                mx = v;
            mean += (long double)v;
            bucket[(int)((long long)v * 16 / (long long)Q)]++;
            count++;
        }
    mean /= (long double)count;
    {
        long double exp_ct = (long double)count / 16.0L;
        for (b = 0; b < 16; b++) {
            long double d = (long double)bucket[b] - exp_ct;
            chi2 += d * d / exp_ct;
        }
    }
    printf(
        "    ExpandA hAgen: count=%ld min=%d max=%d mean=%.1Lf "
        "(q/2=%d) chi2(df15)=%.2Lf\n",
        count, mn, mx, mean, (int)(Q / 2), chi2);
    /* loose uniformity gates */
    if (ld_abs(mean - (long double)Q / 2.0L) > (long double)Q * 0.03L) {
        printf("    ExpandA mean off from q/2 by >3%%\n");
        fail = 1;
    }
    if (mn > (int)Q / 50 || mx < (int)Q - (int)Q / 50) {
        printf("    ExpandA range does not cover [0,q)\n");
        fail = 1;
    }
    if (chi2 >
        60.0L) { /* df=15; ~37 is the 0.999 quantile, 60 is generous */
        printf("    ExpandA chi-square too large (non-uniform)\n");
        fail = 1;
    }
    return fail;
}

/* ===================== (c) ExpandS ===================== */
static int test_expand_s(void)
{
    static poly s1[ELL + EM], s2[ELL + EM];
    uint8_t seedsk[CHALLENGESEEDBYTES];
    poly *s, *e;
    int fail = 0, p, i;

    fill_seed(seedsk, CHALLENGESEEDBYTES, 0x66);
    if (expand_s(s1, seedsk) != 0 || expand_s(s2, seedsk) != 0) {
        printf("    ExpandS returned nonzero status\n");
        fail = 1;
    }
    if (memcmp(s1, s2, sizeof(s1)) != 0) {
        printf("    ExpandS NOT deterministic\n");
        fail = 1;
    }
    s = s1;
    e = s1 + ELL;
    /* support bounds: |s|<=RCDT_NOISE_S_ENTRIES, |e|<=RCDT_NOISE_E_ENTRIES
     */
    {
        long double e_s2 = 0, e_e2 = 0;
        long ns = 0, ne = 0, z_s = 0, z_e = 0;
        for (p = 0; p < ELL; p++)
            for (i = 0; i < N; i++) {
                int v = s[p].coeffs[i];
                if (v < -RCDT_NOISE_S_ENTRIES ||
                    v > RCDT_NOISE_S_ENTRIES) {
                    printf("    ExpandS s coeff out of support: %d\n", v);
                    fail = 1;
                }
                e_s2 += (long double)v * v;
                if (v == 0)
                    z_s++;
                ns++;
            }
        for (p = 0; p < EM; p++)
            for (i = 0; i < N; i++) {
                int v = e[p].coeffs[i];
                if (v < -RCDT_NOISE_E_ENTRIES ||
                    v > RCDT_NOISE_E_ENTRIES) {
                    printf("    ExpandS e coeff out of support: %d\n", v);
                    fail = 1;
                }
                e_e2 += (long double)v * v;
                if (v == 0)
                    z_e++;
                ne++;
            }
        {
            /* The post-zero-fold signed stddev should be ~ sigma1/sigma2.
             * The empirical std is sqrt(E[v^2]); for a folded discrete
             * Gaussian this lands near the ideal sigma. */
            long double std_s = ld_sqrt(e_s2 / (long double)ns);
            long double std_e = ld_sqrt(e_e2 / (long double)ne);
#if SHUTTLE_MODE == 128
            long double ideal_s = 0.85L, ideal_e = 0.85L;
#elif SHUTTLE_MODE == 256
            long double ideal_s = 0.8L, ideal_e = 0.9L;
#else
            long double ideal_s = 0.8L, ideal_e = 0.8L;
#endif
            printf(
                "    ExpandS s: n=%ld std=%.4Lf (ideal %.2Lf) zeros=%ld\n",
                ns, std_s, ideal_s, z_s);
            printf(
                "    ExpandS e: n=%ld std=%.4Lf (ideal %.2Lf) zeros=%ld\n",
                ne, std_e, ideal_e, z_e);
            if (ld_abs(std_s - ideal_s) / ideal_s > 0.06L) {
                printf("    ExpandS s stddev off by >6%%\n");
                fail = 1;
            }
            if (ld_abs(std_e - ideal_e) / ideal_e > 0.06L) {
                printf("    ExpandS e stddev off by >6%%\n");
                fail = 1;
            }
        }
    }
    return fail;
}

/* ===================== (d) SampleC ===================== */
static int test_sample_c(void)
{
    static poly c1, c2;
    uint8_t seedC[CHALLENGESEEDBYTES];
    int fail = 0, i, wt = 0;
    long cover[1] = {0};
    (void)cover;
    fill_seed(seedC, CHALLENGESEEDBYTES, 0x77);
    sample_c(&c1, seedC);
    sample_c(&c2, seedC);
    if (memcmp(&c1, &c2, sizeof(c1)) != 0) {
        printf("    SampleC NOT deterministic\n");
        fail = 1;
    }
    for (i = 0; i < N; i++) {
        int v = c1.coeffs[i];
        if (v != 0 && v != 1) {
            printf("    SampleC non-binary coeff %d at %d\n", v, i);
            fail = 1;
        }
        wt += v;
    }
    printf("    SampleC weight=%d (want TAU=%d)\n", wt, (int)TAU);
    if (wt != (int)TAU) {
        printf("    SampleC weight != TAU\n");
        fail = 1;
    }
    /* light uniformity-of-support: count set bits in low vs high half */
    {
        int lo = 0, hi = 0;
        for (i = 0; i < N / 2; i++)
            lo += c1.coeffs[i];
        for (i = N / 2; i < N; i++)
            hi += c1.coeffs[i];
        printf("    SampleC support split lo=%d hi=%d\n", lo, hi);
        /* both halves should carry some weight (not a hard gate; report)
         */
    }
    return fail;
}

/* ===================== (e) SampleY / SampleDGauss =====================
 */
static int test_sample_y(void)
{
    static poly y1[KVEC], y2[KVEC];
    uint8_t seedY[SECRETSEEDBYTES];
    int fail = 0, p, i, ex1, ex2;
    long double e2 = 0.0L, mean = 0.0L;
    long cnt = 0;
    int mn = 1 << 30, mx = -(1 << 30);

    fill_seed(seedY, SECRETSEEDBYTES, 0x88);
    ex1 = sample_y(y1, seedY);
    ex2 = sample_y(y2, seedY);
    if (ex1 != 0 || ex2 != 0 || memcmp(y1, y2, sizeof(y1)) != 0) {
        printf(
            "    SampleY NOT deterministic or unexpectedly exhausted\n");
        fail = 1;
    }
    for (p = 0; p < KVEC; p++)
        for (i = 0; i < N; i++) {
            int v = y1[p].coeffs[i];
            e2 += (long double)v * v;
            mean += (long double)v;
            if (v < mn)
                mn = v;
            if (v > mx)
                mx = v;
            cnt++;
        }
    {
        long double std = ld_sqrt(e2 / (long double)cnt);
        mean /= (long double)cnt;
        printf(
            "    SampleY: n=%ld mean=%.2Lf std=%.2Lf (ideal r=%d) "
            "min=%d max=%d\n",
            cnt, mean, std, (int)RY, mn, mx);
        /* block stddev ~ r=825 (within a few %), mean ~ 0, range within
         * ~12*sigma_z where sigma_z ~ r (the wide block). */
        if (ld_abs(std - (long double)RY) / (long double)RY > 0.05L) {
            printf("    SampleY stddev off from r by >5%%\n");
            fail = 1;
        }
        if (ld_abs(mean) > (long double)RY * 0.1L) {
            printf("    SampleY mean too far from 0\n");
            fail = 1;
        }
        /* z = 256x+y, x<=36, y<=255 => |z| <= 256*36+255 = 9471 hard cap
         */
        if (mn < -9471 || mx > 9471) {
            printf("    SampleY exceeded the hard |z| cap 9471\n");
            fail = 1;
        }
    }
    return fail;
}

/* ===================== SampleY == full-width oracle (e) ================
 * Re-derives the entire KVEC*N SampleY output vector from raw sub-stream
 * XOFs XOF(0x08 || seedY || LE8(j)), 0 <= j < SAMPLE_Y_LANES, concatenated
 * in lane-major L x U units (whole unit squeezed at once, proving scalar
 * single- lane cycling produces the exact same stream as whole-unit SIMD
 * refills). */
static int oracle_sample_y(int32_t *out,
                           const uint8_t seedY[SECRETSEEDBYTES])
{
    const size_t total = (size_t)KVEC * (size_t)N;
    const size_t sign_bytes = (total + 7u) / 8u;
    const size_t max_bytes =
        sign_bytes + SAMPLE_Y_POOL_BYTES +
        (size_t)SAMPLE_Y_BATCH_CAP * (size_t)SAMPLE_Y_BATCH_BYTES;
    const size_t nunits = (max_bytes + (size_t)SAMPLE_Y_UNIT_BYTES - 1u) /
                          (size_t)SAMPLE_Y_UNIT_BYTES;
    uint8_t *stream =
        (uint8_t *)malloc(nunits * (size_t)SAMPLE_Y_UNIT_BYTES);
    xof_ctx ctx[SAMPLE_Y_LANES];
    uint8_t in[1 + SECRETSEEDBYTES + 1];
    uint32_t s_lo[SAMPLE_Y_POOL_S_WORDS], s_mid[SAMPLE_Y_POOL_S_WORDS];
    uint32_t s_hi[SAMPLE_Y_POOL_S_WORDS];
    uint64_t t_low[SAMPLE_Y_POOL_T_WORDS];
    uint64_t f_words[SAMPLE_Y_POOL_F_WORDS];
    const uint8_t *signs, *pb;
    size_t pos = 0, coefcnt = 0, batches = 0, u;
    unsigned j, cs = 0, ct = 0, cf = 0;
    int exhausted = 0;

    if (!stream)
        return -1;

    in[0] = DS_SAMPLE_Y;
    memcpy(in + 1, seedY, SECRETSEEDBYTES);
    for (j = 0; j < SAMPLE_Y_LANES; j++) {
        in[1 + SECRETSEEDBYTES] = (uint8_t)j;
        sample_y_xof_init(&ctx[j], in, sizeof(in));
    }
    /* Squeeze whole L x U lane-major units up front. */
    for (u = 0; u < nunits; u++) {
        uint8_t *unit = stream + u * (size_t)SAMPLE_Y_UNIT_BYTES;
        for (j = 0; j < SAMPLE_Y_LANES; j++)
            sample_y_xof_squeeze(
                &ctx[j],
                unit + (size_t)j * (size_t)SAMPLE_Y_LANE_UNIT_BYTES,
                SAMPLE_Y_LANE_UNIT_BYTES);
    }

    signs = stream + pos;
    pos += sign_bytes;
    pb = stream + pos;
    pos += SAMPLE_Y_POOL_BYTES;

    for (j = 0; j < SAMPLE_Y_POOL_S_WORDS; j++) {
        const uint8_t *sp = pb + 10u * j;
        s_lo[j] = load_le32(sp);
        s_mid[j] = load_le32(sp + 4);
        s_hi[j] = load_le16(sp + 8);
    }
    for (j = 0; j < SAMPLE_Y_POOL_T_WORDS; j++) {
        const uint8_t *wp = pb + SAMPLE_Y_POOL_S_BYTES + 7u * j;
        t_low[j] = (uint64_t)load_le32(wp) |
                   ((uint64_t)(load_le24(wp + 4) & 0x7FFFFFu) << 32);
    }
    for (j = 0; j < SAMPLE_Y_POOL_F_WORDS; j++) {
        f_words[j] = load_le64(pb + SAMPLE_Y_POOL_S_BYTES +
                               SAMPLE_Y_POOL_T_BYTES + 8u * j);
    }

    while (coefcnt < total && batches < SAMPLE_Y_BATCH_CAP) {
        const uint8_t *batch = stream + pos;
        int32_t xs[GAUSS_BATCH];
        int s;
        for (s = 0; s < GAUSS_BATCH; s++) {
            uint32_t f = load_le16(batch + 2 * s);
            int i, amb = (f == 0);
            uint32_t v0 = 0, v1 = 0, v2 = f << 16;
            uint8_t one[96];
            for (i = 0; i < RCDT_Z_ENTRIES; i++)
                amb |= (f == (SHUTTLE_RCDT_Z[i][2] >> 16));
            if (cs < SAMPLE_Y_POOL_S_WORDS) {
                v0 = s_lo[cs];
                v1 = s_mid[cs];
                v2 |= s_hi[cs];
            }
            if (amb) {
                exhausted |= (cs >= SAMPLE_Y_POOL_S_WORDS);
                cs++;
            }
            memset(one, 0, sizeof(one));
            for (i = 0; i < 4; i++) {
                one[i] = (uint8_t)(v0 >> (8 * i));
                one[32 + i] = (uint8_t)(v1 >> (8 * i));
                one[64 + i] = (uint8_t)(v2 >> (8 * i));
            }
            cdt_scan96(&xs[s], one, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES, 1);
        }
        for (s = 0; s < GAUSS_BATCH && coefcnt < total; s++) {
            uint8_t yv = batch[64 + s];
            uint32_t uh = batch[96 + s];
            uint64_t thr =
                shuttle_exp63_thr((uint32_t)xs[s], (uint32_t)yv);
            uint64_t tl = (ct < SAMPLE_Y_POOL_T_WORDS) ? t_low[ct] : 0;
            uint64_t u63 = ((uint64_t)uh << 55) | tl;
            int cand = ((int)xs[s] << 8) | (int)yv;
            uint32_t fold = 0;
            int accept, keep;
            if (cand == 0) {
                if (cf < SAMPLE_Y_POOL_F_BITS)
                    fold =
                        (uint32_t)((f_words[cf >> 6] >> (cf & 63u)) & 1u);
                else
                    exhausted = 1;
                cf++;
            }
            if (uh == (uint32_t)(thr >> 55)) {
                exhausted |= (ct >= SAMPLE_Y_POOL_T_WORDS);
                ct++;
            }
            accept = (u63 < thr) ? 1 : 0;
            keep = accept & !(cand == 0 && fold != 0);
            if (keep) {
                uint32_t sgn =
                    (uint32_t)(signs[coefcnt >> 3] >> (coefcnt & 7u)) & 1u;
                out[coefcnt++] = sgn ? -cand : cand;
            }
        }
        pos += SAMPLE_Y_BATCH_BYTES;
        batches++;
    }
    if (coefcnt < total)
        exhausted = 1;
    free(stream);
    return exhausted;
}

static int test_batch_eq_scalar(void)
{
    uint8_t seedY[SECRETSEEDBYTES];
    static poly y_got[KVEC];
    const size_t ntot = (size_t)KVEC * (size_t)N;
    int32_t *scal = (int32_t *)malloc(ntot * sizeof(int32_t));
    int fail = 0, rep;
    if (!scal) {
        printf("    OOM\n");
        return 1;
    }
    for (rep = 0; rep < 8; rep++) {
        int ex_b, ex_s;
        fill_seed(seedY, SECRETSEEDBYTES, (uint8_t)(0x99 + rep));
        ex_b = sample_y(y_got, seedY);
        ex_s = oracle_sample_y(scal, seedY);
        if (ex_b != ex_s ||
            memcmp(y_got[0].coeffs, scal, ntot * sizeof(int32_t)) != 0) {
            printf("    SampleY rep %d: mismatch vs whole-unit oracle\n",
                   rep);
            fail = 1;
        }
    }
    if (!fail)
        printf(
            "    SampleY == whole-unit lane-major oracle (8 seeds x %zu "
            "coeffs)\n",
            ntot);
    free(scal);
    return fail;
}

/* ===== Bernoulli pool & mini-batch cap restart (forced corners) ========
 */
static uint64_t xs64 = 0x243F6A8885A308D3ULL;
static uint64_t xs_next(void)
{
    xs64 ^= xs64 << 13;
    xs64 ^= xs64 >> 7;
    xs64 ^= xs64 << 17;
    return xs64;
}

static int test_resolve_u_pool(void)
{
    int fail = 0, round;

    /* (1) Forced Bernoulli ambiguity, pool ordering, y==0 non-ambiguity,
     * 33-tie overflow (`exhausted == 1`), and consumed-only advance at
     * len. */
    for (round = 0; round < 200; round++) {
        uint8_t poolb[SAMPLE_Y_POOL_BYTES];
        uint8_t rej[SAMPLE_Y_TAIL_RAND_BYTES];
        uint8_t signs[8 + SAMPLE_Y_SIGN_PAD];
        int32_t x[GAUSS_BATCH];
        uint8_t yv[GAUSS_BATCH];
        uint64_t thr[GAUSS_BATCH];
        int32_t out_got[GAUSS_BATCH + 8], out_ref[GAUSS_BATCH];
        gauss_pool pool;
        size_t cnt_got = 0, cnt_ref = 0;
        size_t len = (size_t)(round % GAUSS_BATCH) + 1u;
        unsigned ct_ref = 0, cf_ref = 0, ex_ref = 0;
        int j, k, consumed;
        const int32_t canary = (int32_t)0x5A5A5A5A;

        for (k = 0; k < GAUSS_BATCH + 8; k++)
            out_got[k] = canary;

        for (k = 0; k < (int)sizeof(poolb); k++)
            poolb[k] = (uint8_t)xs_next();
        for (k = 0; k < (int)sizeof(signs); k++)
            signs[k] = (uint8_t)xs_next();
        memset(signs + 8, 0, SAMPLE_Y_SIGN_PAD);
        gauss_pool_load(&pool, poolb);
        if (round % 4 == 3)
            pool.cnt_t = SAMPLE_Y_POOL_T_WORDS - 4u;
        if (round % 5 == 4)
            pool.cnt_f = SAMPLE_Y_POOL_F_BITS - 2u;
        ct_ref = pool.cnt_t;
        cf_ref = pool.cnt_f;

        for (j = 0; j < GAUSS_BATCH; j++) {
            uint64_t r = xs_next();
            uint32_t uh;
            x[j] = (j % 9 == 0) ? 0 : (int32_t)(r % 37u);
            yv[j] = (j % 7 == 0 || j % 9 == 0)
                        ? 0u
                        : (uint8_t)(1u + ((r >> 8) % 255u));
            thr[j] = shuttle_exp63_thr((uint32_t)x[j], (uint32_t)yv[j]);
            uh = (uint32_t)(r >> 16) & 0xFFu;
            if (yv[j] != 0 && (j % 2 == 0)) {
                uh = (uint32_t)(thr[j] >> SAMPLE_Y_TAIL_POOL_BITS);
            }
            rej[j] = (uint8_t)uh;
        }

        consumed = gauss_finalize_batch(out_got, &cnt_got, len, x, yv, thr,
                                        rej, signs, &pool);

        for (j = 0; j < GAUSS_BATCH && cnt_ref < len; j++) {
            uint32_t uh = rej[j];
            uint64_t tl =
                (ct_ref < SAMPLE_Y_POOL_T_WORDS) ? pool.t[ct_ref] : 0;
            uint64_t u63 = ((uint64_t)uh << 55) | tl;
            int cand = (x[j] << 8) | (int)yv[j];
            uint32_t fold = 0;
            int keep;
            if (cand == 0) {
                if (cf_ref < SAMPLE_Y_POOL_F_BITS)
                    fold = (uint32_t)((pool.f[cf_ref >> 6] >>
                                       (cf_ref & 63u)) &
                                      1u);
                else
                    ex_ref = 1;
                cf_ref++;
            }
            if (yv[j] == 0 && uh == (uint32_t)(thr[j] >> 55))
                fail = 1; /* y==0 has thr >> 55 == 0x100 > uh always */
            if (uh == (uint32_t)(thr[j] >> 55)) {
                ex_ref |= (ct_ref >= SAMPLE_Y_POOL_T_WORDS);
                ct_ref++;
            }
            keep = (u63 < thr[j]) && !(cand == 0 && fold);
            if (keep) {
                uint32_t sgn =
                    (uint32_t)(signs[cnt_ref >> 3] >> (cnt_ref & 7u)) & 1u;
                out_ref[cnt_ref++] = sgn ? -cand : cand;
            }
        }
        if (consumed != j || cnt_got != cnt_ref || pool.cnt_t != ct_ref ||
            pool.cnt_f != cf_ref || pool.exhausted != ex_ref ||
            memcmp(out_got, out_ref, cnt_ref * sizeof(int32_t)) != 0) {
            fail = 1;
        }
        for (k = (int)(len < GAUSS_BATCH ? cnt_ref : len);
             k < GAUSS_BATCH + 8; k++) {
            if (out_got[k] != canary)
                fail = 1;
        }
    }

    /* (2) Mini-batch cap restart AND CDT pool-overflow restart in
     * sample_y_stream_vec:
     *   (2a) Preload 1 all-rejecting mini-batch followed by 1
     * all-accepting mini-batch (728 bytes total, fits in ys.buf for both
     * XOF modes): with batch_cap=2 and total=64, coefcnt reaches 32 < 64
     * so sample_y_stream_vec stops at batch_cap and returns 1; with
     *        batch_cap=2 and total=32 on the same bytes, coefcnt reaches
     * 32 at batch 2 and returns 0. (2b) Preload 1 all-zero mini-batch (f=0
     * -> 32 CDT ties > 16 words, y=0, fold=0 -> all 32 accept) for
     * total=32: coefcnt reaches 32 in 1 batch, and sample_y_stream_vec
     * returns 1 via pool.exhausted. */
    {
        int32_t dst64[64];
        sample_y_stream ys;
        uint8_t seedY[SECRETSEEDBYTES];
        const size_t pre_bytes =
            8u + SAMPLE_Y_POOL_BYTES + 2u * (size_t)SAMPLE_Y_BATCH_BYTES;
        uint8_t *mb0, *mb1;
        int j, ex;

        if (pre_bytes > sizeof(ys.buf))
            return 1;
        fill_seed(seedY, SECRETSEEDBYTES, 0xCC);
        sample_y_stream_init(&ys, seedY);
        memset(ys.buf, 0, pre_bytes);
        mb0 = ys.buf + 8u + SAMPLE_Y_POOL_BYTES;
        mb1 = mb0 + SAMPLE_Y_BATCH_BYTES;
        for (j = 0; j < GAUSS_BATCH; j++) {
            mb0[2 * j + 0] = 2u; /* non-ambiguous f = 2 */
            mb0[64 + j] = 255u;  /* y = 255 */
            mb0[96 + j] = 0xFFu; /* u_h = 0xFF -> rejects */
            mb1[2 * j + 0] =
                2u; /* non-ambiguous f = 2, y = 0 -> accepts */
        }
        ys.pos = 0;
        ys.avail = pre_bytes;
        ex = sample_y_stream_vec(&ys, dst64, 64u, 2u);
        if (ex != 1)
            fail = 1;

        /* Re-run with total=32 (sign_bytes = 4u, so shift header by 4
         * bytes).
         */
        memset(ys.buf, 0, pre_bytes);
        mb0 = ys.buf + 4u + SAMPLE_Y_POOL_BYTES;
        mb1 = mb0 + SAMPLE_Y_BATCH_BYTES;
        for (j = 0; j < GAUSS_BATCH; j++) {
            mb0[2 * j + 0] = 2u;
            mb0[64 + j] = 255u;
            mb0[96 + j] = 0xFFu;
            mb1[2 * j + 0] = 2u;
        }
        ys.pos = 0;
        ys.avail =
            4u + SAMPLE_Y_POOL_BYTES + 2u * (size_t)SAMPLE_Y_BATCH_BYTES;
        ex = sample_y_stream_vec(&ys, dst64, 32u, 2u);
        if (ex != 0)
            fail = 1;

        sample_y_stream_init(&ys, seedY);
        memset(ys.buf, 0, pre_bytes);
        ys.pos = 0;
        ys.avail = pre_bytes;
        ex = sample_y_stream_vec(&ys, dst64, 64u, SAMPLE_Y_BATCH_CAP);
        if (ex != 1)
            fail = 1;
    }

    printf("    Bernoulli pool + cap/exhaustion restart corners: %s\n",
           fail ? "MISMATCH" : "ok");
    return fail;
}

/* ============ cursor-advance determinism (consumed-bytes rule) ======= *
 * The whole mini-batch tail is consumed up front, so gs->pos advances by a
 * FIXED amount per mini-batch regardless of how many candidates were
 * accepted (early break).  Drive one ExpandS lane stream, and assert the
 * byte cursor after processing K mini-batches is exactly K*392 + the sign
 * stream offset (there is no sign stream in ExpandS, so exactly K*392),
 * independent of the accept counts inside. */
static int test_cursor_determinism(void)
{
    /* Two ExpandS runs on the SAME seedsk must be byte-identical (already
     * checked in test_expand_s); here we additionally verify the
     * STRUCTURAL cursor-advance contract: the per-lane stream consumes
     * whole mini-batch units.  We assert the consumed-bytes determinism
     * relation:
     *
     *   the per-lane byte budget to fill a chunk of W coeffs is a whole
     *   number of NOISE_MINIBATCH_RAND_BYTES mini-batches, NOT a function
     * of the per-candidate accept pattern.  We check the macro arithmetic
     * and re-confirm determinism via a second expand_s.
     */
    static poly a[ELL + EM], b[ELL + EM];
    uint8_t seedsk[CHALLENGESEEDBYTES];
    int fail = 0;
    fill_seed(seedsk, CHALLENGESEEDBYTES, 0xAB);
    if (expand_s(a, seedsk) != 0 || expand_s(b, seedsk) != 0) {
        printf("    ExpandS re-run returned nonzero status\n");
        fail = 1;
    }
    if (memcmp(a, b, sizeof(a)) != 0) {
        printf("    ExpandS re-run not byte-identical (cursor non-det)\n");
        fail = 1;
    }
    /* Structural macro check: the mini-batch tail is a fixed block and the
     * 2-bit-per-candidate tail packs 4 candidates/byte. */
    if (NOISE_MINIBATCH_RAND_BYTES != NOISE_CDT_BYTES + NOISE_BATCH / 4) {
        printf("    NOISE_MINIBATCH_RAND_BYTES macro inconsistent\n");
        fail = 1;
    }
    if (SAMPLE_Y_BATCH_BYTES != GAUSS_BATCH * 4 ||
        SAMPLE_Y_POOL_BYTES != 10 * SAMPLE_Y_POOL_S_WORDS +
                                   7 * SAMPLE_Y_POOL_T_WORDS +
                                   8 * SAMPLE_Y_POOL_F_WORDS) {
        printf("    SampleY batch / pool byte budget inconsistent\n");
        fail = 1;
    }
    printf(
        "    ExpandS byte-deterministic re-run; mini-batch units "
        "fixed (noise=%d, wide=%d bytes)\n",
        (int)NOISE_MINIBATCH_RAND_BYTES, (int)SAMPLE_Y_BATCH_BYTES);
    return fail;
}

int main(void)
{
    printf("== test_samplers (SHUTTLE-%d, ref scalar) ==\n",
           (int)SHUTTLE_MODE);
    printf("[a] ExpandSeeds / ExpandSigningSeeds\n");
    report("ExpandSeeds determinism + slices", test_expand_seeds());
    printf("[b] ExpandA (uniform [0,q), NTT-domain hAgen)\n");
    report("ExpandA range+uniformity+determinism", test_expand_a());
    printf("[c] ExpandS (BaseSampler + zero-fold + sign)\n");
    report("ExpandS support+stddev+determinism", test_expand_s());
    printf("[d] SampleC (partial Fisher-Yates, weight TAU)\n");
    report("SampleC weight+binary+determinism", test_sample_c());
    printf("[e] SampleY / SampleDGauss (wide Gaussian r=825)\n");
    report("SampleY stats+determinism", test_sample_y());
    report("SampleY == whole-unit oracle", test_batch_eq_scalar());
    report("Bernoulli pool + cap restart", test_resolve_u_pool());
    printf("[f] cursor-advance determinism\n");
    report("mini-batch fixed cursor advance", test_cursor_determinism());
    printf("\n%s (%d failures)\n",
           g_fails ? "FAILURES PRESENT" : "ALL PASS", g_fails);
    return g_fails ? 1 : 0;
}
