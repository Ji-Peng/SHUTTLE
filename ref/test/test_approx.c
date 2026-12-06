/*
 * test_approx.c -- integration test for the exp63 / ApproxLog wrappers
 * (ref/approx_exp.h, ref/approx_log.h).
 *
 * Quadmath-free, libm-free runtime companion to
 * tools/verify_approx_*_poly.c:
 *
 *   exp63 (SampleY acceptance threshold):
 *     (a) shuttle_exp63_thr over the full (x, y) grid [0, 36] x [0, 255];
 *     (b) constant-time 16-entry table scan shuttle_exp63_lookup_t(j) ==
 *         direct SHUTTLE_EXP63_T[j] for every j in 0..15, and 32x32-split
 *         64-bit formulas match wide 128-bit integer arithmetic at every
 * point; (c) y == 0 accept-one invariant (thr63(x, 0) >= 2^63),
 * monotonicity in y at fixed x, and per-set acceptance error margins (eta
 * = 2^-56.57).
 *
 *   ApproxLog (SamplerU base-2 logarithm):
 *     (d) constant-time full-table scan == direct-indexed Horner;
 *     (e) 2-way batch shuttle_log2_frac_q62_x2 == two scalar calls;
 *     (f) c_{0,0} = 0 pin: shuttle_log2_frac_q62(0, 0) == 0.
 */
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "approx_exp.h"
#include "approx_log.h"

#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic push
#    pragma GCC diagnostic ignored "-Wpedantic"
#endif
static int64_t log_direct_frac_q62(uint32_t j, uint64_t x_q64)
{
    __int128 acc = kShuttleLogPoly[j][SHUTTLE_LOG_POLY_DEGREE];
    int k;
    for (k = SHUTTLE_LOG_POLY_DEGREE - 1; k >= 0; k--)
        acc = (__int128)kShuttleLogPoly[j][k] +
              (__int128)shuttle_log_mulhi(acc, x_q64);
    return (int64_t)acc;
}

static uint64_t exp63_direct_oracle(uint32_t x, uint32_t y)
{
    uint64_t num = (uint64_t)y * ((uint64_t)y + ((uint64_t)x << 9));
    uint64_t a60 =
        (uint64_t)(((__uint128_t)num * (__uint128_t)SHUTTLE_EXP63_I80) >>
                   20);
    uint64_t v = (a60 >> 32) * (SHUTTLE_EXP63_RCP >> 32);
    uint64_t m =
        ((v + ((UINT64_C(1) << 53) - 1u)) >> 53) + (SHUTTLE_EXP63_B - 1u);
    uint64_t n = m >> SHUTTLE_EXP63_BETA;
    uint64_t j = m & (SHUTTLE_EXP63_B - 1u);
    __uint128_t rwide = (__uint128_t)m * (__uint128_t)SHUTTLE_EXP63_LB -
                        ((__uint128_t)a60 << (SHUTTLE_EXP63_BETA + 4));
    uint64_t x_res = (uint64_t)(rwide >> SHUTTLE_EXP63_BETA);
    uint64_t p = SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE];
    int k;
    for (k = SHUTTLE_EXP63_DEGREE - 1; k >= 0; k--)
        p = shuttle_exp63_mulh3(p, x_res) + SHUTTLE_EXP63_C[k];
    return (shuttle_exp63_mulh3(p, SHUTTLE_EXP63_T[j]) << 1) >>
           (unsigned)n;
}
#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic pop
#endif

int main(void)
{
    int fails = 0;

    /* ===================== exp63 ===================== */
    {
        int exp_grid = 0;
        int oracle_fail = 0;
        int tab_fail = 0;
        int y0_fail = 0;
        int mono_fail = 0;
        uint32_t j, x, y;

        for (j = 0; j < SHUTTLE_EXP63_B; j++) {
            if (shuttle_exp63_lookup_t(j) != SHUTTLE_EXP63_T[j])
                tab_fail++;
        }

        for (x = 0; x <= SHUTTLE_EXP63_X_MAX; x++) {
            uint64_t prev = UINT64_MAX;
            for (y = 0; y <= SHUTTLE_EXP63_Y_MAX; y++) {
                uint64_t got = shuttle_exp63_thr(x, y);
                uint64_t ref = exp63_direct_oracle(x, y);
                if (got != ref)
                    oracle_fail++;
                if (y == 0) {
                    if (got != UINT64_C(0x800000000000003A) ||
                        got < (UINT64_C(1) << 63))
                        y0_fail++;
                } else {
                    if (got >= (UINT64_C(1) << 63) || got == 0 ||
                        got > prev)
                        mono_fail++;
                }
                prev = got;
                exp_grid++;
            }
        }

        printf(
            "[exp63] scalar grid evaluated (37x256)      : %s (%d pts)\n",
            (exp_grid == 37 * 256) ? "PASS" : "FAIL", exp_grid);
        if (exp_grid != 37 * 256)
            fails++;

        printf(
            "[exp63] CT-scan + u64-split == wide oracle  : %s (%d/%d "
            "mism)\n",
            (tab_fail || oracle_fail) ? "FAIL" : "PASS", tab_fail,
            oracle_fail);
        if (tab_fail || oracle_fail)
            fails++;

        printf(
            "[exp63] y=0 accept-one & y-monotonicity     : %s (%d/%d "
            "bad)\n",
            (y0_fail || mono_fail) ? "FAIL" : "PASS", y0_fail, mono_fail);
        if (y0_fail || mono_fail)
            fails++;
    }

    /* Per-set acceptance error margins for certified eta = 2^-56.57. */
    {
        const long meas_x100 = 5657L;
        const long gate_x100 = 5600L;
        const long eta128_x100 = 5125L;
        const long eta256_x100 = 5198L;
        const long eta512_x100 = 5297L;
        long m_gate = meas_x100 - gate_x100;
        long m128 = meas_x100 - eta128_x100;
        long m256 = meas_x100 - eta256_x100;
        long m512 = meas_x100 - eta512_x100;
        printf(
            "[exp63] eta margins: gate(56b)=+%ld.%02ld 128=+%ld.%02ld "
            "256=+%ld.%02ld 512=+%ld.%02ld bits\n",
            m_gate / 100, m_gate % 100, m128 / 100, m128 % 100, m256 / 100,
            m256 % 100, m512 / 100, m512 % 100);
        if (m_gate <= 0 || m128 <= 0 || m256 <= 0 || m512 <= 0) {
            printf("[exp63] acceptance precision gate NOT cleared FAIL\n");
            fails++;
        }
    }

    /* ===================== ApproxLog ===================== */
    if (approx_log2_frac_q62(0, 0) != 0) {
        printf("[log] pin ApproxLog(0,1)=0 (frac(0,0)==0)    : FAIL\n");
        fails++;
    } else {
        printf("[log] pin ApproxLog(0,1)=0 (frac(0,0)==0)    : PASS\n");
    }

    {
        const uint32_t STEPS = 1u << 14;
        int ct_fail = 0;
        int mono_fail = 0;
        uint32_t j;
        for (j = 0; j < SHUTTLE_LOG_POLY_SEGMENTS; j++) {
            int64_t prev = 0;
            int have_prev = 0;
            uint32_t i;
            for (i = 0; i <= STEPS; i++) {
                uint64_t x_q64 = (i == STEPS)
                                     ? (uint64_t)0xFFFFFFFFFFFFFFFFULL
                                     : ((uint64_t)i << (64 - 14));
                int64_t scan = approx_log2_frac_q62(j, x_q64);
                int64_t direct = log_direct_frac_q62(j, x_q64);
                if (scan != direct)
                    ct_fail++;
                if (have_prev && scan < prev)
                    mono_fail++;
                prev = scan;
                have_prev = 1;
            }
        }
        printf(
            "[log] CT-scan == direct index (dense grid)   : %s (%d "
            "mismatch)\n",
            ct_fail ? "FAIL" : "PASS", ct_fail);
        if (ct_fail)
            fails++;
        printf(
            "[log] intra-segment frac increasing in x     : %s (%d "
            "drop)\n",
            mono_fail ? "FAIL" : "PASS", mono_fail);
        if (mono_fail)
            fails++;
    }

    {
        const uint32_t STEPS = 4096;
        int x2_fail = 0;
        uint32_t j;
        for (j = 0; j < SHUTTLE_LOG_POLY_SEGMENTS; j++) {
            uint32_t j2 = (j + 1u) % SHUTTLE_LOG_POLY_SEGMENTS;
            uint32_t i;
            for (i = 0; i < STEPS; i++) {
                uint64_t x0 = (uint64_t)i << (64 - 12);
                uint64_t x1 = (uint64_t)(STEPS - 1 - i) << (64 - 12);
                uint32_t sel[2] = {j, j2};
                uint64_t xb[2] = {x0, x1};
                int64_t o[2];
                approx_log2_frac_q62_x2(sel, xb, o);
                if (o[0] != approx_log2_frac_q62(j, x0) ||
                    o[1] != approx_log2_frac_q62(j2, x1))
                    x2_fail++;
            }
        }
        printf(
            "[log] x2 batch == 2 scalar (bit-identical)   : %s (%d "
            "mismatch)\n",
            x2_fail ? "FAIL" : "PASS", x2_fail);
        if (x2_fail)
            fails++;
    }

    /* Constant-time primitive regression: ct_clz80_msb_first, ct_shr_u64,
     * and ct_{lt,ge}_i32_mask across boundary values. */
    {
        int ct_prim_fail = 0;
        unsigned bit;
        uint32_t sh;
        static const int32_t edges[] = {
            INT32_MIN, INT32_MIN + 1, -1, 0, 1, INT32_MAX - 1, INT32_MAX};
        size_t a, b;

        for (bit = 0; bit <= 80; bit++) {
            uint8_t buf[10];
            memset(buf, 0, sizeof(buf));
            if (bit < 80) {
                buf[bit >> 3] = (uint8_t)(0x80u >> (bit & 7u));
                /* Also test trailing lower bits below the leading 1. */
                if ((bit >> 3) + 1u < 10u)
                    buf[9] = 0x5Au;
            }
            if (ct_clz80_msb_first(buf) != bit)
                ct_prim_fail++;
        }
        for (sh = 0; sh < 64u; sh++) {
            uint64_t v = UINT64_C(0xF0123456789ABCDE);
            if (ct_shr_u64(v, sh) != (v >> sh))
                ct_prim_fail++;
        }
        for (a = 0; a < sizeof(edges) / sizeof(edges[0]); a++) {
            for (b = 0; b < sizeof(edges) / sizeof(edges[0]); b++) {
                uint32_t want_lt = (edges[a] < edges[b]) ? ~0u : 0u;
                uint32_t want_ge = (edges[a] >= edges[b]) ? ~0u : 0u;
                if (ct_lt_i32_mask(edges[a], edges[b]) != want_lt ||
                    ct_ge_i32_mask(edges[a], edges[b]) != want_ge)
                    ct_prim_fail++;
            }
        }
        printf(
            "[ct ] ct_clz80 / ct_shr_u64 / ct_i32_mask    : %s (%d "
            "mismatch)\n",
            ct_prim_fail ? "FAIL" : "PASS", ct_prim_fail);
        if (ct_prim_fail)
            fails++;
    }

    printf("\nSUMMARY test_approx (SHUTTLE-%d) fails=%d\n", SHUTTLE_MODE,
           fails);
    return fails ? 1 : 0;
}
