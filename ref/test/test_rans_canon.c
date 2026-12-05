/*
 * test_rans_canon.c -- exhaustive canonicity gate for the rANS signature
 * container (fixed-size, zero-padded, no length field).
 *
 * Strong unforgeability needs sigDecode to be injective on accepted byte
 * strings.  For this codec that follows from three decoder checks (initial
 * states in [L, 256L), terminal states == L, zero padding) and two table
 * properties, which this test checks for every table of the parameter
 * set (rans.c is included so the static decode tables are visible):
 *
 *   T1  FREQ / CDF / SLOT and the packed decode entries agree, and the
 *       decode biases of every symbol are exactly 0 .. freq-1, so one
 *       decode step is a bijection from {x in [L, 256L) : sym(x) = s} onto
 *       [freq_s * L/M, 256 * freq_s * L/M).
 *   T2  for EVERY state x of that range and every slot, the encoder step
 *       (reciprocal multiply) equals the exact division form, lands in
 *       [L, 256L), and the decoder step maps it back to x.
 *   T3  the real shuttle_rans_decode, run over ALL 2^31 initial states of
 * a one-symbol stream of each model, accepts exactly one container per
 *       symbol, and that container is the encoder output.
 *
 * Given T1 and T2 the renormalisation is forced as well: a decoder step
 * leaves x' in [X/256, X) with X = 256 * freq_s * L/M and reads k bytes
 * until x >= L; the k with (x >> 8k) in [X/256, X) is unique, and it is
 * the number of bytes the encoder emits.  Walking back from the terminal
 * states therefore reconstructs every byte, so an accepted container
 * equals the encoding of its decoded symbols.
 *
 * Runs for about a minute per parameter set; `make check-rans-canon`.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rans.c"

static unsigned long g_bad = 0;

static void fail(const char *what, const char *tbl, long a,
                 unsigned long b)
{
    if (g_bad < 8)
        printf("  FAIL: %s %s (%ld, %lu)\n", tbl, what, a, b);
    g_bad++;
}

static void check_table(const char *nm, int lo, int n,
                        const uint16_t *freq, const uint16_t *cdf,
                        const uint32_t *rcp, const uint8_t *rsh,
                        const uint32_t *bias, const uint8_t *slot,
                        const rans_esym *et, const rans_dsym *dt)
{
    unsigned sum = 0;
    unsigned long long cnt = 0;
    unsigned v;
    int s;

    /* T1 */
    for (s = 0; s < n; s++) {
        uint32_t want_f7m1 = ((uint32_t)freq[s] << 7) - 1u;
        uint32_t want_rcp = (freq[s] == 1) ? 0x80000000u : rcp[s];
        uint16_t want_rsh32 =
            (freq[s] == 1) ? 31u : (uint16_t)(32u + rsh[s]);
        uint32_t want_hbias =
            (freq[s] == 1) ? (cdf[s] + PSCALE - 1u) : cdf[s];
        if (freq[s] < 1 || cdf[s] != sum || bias[s] != want_hbias)
            fail("freq/cdf", nm, s, sum);
        if (et[s].f7m1 != want_f7m1 || et[s].rcp != want_rcp ||
            et[s].bias != cdf[s] || et[s].m_freq != PSCALE - freq[s] ||
            et[s].rsh32 != want_rsh32)
            fail("encode entry", nm, s, et[s].f7m1);
        sum += freq[s];
    }
    if (sum != PSCALE || cdf[n] != PSCALE)
        fail("frequency sum", nm, n, sum);
    for (v = 0; v < PSCALE; v++) {
        s = slot[v];
        if (s >= n || cdf[s] > v || v >= cdf[s + 1]) {
            fail("slot", nm, s, v);
            continue;
        }
        if (rans_dsym_sym(dt[v]) != lo + s ||
            rans_dsym_freq(dt[v]) != freq[s] ||
            rans_dsym_bias(dt[v]) != v - cdf[s])
            fail("decode entry", nm, s, v);
    }

    /* T2 */
    for (s = 0; s < n; s++) {
        uint32_t f = freq[s], c = cdf[s];
        uint64_t x0 = (uint64_t)f * (RANS_L >> PB), x1 = x0 << 8, x;
        for (x = x0; x < x1; x++) {
            uint32_t q = (uint32_t)((x * et[s].rcp) >> et[s].rsh32);
            uint32_t e = (uint32_t)x + et[s].bias + q * et[s].m_freq;
            uint32_t want =
                (uint32_t)(x / f) * PSCALE + c + (uint32_t)(x % f);
            uint32_t val = e & (PSCALE - 1);
            uint32_t d = rans_dsym_freq(dt[val]) * (e >> PB) +
                         rans_dsym_bias(dt[val]);
            if (e != want || !rans_state_in_range(e) || (e >> PB) != q ||
                d != x || rans_dsym_sym(dt[val]) != lo + s)
                fail("encode/decode step", nm, s, (unsigned long)x);
            cnt++;
        }
    }
    printf("  %-4s tables consistent; %llu encoder states inverted\n", nm,
           cnt);
}

/* which: 0 = Q0, 1 = Qs, 2 = hint.  Container = state of the unused stream
 * (must be L), the 4-byte state under test, then zero bytes. */
static void check_one_symbol(int which, int lo, int n)
{
    int32_t q0[1], qs[1], hh[1];
    uint8_t in[12], enc[12];
    unsigned long acc = 0, noncanon = 0, notone = 0, padded = 0;
    unsigned long *per = calloc((size_t)n, sizeof *per);
    size_t nq0 = which == 0, nqs = which == 1, nh = which == 2;
    uint64_t x;
    int i;

    if (per == NULL)
        exit(2);
    for (x = RANS_L; x < ((uint64_t)RANS_L << 8); x++) {
        size_t consumed, elen;
        int32_t sym;
        memset(in, 0, sizeof in);
        in[1] = 0x80; /* big-endian RANS_L */
        in[4] = (uint8_t)(x >> 24);
        in[5] = (uint8_t)(x >> 16);
        in[6] = (uint8_t)(x >> 8);
        in[7] = (uint8_t)x;
        if (shuttle_rans_decode(q0, qs, hh, nq0, nqs, nh, in, sizeof in,
                                &consumed) != 0)
            continue;
        acc++;
        sym = which == 0 ? q0[0] : which == 1 ? qs[0] : hh[0];
        per[sym - lo]++;
        if (shuttle_rans_encode(enc, &elen, sizeof enc, q0, qs, hh, nq0,
                                nqs, nh) != 0 ||
            elen != consumed || memcmp(enc, in, consumed) != 0)
            noncanon++;
        /* a non-zero byte anywhere in the padding must reject */
        for (i = (int)consumed; i < (int)sizeof in; i++) {
            size_t c2;
            in[i] = 1;
            padded += shuttle_rans_decode(q0, qs, hh, nq0, nqs, nh, in,
                                          sizeof in, &c2) == 0;
            in[i] = 0;
        }
    }
    for (i = 0; i < n; i++)
        notone += per[i] != 1;
    free(per);
    printf(
        "  model %d: %lu of 2^31 one-symbol containers accepted "
        "(alphabet %d), %lu non-canonical, %lu with non-zero padding\n",
        which, acc, n, noncanon, padded);
    if (notone != 0 || noncanon != 0 || padded != 0 ||
        acc != (unsigned long)n)
        fail("one-symbol containers", "model", which,
             notone + noncanon + padded);
}

int main(void)
{
    printf("== SHUTTLE-%d test_rans_canon ==\n", SHUTTLE_MODE);
    check_table("Q0", RANS_Q0_LO, RANS_Q0_N, RANS_Q0_FREQ, RANS_Q0_CDF,
                RANS_Q0_RCP, RANS_Q0_RSH, RANS_Q0_BIAS, RANS_Q0_SLOT,
                rans_q0_esym, rans_q0_dsym);
    check_table("Qs", RANS_QS_LO, RANS_QS_N, RANS_QS_FREQ, RANS_QS_CDF,
                RANS_QS_RCP, RANS_QS_RSH, RANS_QS_BIAS, RANS_QS_SLOT,
                rans_qs_esym, rans_qs_dsym);
    check_table("hint", RANS_HINT_LO, RANS_HINT_N, RANS_HINT_FREQ,
                RANS_HINT_CDF, RANS_HINT_RCP, RANS_HINT_RSH,
                RANS_HINT_BIAS, RANS_HINT_SLOT, rans_hint_esym,
                rans_hint_dsym);
    check_one_symbol(0, RANS_Q0_LO, RANS_Q0_N);
    check_one_symbol(1, RANS_QS_LO, RANS_QS_N);
    check_one_symbol(2, RANS_HINT_LO, RANS_HINT_N);
    printf("== SHUTTLE-%d test_rans_canon: %s ==\n", SHUTTLE_MODE,
           g_bad ? "FAIL" : "PASS");
    return g_bad != 0;
}
