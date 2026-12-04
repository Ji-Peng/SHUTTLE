/*
 * test_sm3xof.c -- differential test comparing sm3xof against drng.c, plus
 * unit tests for the 440-bit big-endian word-wise arithmetic helpers.
 *
 * Verifies that:
 *   1. sm3xof_inc_bn55 and sm3xof_plus_bn55 match byte-wise 440-bit
 *      arithmetic mod 2^440 on all edge inputs (all-0x00, all-0xFF,
 * carries across every byte and 64-bit/32-bit limb boundary, MSB
 * transitions, aliased operands) and random inputs;
 *   2. sm3xof_init / sm3xof_squeeze produces identical output bytes and
 *      consistent internal (V, C, ctr) state to drng.c's
 *      init_random_number / get_random_number(..., out_len * 8), while
 *      deferring C derivation and post-squeeze state updates until needed.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "drng.h"
#include "sm3xof.h"

static uint64_t g_rng = 0x9e3779b97f4a7c15ULL;

static uint32_t next_u32(void)
{
    uint64_t x = g_rng;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    g_rng = x;
    return (uint32_t)(x >> 32);
}

static void fill_rand(uint8_t *buf, size_t len)
{
    size_t i;
    for (i = 0; i < len; i++) {
        buf[i] = (uint8_t)(next_u32() & 0xFFu);
    }
}

/* Reference byte-wise 440-bit increment mod 2^440. */
static void ref_inc_bn55(uint8_t bn[SM3XOF_SEEDLEN])
{
    unsigned int carry = 1u;
    size_t len = SM3XOF_SEEDLEN;
    for (; len != 0; len--) {
        unsigned int sum = (unsigned int)bn[len - 1] + carry;
        bn[len - 1] = (uint8_t)(sum & 0xFFu);
        carry = sum >> 8;
    }
}

/* Reference byte-wise four-operand 440-bit addition mod 2^440. */
static void ref_plus_bn55(uint8_t bn1[SM3XOF_SEEDLEN],
                          const uint8_t bn2[SM3XOF_SEEDLEN],
                          const uint8_t bn3[SM3XOF_SEEDLEN],
                          const uint8_t bn4[SM3XOF_SEEDLEN])
{
    unsigned int carry = 0u;
    size_t len = SM3XOF_SEEDLEN;
    for (; len != 0; len--) {
        unsigned int sum = (unsigned int)bn1[len - 1] + bn2[len - 1] +
                           bn3[len - 1] + bn4[len - 1] + carry;
        bn1[len - 1] = (uint8_t)(sum & 0xFFu);
        carry = sum >> 8;
    }
}

static int check_inc_case(const uint8_t in[SM3XOF_SEEDLEN],
                          const char *label)
{
    uint8_t got[SM3XOF_SEEDLEN];
    uint8_t exp[SM3XOF_SEEDLEN];

    memcpy(got, in, SM3XOF_SEEDLEN);
    memcpy(exp, in, SM3XOF_SEEDLEN);
    sm3xof_inc_bn55(got);
    ref_inc_bn55(exp);
    if (memcmp(got, exp, SM3XOF_SEEDLEN) != 0) {
        printf("  [FAIL] sm3xof_inc_bn55 mismatch (%s)\n", label);
        return 0;
    }
    return 1;
}

static int check_plus_case(const uint8_t a[SM3XOF_SEEDLEN],
                           const uint8_t b[SM3XOF_SEEDLEN],
                           const uint8_t c[SM3XOF_SEEDLEN],
                           const uint8_t d[SM3XOF_SEEDLEN],
                           const char *label)
{
    uint8_t got[SM3XOF_SEEDLEN];
    uint8_t exp[SM3XOF_SEEDLEN];

    memcpy(got, a, SM3XOF_SEEDLEN);
    memcpy(exp, a, SM3XOF_SEEDLEN);
    sm3xof_plus_bn55(got, b, c, d);
    ref_plus_bn55(exp, b, c, d);
    if (memcmp(got, exp, SM3XOF_SEEDLEN) != 0) {
        printf("  [FAIL] sm3xof_plus_bn55 mismatch (%s)\n", label);
        return 0;
    }
    return 1;
}

static void set_limb_pattern(uint8_t dst[SM3XOF_SEEDLEN], uint64_t val)
{
    size_t off;
    for (off = SM3XOF_SEEDLEN; off > 7u; off -= 8u) {
        sm3xof_store_be64(dst + off - 8u, val);
    }
    sm3xof_store_be56(dst, val);
}

static int test_bn55_unit(void)
{
    static const uint64_t edge_words[] = {
        0x0000000000000000ULL, 0x0000000000000001ULL,
        0x7FFFFFFFFFFFFFFFULL, 0x8000000000000000ULL,
        0x8000000000000001ULL, 0xFFFFFFFFFFFFFFFDULL,
        0xFFFFFFFFFFFFFFFEULL, 0xFFFFFFFFFFFFFFFFULL};
    static const size_t limb_starts[] = {0u, 7u, 15u, 23u, 31u, 39u, 47u};
    uint8_t a[SM3XOF_SEEDLEN];
    uint8_t b[SM3XOF_SEEDLEN];
    uint8_t c[SM3XOF_SEEDLEN];
    uint8_t d[SM3XOF_SEEDLEN];
    size_t i, j, k;
    int ok = 1;

    /* inc_bn55: all-0x00, all-0xFF, all-0xFE, and word patterns. */
    memset(a, 0x00, sizeof(a));
    ok &= check_inc_case(a, "all-0x00");
    memset(a, 0xFF, sizeof(a));
    ok &= check_inc_case(a, "all-0xFF");
    memset(a, 0xFE, sizeof(a));
    ok &= check_inc_case(a, "all-0xFE");

    for (i = 0; i < sizeof(edge_words) / sizeof(edge_words[0]); i++) {
        set_limb_pattern(a, edge_words[i]);
        ok &= check_inc_case(a, "uniform-word-pattern");
    }

    /* inc_bn55: carry propagation across every single byte boundary 0..54,
     * including every 64-bit limb boundary (7, 15, 23, 31, 39, 47). */
    for (i = 0; i < SM3XOF_SEEDLEN; i++) {
        memset(a, 0x00, sizeof(a));
        memset(a + i, 0xFF, SM3XOF_SEEDLEN - i);
        ok &= check_inc_case(a, "trailing-0xFF-zero-prefix");

        memset(a, 0x7F, sizeof(a));
        memset(a + i, 0xFF, SM3XOF_SEEDLEN - i);
        ok &= check_inc_case(a, "trailing-0xFF-7F-prefix");

        memset(a, 0x80, sizeof(a));
        memset(a + i, 0xFF, SM3XOF_SEEDLEN - i);
        ok &= check_inc_case(a, "trailing-0xFF-80-prefix");
    }

    /* inc_bn55: sequential increments across wraparound mod 2^440. */
    memset(a, 0xFF, sizeof(a));
    a[SM3XOF_SEEDLEN - 1] = 0xF0u;
    memcpy(b, a, sizeof(a));
    for (i = 0; i < 32u; i++) {
        sm3xof_inc_bn55(a);
        ref_inc_bn55(b);
        if (memcmp(a, b, SM3XOF_SEEDLEN) != 0) {
            printf("  [FAIL] sm3xof_inc_bn55 sequential wrap step=%zu\n",
                   i);
            ok = 0;
        }
    }

    /* plus_bn55: all-0x00, all-0xFF (max carry 3 across every limb), and
     * single-limb / cross-limb boundary carry combinations. */
    memset(a, 0x00, sizeof(a));
    memset(b, 0x00, sizeof(b));
    memset(c, 0x00, sizeof(c));
    memset(d, 0x00, sizeof(d));
    ok &= check_plus_case(a, b, c, d, "all-zero");

    memset(a, 0xFF, sizeof(a));
    memset(b, 0xFF, sizeof(b));
    memset(c, 0xFF, sizeof(c));
    memset(d, 0xFF, sizeof(d));
    ok &= check_plus_case(a, b, c, d, "all-0xFF");

    /* Sweep edge word combinations across all 4 operands (hits carries
     * 0, 1, 2, 3 and MSB flip cases at every limb boundary). */
    for (i = 0; i < sizeof(edge_words) / sizeof(edge_words[0]); i++) {
        set_limb_pattern(a, edge_words[i]);
        for (j = 0; j < sizeof(edge_words) / sizeof(edge_words[0]); j++) {
            set_limb_pattern(b, edge_words[j]);
            for (k = 0; k < sizeof(edge_words) / sizeof(edge_words[0]);
                 k++) {
                set_limb_pattern(c, edge_words[k]);
                set_limb_pattern(
                    d, edge_words[(i + j + k) % (sizeof(edge_words) /
                                                 sizeof(edge_words[0]))]);
                ok &= check_plus_case(a, b, c, d, "edge-word-grid");
            }
        }
    }

    /* Targeted carry across each limb boundary with carries 1, 2, 3. */
    for (i = 0; i < sizeof(limb_starts) / sizeof(limb_starts[0]); i++) {
        size_t pos = limb_starts[i];
        memset(a, 0x00, sizeof(a));
        memset(b, 0x00, sizeof(b));
        memset(c, 0x00, sizeof(c));
        memset(d, 0x00, sizeof(d));
        memset(a + pos, 0xFF, SM3XOF_SEEDLEN - pos);
        b[SM3XOF_SEEDLEN - 1] = 0x01u;
        ok &= check_plus_case(a, b, c, d, "limb-boundary-carry1");

        memset(b + pos, 0xFF, SM3XOF_SEEDLEN - pos);
        c[SM3XOF_SEEDLEN - 1] = 0x02u;
        ok &= check_plus_case(a, b, c, d, "limb-boundary-carry2");

        memset(c + pos, 0xFF, SM3XOF_SEEDLEN - pos);
        memset(d + pos, 0xFF, SM3XOF_SEEDLEN - pos);
        ok &= check_plus_case(a, b, c, d, "limb-boundary-carry3");
    }

    /* Aliasing: bn1 aliased with bn2/bn3/bn4. */
    fill_rand(a, sizeof(a));
    fill_rand(b, sizeof(b));
    fill_rand(c, sizeof(c));
    memcpy(d, a, sizeof(a));
    sm3xof_plus_bn55(a, a, b, c);
    ref_plus_bn55(d, d, b, c);
    if (memcmp(a, d, SM3XOF_SEEDLEN) != 0) {
        printf("  [FAIL] sm3xof_plus_bn55 alias (a,a,b,c)\n");
        ok = 0;
    }
    memcpy(d, a, sizeof(a));
    sm3xof_plus_bn55(a, a, a, a);
    ref_plus_bn55(d, d, d, d);
    if (memcmp(a, d, SM3XOF_SEEDLEN) != 0) {
        printf("  [FAIL] sm3xof_plus_bn55 alias (a,a,a,a)\n");
        ok = 0;
    }

    /* Random inputs. */
    for (i = 0; i < 4096u && ok; i++) {
        fill_rand(a, sizeof(a));
        ok &= check_inc_case(a, "random");
        fill_rand(b, sizeof(b));
        fill_rand(c, sizeof(c));
        fill_rand(d, sizeof(d));
        ok &= check_plus_case(a, b, c, d, "random");
    }

    if (ok) {
        printf(
            "  [PASS] 440-bit word-wise inc_bn55/plus_bn55 match "
            "byte-wise "
            "ref\n");
    }
    return ok;
}

static int run_schedule(size_t seed_len, const size_t *chunks,
                        size_t nchunks)
{
    uint8_t seed[640];
    uint8_t out_sx[2048];
    uint8_t out_dr[2048];
    uint8_t zeros[SM3XOF_SEEDLEN];
    sm3xof_ctx sx;
    DRNG_ctx dr;
    size_t i;

    memset(zeros, 0, sizeof(zeros));
    fill_rand(seed, seed_len);
    sm3xof_init(&sx, seed_len ? seed : NULL, seed_len);
    if (init_random_number(&dr, seed, (unsigned long long)seed_len) != 0) {
        printf("  [FAIL] drng init failed at seed_len=%zu\n", seed_len);
        return 0;
    }
    if (sx.state != 0u || memcmp(sx.V, dr.V, SM3XOF_SEEDLEN) != 0 ||
        memcmp(sx.C, zeros, SM3XOF_SEEDLEN) != 0 ||
        memcmp(sx.ctr, dr.reseed_counter, SM3XOF_SEEDLEN) != 0) {
        printf("  [FAIL] init state mismatch at seed_len=%zu\n", seed_len);
        return 0;
    }

    for (i = 0; i < nchunks; i++) {
        size_t len = chunks[i];
        DRNG_ctx prev_dr = dr;

        memset(out_sx, 0xA5, len ? len : 1u);
        memset(out_dr, 0x5A, len ? len : 1u);

        sm3xof_squeeze(&sx, out_sx, len);
        if (get_random_number(&dr, out_dr, (unsigned long long)len * 8u) !=
            0) {
            printf("  [FAIL] drng generate failed at len=%zu\n", len);
            return 0;
        }
        if (len > 0 && memcmp(out_sx, out_dr, len) != 0) {
            printf(
                "  [FAIL] output mismatch seed_len=%zu step=%zu len=%zu\n",
                seed_len, i, len);
            return 0;
        }
        /* Post-squeeze update is deferred until the next squeeze, so sx
         * holds the pre-update (V, ctr) of this step; C stays uncomputed
         * after step 0 and matches dr.C from step 1 onward. */
        if (memcmp(sx.V, prev_dr.V, SM3XOF_SEEDLEN) != 0 ||
            memcmp(sx.ctr, prev_dr.reseed_counter, SM3XOF_SEEDLEN) != 0) {
            printf(
                "  [FAIL] V/ctr mismatch seed_len=%zu step=%zu len=%zu\n",
                seed_len, i, len);
            return 0;
        }
        if (i == 0u) {
            if (sx.state != 1u ||
                memcmp(sx.C, zeros, SM3XOF_SEEDLEN) != 0) {
                printf("  [FAIL] lazy C violated at step 0 seed_len=%zu\n",
                       seed_len);
                return 0;
            }
        } else {
            if (sx.state != 2u ||
                memcmp(sx.C, dr.C, SM3XOF_SEEDLEN) != 0) {
                printf(
                    "  [FAIL] C mismatch seed_len=%zu step=%zu len=%zu\n",
                    seed_len, i, len);
                return 0;
            }
        }
    }
    return 1;
}

/* sm3xof_init_parts over a random split of a long seed must give the V of
 * drng.c's Hash_df over the whole seed (covers every block offset of the
 * part boundaries and inputs of many blocks). */
static int run_parts(size_t seed_len)
{
    static uint8_t seed[4200];
    const uint8_t *parts[6];
    size_t lens[6];
    size_t nparts = 0;
    size_t off = 0;
    sm3xof_ctx sx;
    DRNG_ctx dr;

    fill_rand(seed, seed_len);
    while (off < seed_len && nparts < 5u) {
        size_t take = (size_t)(next_u32() % 200u);
        if (take > seed_len - off) {
            take = seed_len - off;
        }
        parts[nparts] = seed + off;
        lens[nparts] = take;
        nparts++;
        off += take;
    }
    parts[nparts] = seed + off;
    lens[nparts] = seed_len - off;
    nparts++;

    sm3xof_init_parts(&sx, parts, lens, nparts);
    if (init_random_number(&dr, seed, (unsigned long long)seed_len) != 0) {
        printf("  [FAIL] drng init failed at seed_len=%zu\n", seed_len);
        return 0;
    }
    if (memcmp(sx.V, dr.V, SM3XOF_SEEDLEN) != 0) {
        printf("  [FAIL] init_parts V mismatch at seed_len=%zu\n",
               seed_len);
        return 0;
    }
    return 1;
}

int main(void)
{
    static const size_t fixed_sched[] = {0,   1,   2,   7,   16,  31, 32,
                                         33,  55,  56,  63,  64,  65, 128,
                                         200, 392, 676, 756, 1044};
    static const size_t extra_seeds[] = {256, 512, 600};
    size_t slen;
    size_t r;
    int fails = 0;
    int cases = 0;

    printf("=== test_sm3xof (sm3xof vs drng.c + 440-bit bn unit) ===\n");

    if (!test_bn55_unit()) {
        printf("test_sm3xof: FAIL (bn55 unit)\n");
        return 1;
    }

    for (slen = 0; slen <= 140u; slen++) {
        cases++;
        if (!run_schedule(slen, fixed_sched,
                          sizeof(fixed_sched) / sizeof(fixed_sched[0]))) {
            fails++;
        }
    }
    for (r = 0; r < sizeof(extra_seeds) / sizeof(extra_seeds[0]); r++) {
        cases++;
        if (!run_schedule(extra_seeds[r], fixed_sched,
                          sizeof(fixed_sched) / sizeof(fixed_sched[0]))) {
            fails++;
        }
    }

    /* Randomized seed lengths and chunk schedules. */
    for (r = 0; r < 64u; r++) {
        size_t chunks[12];
        size_t c;
        size_t s = (size_t)(next_u32() % 601u);
        for (c = 0; c < 12u; c++) {
            chunks[c] = (size_t)(next_u32() % 1025u);
        }
        cases++;
        if (!run_schedule(s, chunks, 12u)) {
            fails++;
        }
    }

    /* Long seeds (up to the SHUTTLE-512 public key) split into parts. */
    for (r = 0; r < 200u; r++) {
        size_t s = (r < 70u) ? r : (size_t)(next_u32() % 4200u);
        cases++;
        if (!run_parts(s)) {
            fails++;
        }
    }

    if (fails != 0) {
        printf("test_sm3xof: FAIL (%d/%d failed)\n", fails, cases);
        return 1;
    }
    printf("  [PASS] %d seed/chunk schedules match drng.c byte-for-byte\n",
           cases);
    printf("test_sm3xof: PASS\n");
    return 0;
}
