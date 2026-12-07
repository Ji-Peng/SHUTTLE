/*
 * test_xof.c -- build-verify for the unified XOF layer (scalar ref).
 *
 * NGCC_MODE (default):
 *   - xof128_init/squeeze and xof256_init/squeeze are byte-exact aliases
 *     of sm3xof_init + sm3xof_squeeze.
 *   - xof128 == xof256 (the 128/256 collapse).
 *   (Byte-exactness of sm3xof against the harness drng.c is verified
 *    separately by test_sm3xof.c.)
 *
 * SHA3_MODE (-DSHA3_MODE):
 *   - xof128_* (SHAKE128) and xof256_* (SHAKE256) round-trip against the
 *     vendored fips202 one-shot shake128()/shake256() over a fixed input,
 *     proving init+absorb_once+squeeze chains correctly.
 *   - xof128 != xof256 (two genuinely distinct primitives).
 *
 * Build (NGCC): gcc -std=c99 -Wpedantic -Wall -Wextra -Werror -O2 -I
 * SHUTTLE/ref \
 *   SHUTTLE/ref/test/test_xof.c SHUTTLE/ref/sm3xof.c \
 *   SHUTTLE/ref/symmetric.c -DSHUTTLE_MODE=128
 * Build (SHA3): add -DSHA3_MODE and replace sm3xof.c with fips202.c.
 *
 * Exit 0 + "test_xof: PASS" on success; nonzero + a FAIL line otherwise.
 */

#if defined(__linux__)
#    define _DEFAULT_SOURCE
#endif

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#if defined(__linux__)
#    include <sys/mman.h>
#    include <unistd.h>
#endif

#include "xof.h"

#if defined(SHA3_MODE)
#    if defined(USE_AVX2_XOF_NWAY)
#        define SHUTTLE_XOF_DECLARE_AVX2 1
#    endif
#    if defined(USE_AVX512_XOF_NWAY)
#        define SHUTTLE_XOF_DECLARE_AVX512 1
#    endif
#    include "fips202.h"
#    include "symmetric.h"
#else
#    include "sm3xof.h"
#endif

#define K                                                               \
    200 /* squeeze length in bytes; spans >1 SM3 (32B) / >1 SHAKE block \
         */

static int fail = 0;

static void report(const char *what, int ok)
{
    printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) {
        fail = 1;
    }
}

static void hexpfx(const char *label, const uint8_t *b, size_t n)
{
    size_t i;
    printf("    %s ", label);
    for (i = 0; i < n; i++) {
        printf("%02X", b[i]);
    }
    printf("\n");
}

int main(void)
{
    /* A fixed seed buffer (caller-pre-concatenated tag||seed||nonce
     * shape). */
    uint8_t seed[40];
    size_t i;
    for (i = 0; i < sizeof(seed); i++) {
        seed[i] = (uint8_t)(0x10 + i);
    }

    printf("=== test_xof (%s) ===\n",
#if defined(SHA3_MODE)
           "SHA3_MODE"
#else
           "NGCC_MODE"
#endif
    );

#if !defined(SHA3_MODE)
    /* ---------------- NGCC_MODE: byte-exact alias of sm3xof
     * -------------- */
    {
        xof_ctx ctx;
        sm3xof_ctx ref;
        uint8_t w_xof256[K], w_ref[K];
        uint8_t w_xof128[K];

        xof256_init(&ctx, seed, sizeof(seed));
        xof256_squeeze(&ctx, w_xof256, K);

        sm3xof_init(&ref, seed, sizeof(seed));
        sm3xof_squeeze(&ref, w_ref, K);

        report("xof256 == sm3xof_init + sm3xof_squeeze(K)",
               memcmp(w_xof256, w_ref, K) == 0);

        /* xof128 collapses to the same SM3 XOF -> identical to xof256. */
        xof128_init(&ctx, seed, sizeof(seed));
        xof128_squeeze(&ctx, w_xof128, K);
        report("xof128 == xof256 (NGCC 128/256 collapse)",
               memcmp(w_xof128, w_ref, K) == 0);

        /* NGCC DRBG semantics (NOT a rate-buffer): each get_random_number
         * is a full SM3_DRNG_Generate that re-derives blocks from V and
         * then advances state ONCE per call.  So two separate squeezes do
         * NOT equal one concatenated squeeze (unlike a SHAKE rate cursor).
         * We assert exactly that, and that a re-seeded second squeeze
         * reproduces the first block (determinism).  Consumed-bytes
         * consequence: under NGCC_MODE a producer must draw a per-stream
         * chunk in ONE squeeze; the 16-stream flow's fixed,
         * whole-granularity refills already honor this. */
        {
            xof_ctx c2;
            uint8_t a[K], b[K];
            xof256_init(&c2, seed, sizeof(seed));
            xof256_squeeze(&c2, a, K); /* first Generate */
            xof256_squeeze(&c2, b,
                           K); /* second Generate: advanced state */
            report(
                "xof256 successive squeezes differ (per-call DRBG "
                "Generate)",
                memcmp(a, b, K) != 0);

            xof256_init(&c2, seed, sizeof(seed));
            xof256_squeeze(&c2, b,
                           K); /* re-seed reproduces the first block */
            report(
                "xof256 is deterministic under re-init (KAT determinism)",
                memcmp(a, b, K) == 0);
        }

        hexpfx("xof256[0..15] =", w_xof256, 16);
    }
#else
    /* ---------------- SHA3_MODE: round-trip vs one-shot SHAKE
     * ------------- */
    {
        xof_ctx ctx;
        uint8_t w_128[K], w_256[K];
        uint8_t oneshot_128[K], oneshot_256[K];

        xof128_init(&ctx, seed, sizeof(seed));
        xof128_squeeze(&ctx, w_128, K);
        shake128(oneshot_128, K, seed, sizeof(seed));
        report("xof128 (init+absorb_once+squeeze) == one-shot shake128",
               memcmp(w_128, oneshot_128, K) == 0);

        xof256_init(&ctx, seed, sizeof(seed));
        xof256_squeeze(&ctx, w_256, K);
        shake256(oneshot_256, K, seed, sizeof(seed));
        report("xof256 (init+absorb_once+squeeze) == one-shot shake256",
               memcmp(w_256, oneshot_256, K) == 0);

        report("xof128 != xof256 (distinct SHAKE128/256 primitives)",
               memcmp(w_128, w_256, K) != 0);

        /* Chaining for SHAKE256 too. */
        {
            xof_ctx c2;
            uint8_t a[K], b[K];
            xof256_init(&c2, seed, sizeof(seed));
            xof256_squeeze(&c2, a, K / 2);
            xof256_squeeze(&c2, a + K / 2, K - K / 2);
            xof256_init(&c2, seed, sizeof(seed));
            xof256_squeeze(&c2, b, K);
            report("xof256 split-squeeze chains == single squeeze",
                   memcmp(a, b, K) == 0);
        }

        /* Known SHAKE128 test vector: SHAKE128("", outlen) starts 7F 9C 2B
         * ... (NIST/standard empty-input vector).  Confirms the vendored
         * FIPS-202 is the standard one and not silently mis-padded. */
        {
            static const uint8_t kShake128Empty16[16] = {
                0x7F, 0x9C, 0x2B, 0xA4, 0xE8, 0x8F, 0x82, 0x7D,
                0x61, 0x60, 0x45, 0x50, 0x76, 0x05, 0x85, 0x3E};
            uint8_t e[16];
            shake128(e, 16, (const uint8_t *)"", 0);
            report("shake128(\"\") matches the known FIPS-202 vector",
                   memcmp(e, kShake128Empty16, 16) == 0);
            hexpfx("shake128(\"\")[0..15] =", e, 16);
        }

        /* Four-lane SHAKE256 (this backend's schedule) == four one-shot
         * SHAKE256 calls, across block boundaries of input and output. */
        {
            static const size_t inlens[] = {0,   1,   7,   8,   135, 136,
                                            137, 271, 272, 318, 914};
            static const size_t outlens[] = {0,   1,   32,  64,  135,
                                             136, 137, 272, 522, 544};
            enum { MAXIN = 914, MAXOUT = 544 };
            static uint8_t inb[SHAKE256_LANES]
                              [MAXIN + SHAKE256_LANES_SLACK];
            static uint8_t got[SHAKE256_LANES][MAXOUT], want[MAXOUT];
            uint8_t *outp[SHAKE256_LANES];
            const uint8_t *inp[SHAKE256_LANES];
            uint32_t x = 0x9E3779B9u;
            size_t a, b, j;
            unsigned k;
            int ok = 1;

            for (k = 0; k < SHAKE256_LANES; k++) {
                for (j = 0; j < sizeof inb[k]; j++) {
                    x = x * 1664525u + 1013904223u;
                    inb[k][j] = (uint8_t)(x >> 24);
                }
                inp[k] = inb[k];
                outp[k] = got[k];
            }
            for (a = 0; a < sizeof inlens / sizeof inlens[0]; a++)
                for (b = 0; b < sizeof outlens / sizeof outlens[0]; b++) {
                    shake256_lanes4(outp, outlens[b], inp, inlens[a]);
                    for (k = 0; k < SHAKE256_LANES; k++) {
                        shake256(want, outlens[b], inb[k], inlens[a]);
                        if (memcmp(got[k], want, outlens[b]) != 0)
                            ok = 0;
                    }
                }
            report(
                "shake256_lanes4 == 4 x one-shot shake256 (all lengths)",
                ok);
        }

#    if defined(__linux__)
        /* Guard-page regression test: place exact-length input buffers
         * flush against a PROT_NONE guard page (0 trailing slack bytes)
         * so any over-read past inlen traps immediately with SIGSEGV. */
        {
            long pg_raw = sysconf(_SC_PAGESIZE);
            size_t pg = (pg_raw > 0) ? (size_t)pg_raw : 4096u;
            uint8_t *area =
                (uint8_t *)mmap(NULL, 2u * pg, PROT_READ | PROT_WRITE,
                                MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            int gok = (area != MAP_FAILED &&
                       mprotect(area + pg, pg, PROT_NONE) == 0);
            if (gok) {
                static const size_t glens[] = {1,   2,   3,   5,  7,  8,
                                               9,   19,  34,  35, 67, 131,
                                               135, 136, 137, 294};
                uint8_t want128[64], want256[64];
                for (size_t li = 0;
                     li < sizeof glens / sizeof glens[0] && gok; ++li) {
                    size_t n = glens[li];
                    uint8_t *endp = area + pg - n;
                    for (size_t j = 0; j < n; ++j)
                        endp[j] =
                            (uint8_t)(0x3Du ^ (uint8_t)(j * 17u + n));
                    shake128(want128, sizeof want128, endp, n);
                    shake256(want256, sizeof want256, endp, n);

                    /* 4-lane helper (all backends: ref / avx2 / avx512).
                     */
                    {
                        uint8_t out4[SHAKE256_LANES][64];
                        uint8_t *outp[SHAKE256_LANES];
                        const uint8_t *inp[SHAKE256_LANES];
                        for (unsigned k = 0; k < SHAKE256_LANES; ++k) {
                            inp[k] = endp;
                            outp[k] = out4[k];
                        }
                        shake256_lanes4(outp, 64, inp, n);
                        for (unsigned k = 0; k < SHAKE256_LANES; ++k)
                            if (memcmp(out4[k], want256, 64) != 0)
                                gok = 0;
                    }
#        if defined(USE_AVX2_XOF_NWAY)
                    {
                        xof_ctx_avx2 c4;
                        uint8_t out4[XOF_LANES_AVX2][64];
                        uint8_t *outp[XOF_LANES_AVX2];
                        const uint8_t *inp[XOF_LANES_AVX2];
                        for (unsigned k = 0; k < XOF_LANES_AVX2; ++k) {
                            inp[k] = endp;
                            outp[k] = out4[k];
                        }
                        xof128_avx2_init(&c4, inp, n);
                        if (xof128_avx2_squeeze(&c4, outp, 64) != 0)
                            gok = 0;
                        for (unsigned k = 0; k < XOF_LANES_AVX2; ++k)
                            if (memcmp(out4[k], want128, 64) != 0)
                                gok = 0;
                        xof256_avx2_init(&c4, inp, n);
                        if (xof256_avx2_squeeze(&c4, outp, 64) != 0)
                            gok = 0;
                        for (unsigned k = 0; k < XOF_LANES_AVX2; ++k)
                            if (memcmp(out4[k], want256, 64) != 0)
                                gok = 0;
                    }
#        endif
#        if defined(USE_AVX512_XOF_NWAY)
                    {
                        xof_ctx_avx512 c8;
                        uint8_t out8[XOF_LANES_AVX512][64];
                        uint8_t *outp[XOF_LANES_AVX512];
                        const uint8_t *inp[XOF_LANES_AVX512];
                        for (unsigned k = 0; k < XOF_LANES_AVX512; ++k) {
                            inp[k] = endp;
                            outp[k] = out8[k];
                        }
                        xof128_avx512_init(&c8, inp, n);
                        if (xof128_avx512_squeeze(&c8, outp, 64) != 0)
                            gok = 0;
                        for (unsigned k = 0; k < XOF_LANES_AVX512; ++k)
                            if (memcmp(out8[k], want128, 64) != 0)
                                gok = 0;
                        xof256_avx512_init(&c8, inp, n);
                        if (xof256_avx512_squeeze(&c8, outp, 64) != 0)
                            gok = 0;
                        for (unsigned k = 0; k < XOF_LANES_AVX512; ++k)
                            if (memcmp(out8[k], want256, 64) != 0)
                                gok = 0;
                    }
#        endif
                }
            }
            if (area != MAP_FAILED)
                munmap(area, 2u * pg);
            report(
                "multi-way SHAKE guard-page boundary (0-byte slack, no "
                "over-read)",
                gok);
        }
#    endif

        hexpfx("xof128[0..15] =", w_128, 16);
        hexpfx("xof256[0..15] =", w_256, 16);

#    if defined(USE_AVX2_XOF_NWAY)
        /* AVX2 4-way SHAKE partial-block finalization contract:
         *  - rate-multiple squeeze leaves ctx open (rc==0, finalized==0);
         *  - partial-block tail squeeze chains accurately and finalizes
         *    (rc==0, finalized==1);
         *  - any further squeeze on the finalized ctx returns -1, sets
         *    finalized==2, and poisons every output byte;
         *  - re-init clears finalized and restores normal squeezing. */
        {
            xof_ctx_avx2 c4;
            uint8_t s4[XOF_LANES_AVX2][40];
            uint8_t got128[XOF_LANES_AVX2][SHAKE128_RATE + 64];
            uint8_t got256[XOF_LANES_AVX2][SHAKE256_RATE + 64];
            uint8_t extra[XOF_LANES_AVX2][48];
            uint8_t ref128[SHAKE128_RATE + 64];
            uint8_t ref256[SHAKE256_RATE + 64];
            const uint8_t *inp[XOF_LANES_AVX2];
            uint8_t *outp[XOF_LANES_AVX2];
            unsigned k;
            size_t j;
            int ok = 1;

            for (k = 0; k < XOF_LANES_AVX2; k++) {
                memcpy(s4[k], seed, sizeof(seed));
                s4[k][0] = (uint8_t)(seed[0] ^ (k * 13u));
                inp[k] = s4[k];
            }

            /* xof128_avx2 */
            xof128_avx2_init(&c4, inp, sizeof(s4[0]));
            if (c4.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++)
                outp[k] = got128[k];
            if (xof128_avx2_squeeze(&c4, outp, SHAKE128_RATE) != 0 ||
                c4.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++)
                outp[k] = got128[k] + SHAKE128_RATE;
            if (xof128_avx2_squeeze(&c4, outp, 64) != 0 ||
                c4.finalized != 1u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++) {
                shake128(ref128, sizeof(ref128), s4[k], sizeof(s4[k]));
                if (memcmp(got128[k], ref128, sizeof(ref128)) != 0)
                    ok = 0;
            }
            memset(extra, 0, sizeof(extra));
            for (k = 0; k < XOF_LANES_AVX2; k++)
                outp[k] = extra[k];
            if (xof128_avx2_squeeze(&c4, outp, sizeof(extra[0])) != -1 ||
                c4.finalized != 2u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++)
                for (j = 0; j < sizeof(extra[0]); j++)
                    if (extra[k][j] != SHUTTLE_XOF_FINALIZED_POISON)
                        ok = 0;

            /* Re-init resets finalized; exercise xof256_avx2 too. */
            xof256_avx2_init(&c4, inp, sizeof(s4[0]));
            if (c4.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++)
                outp[k] = got256[k];
            if (xof256_avx2_squeeze(&c4, outp, SHAKE256_RATE) != 0 ||
                c4.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++)
                outp[k] = got256[k] + SHAKE256_RATE;
            if (xof256_avx2_squeeze(&c4, outp, 64) != 0 ||
                c4.finalized != 1u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++) {
                shake256(ref256, sizeof(ref256), s4[k], sizeof(s4[k]));
                if (memcmp(got256[k], ref256, sizeof(ref256)) != 0)
                    ok = 0;
            }
            memset(extra, 0, sizeof(extra));
            for (k = 0; k < XOF_LANES_AVX2; k++)
                outp[k] = extra[k];
            if (xof256_avx2_squeeze(&c4, outp, sizeof(extra[0])) != -1 ||
                c4.finalized != 2u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX2; k++)
                for (j = 0; j < sizeof(extra[0]); j++)
                    if (extra[k][j] != SHUTTLE_XOF_FINALIZED_POISON)
                        ok = 0;

            report(
                "xof{128,256}_avx2_squeeze rate-aligned chain + "
                "partial-tail finalization poison",
                ok);
        }
#    endif

#    if defined(USE_AVX512_XOF_NWAY)
        /* AVX-512 8-way SHAKE partial-block finalization contract. */
        {
            xof_ctx_avx512 c8;
            uint8_t s8[XOF_LANES_AVX512][40];
            uint8_t got128[XOF_LANES_AVX512][SHAKE128_RATE + 64];
            uint8_t got256[XOF_LANES_AVX512][SHAKE256_RATE + 64];
            uint8_t extra[XOF_LANES_AVX512][48];
            uint8_t ref128[SHAKE128_RATE + 64];
            uint8_t ref256[SHAKE256_RATE + 64];
            const uint8_t *inp[XOF_LANES_AVX512];
            uint8_t *outp[XOF_LANES_AVX512];
            unsigned k;
            size_t j;
            int ok = 1;

            for (k = 0; k < XOF_LANES_AVX512; k++) {
                memcpy(s8[k], seed, sizeof(seed));
                s8[k][0] = (uint8_t)(seed[0] ^ (k * 13u));
                inp[k] = s8[k];
            }

            /* xof128_avx512 */
            xof128_avx512_init(&c8, inp, sizeof(s8[0]));
            if (c8.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++)
                outp[k] = got128[k];
            if (xof128_avx512_squeeze(&c8, outp, SHAKE128_RATE) != 0 ||
                c8.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++)
                outp[k] = got128[k] + SHAKE128_RATE;
            if (xof128_avx512_squeeze(&c8, outp, 64) != 0 ||
                c8.finalized != 1u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++) {
                shake128(ref128, sizeof(ref128), s8[k], sizeof(s8[k]));
                if (memcmp(got128[k], ref128, sizeof(ref128)) != 0)
                    ok = 0;
            }
            memset(extra, 0, sizeof(extra));
            for (k = 0; k < XOF_LANES_AVX512; k++)
                outp[k] = extra[k];
            if (xof128_avx512_squeeze(&c8, outp, sizeof(extra[0])) != -1 ||
                c8.finalized != 2u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++)
                for (j = 0; j < sizeof(extra[0]); j++)
                    if (extra[k][j] != SHUTTLE_XOF_FINALIZED_POISON)
                        ok = 0;

            /* Re-init resets finalized; exercise xof256_avx512 too. */
            xof256_avx512_init(&c8, inp, sizeof(s8[0]));
            if (c8.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++)
                outp[k] = got256[k];
            if (xof256_avx512_squeeze(&c8, outp, SHAKE256_RATE) != 0 ||
                c8.finalized != 0u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++)
                outp[k] = got256[k] + SHAKE256_RATE;
            if (xof256_avx512_squeeze(&c8, outp, 64) != 0 ||
                c8.finalized != 1u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++) {
                shake256(ref256, sizeof(ref256), s8[k], sizeof(s8[k]));
                if (memcmp(got256[k], ref256, sizeof(ref256)) != 0)
                    ok = 0;
            }
            memset(extra, 0, sizeof(extra));
            for (k = 0; k < XOF_LANES_AVX512; k++)
                outp[k] = extra[k];
            if (xof256_avx512_squeeze(&c8, outp, sizeof(extra[0])) != -1 ||
                c8.finalized != 2u)
                ok = 0;
            for (k = 0; k < XOF_LANES_AVX512; k++)
                for (j = 0; j < sizeof(extra[0]); j++)
                    if (extra[k][j] != SHUTTLE_XOF_FINALIZED_POISON)
                        ok = 0;

            report(
                "xof{128,256}_avx512_squeeze rate-aligned chain + "
                "partial-tail finalization poison",
                ok);
        }
#    endif
    }
#endif

    if (fail) {
        printf("test_xof: FAIL\n");
        return 1;
    }
    printf("test_xof: PASS\n");
    return 0;
}
