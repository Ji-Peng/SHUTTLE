/*
 * test_ctx.c -- FIPS 204-style context-string framing and API tests for
 * SHUTTLE.
 *
 * Verifies:
 *   1. Empty-context equivalence across crypto_sign_signature{_rnd},
 *      crypto_sign_signature_ctx{_rnd}(..., NULL, 0, ...) and
 *      (..., non_null, 0, ...), plus crypto_sign / crypto_sign_open vs
 *      crypto_sign_ctx / crypto_sign_open_ctx.
 *   2. Domain separation: a signature under ctx verifies ONLY under the
 *      exact same ctx (empty vs non-empty including 1-byte {0x00}, same
 *      length with 1-bit flip, prefix/suffix length mismatch, and
 *      (ctx, m) boundary-shift splits where ctx||m is identical).
 *   3. Boundary lengths and invalid arguments: ctxlen == 255 accepted;
 *      ctxlen == 256 / 1024 / SIZE_MAX and (ctx == NULL, ctxlen > 0)
 *      rejected cleanly across all *_ctx sign/verify/open entry points.
 *   4. Unaligned pointer and block-boundary sweep across SM3 (64 B) and
 *      SHAKE256 (136 B) rates (including > 1360 B tail overflow), emitting
 *      a deterministic FNV-1a transcript hash for ref == avx2 == avx512
 *      byte-exactness verification.
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "api.h"
#include "params.h"
#include "zeroize.h"

int crypto_sign_keypair_xi(uint8_t *pk, uint8_t *sk,
                           const uint8_t xi[SECRETSEEDBYTES]);

static uint64_t g_rng = 0x6a09e667f3bcc908ULL;

static uint8_t next_byte(void)
{
    uint64_t x = g_rng;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    g_rng = x;
    return (uint8_t)(x >> 56);
}

static void fill_bytes(uint8_t *buf, size_t len)
{
    size_t i;
    for (i = 0; i < len; ++i)
        buf[i] = next_byte();
}

static uint64_t fnv1a_step(uint64_t h, const uint8_t *p, size_t n)
{
    size_t i;
    for (i = 0; i < n; ++i) {
        h ^= (uint64_t)p[i];
        h *= 1099511628211ULL;
    }
    return h;
}

int main(void)
{
    static const size_t sweep_ctxlens[] = {0,   1,   2,   4,   5,   6,
                                           7,   8,   63,  64,  65,  100,
                                           101, 102, 135, 136, 137, 255};
    static const size_t sweep_mlens[] = {0, 1,  4,   5,   6,   7,
                                         8, 64, 131, 136, 275, 2048,
                                         1, 5,  63,  135, 300, 513};
    uint8_t *pk = (uint8_t *)malloc(CRYPTO_PUBLICKEYBYTES);
    uint8_t *sk = (uint8_t *)malloc(CRYPTO_SECRETKEYBYTES);
    uint8_t *sig0 = (uint8_t *)malloc(CRYPTO_BYTES);
    uint8_t *sig1 = (uint8_t *)malloc(CRYPTO_BYTES);
    uint8_t *sig2 = (uint8_t *)malloc(CRYPTO_BYTES);
    uint8_t *sm = (uint8_t *)malloc(CRYPTO_BYTES + 128);
    uint8_t *opened = (uint8_t *)malloc(128);
    uint8_t *msg_arena = (uint8_t *)malloc(2048 + 16);
    uint8_t ctx_arena[260 + 16];
    uint8_t xi[SECRETSEEDBYTES];
    uint8_t rnd[RNDBYTES];
    uint64_t sweep_fnv = 1469598103934665603ULL;
    size_t i;
    int fails = 0;

    if (!pk || !sk || !sig0 || !sig1 || !sig2 || !sm || !opened ||
        !msg_arena) {
        printf("test_ctx: OOM\n");
        free(pk);
        free(sk);
        free(sig0);
        free(sig1);
        free(sig2);
        free(sm);
        free(opened);
        free(msg_arena);
        return 2;
    }

    printf("== SHUTTLE-%d test_ctx ==\n", (int)LAMBDA);

    g_rng ^= (uint64_t)LAMBDA;
    fill_bytes(xi, sizeof(xi));
    fill_bytes(rnd, sizeof(rnd));
    fill_bytes(msg_arena, 2048 + 16);
    fill_bytes(ctx_arena, sizeof(ctx_arena));

    if (crypto_sign_keypair_xi(pk, sk, xi) != 0) {
        printf("  [FAIL] keygen failed\n");
        fails++;
        goto done;
    }

    /* 1. Empty-context equivalence (NULL,0 vs non-NULL,0 vs non-ctx API).
     */
    {
        size_t sl0 = 0, sl1 = 0, sl2 = 0;
        uint8_t dummy = 0x5Au;

        if (crypto_sign_signature_rnd(sig0, &sl0, msg_arena, 47, sk,
                                      rnd) != 0 ||
            crypto_sign_signature_ctx_rnd(sig1, &sl1, msg_arena, 47, NULL,
                                          0, sk, rnd) != 0 ||
            crypto_sign_signature_ctx_rnd(sig2, &sl2, msg_arena, 47,
                                          &dummy, 0, sk, rnd) != 0) {
            printf("  [FAIL] empty-ctx sign failed\n");
            fails++;
        } else if (sl0 != (size_t)CRYPTO_BYTES || sl1 != sl0 ||
                   sl2 != sl0 || memcmp(sig0, sig1, sl0) != 0 ||
                   memcmp(sig0, sig2, sl0) != 0) {
            printf("  [FAIL] empty-ctx signature bytes differ\n");
            fails++;
        }
        if (crypto_sign_verify(sig0, sl0, msg_arena, 47, pk) != 0 ||
            crypto_sign_verify_ctx(sig0, sl0, msg_arena, 47, NULL, 0,
                                   pk) != 0 ||
            crypto_sign_verify_ctx(sig0, sl0, msg_arena, 47, &dummy, 0,
                                   pk) != 0) {
            printf("  [FAIL] empty-ctx cross-verify failed\n");
            fails++;
        }
    }

    /* 2. Domain separation: empty vs non-empty (including 1-byte {0x00}),
     *    same-length 1-bit flips, prefix/suffix lengths, and boundary
     * shift between ctx and m where ctx||m has identical concatenation. */
    {
        static const uint8_t zero_byte = 0x00u;
        static const uint8_t abcd[4] = {'a', 'b', 'c', 'd'};
        size_t sl_empty = 0, sl_z1 = 0, sl_ctx = 0, sl_split = 0;
        uint8_t ctx23[23];
        uint8_t ctx23_mut[23];

        memcpy(ctx23, ctx_arena, sizeof(ctx23));

        if (crypto_sign_signature_ctx_rnd(sig0, &sl_empty, &zero_byte, 1,
                                          NULL, 0, sk, rnd) != 0 ||
            crypto_sign_signature_ctx_rnd(sig1, &sl_z1, NULL, 0,
                                          &zero_byte, 1, sk, rnd) != 0) {
            printf("  [FAIL] zero-byte separation sign failed\n");
            fails++;
        } else {
            /* (ctx="", m={0}) vs (ctx={0}, m="") must not cross-verify. */
            if (crypto_sign_verify_ctx(sig0, sl_empty, NULL, 0, &zero_byte,
                                       1, pk) == 0 ||
                crypto_sign_verify_ctx(sig1, sl_z1, &zero_byte, 1, NULL, 0,
                                       pk) == 0 ||
                crypto_sign_verify(sig1, sl_z1, NULL, 0, pk) == 0) {
                printf("  [FAIL] empty vs {0x00} ctx cross-verified\n");
                fails++;
            }
        }

        if (crypto_sign_signature_ctx_rnd(sig0, &sl_ctx, msg_arena, 33,
                                          ctx23, sizeof(ctx23), sk,
                                          rnd) != 0) {
            printf("  [FAIL] ctx23 sign failed\n");
            fails++;
        } else {
            size_t pos_list[3] = {0, 11, 22};
            size_t p;
            if (crypto_sign_verify_ctx(sig0, sl_ctx, msg_arena, 33, ctx23,
                                       sizeof(ctx23), pk) != 0) {
                printf("  [FAIL] ctx23 valid verify failed\n");
                fails++;
            }
            if (crypto_sign_verify(sig0, sl_ctx, msg_arena, 33, pk) == 0) {
                printf(
                    "  [FAIL] ctx23 sig accepted by empty-ctx verify\n");
                fails++;
            }
            /* Prefix and suffix context lengths. */
            if (crypto_sign_verify_ctx(sig0, sl_ctx, msg_arena, 33, ctx23,
                                       sizeof(ctx23) - 1, pk) == 0 ||
                crypto_sign_verify_ctx(sig0, sl_ctx, msg_arena, 33,
                                       ctx_arena, sizeof(ctx23) + 1,
                                       pk) == 0) {
                printf("  [FAIL] ctx23 sig accepted under wrong ctxlen\n");
                fails++;
            }
            /* Same length, different ctx (1-bit flips). */
            for (p = 0; p < 3; ++p) {
                memcpy(ctx23_mut, ctx23, sizeof(ctx23));
                ctx23_mut[pos_list[p]] ^= (uint8_t)(1u << p);
                if (crypto_sign_verify_ctx(sig0, sl_ctx, msg_arena, 33,
                                           ctx23_mut, sizeof(ctx23_mut),
                                           pk) == 0) {
                    printf("  [FAIL] ctx23 1-bit flip accepted at %zu\n",
                           pos_list[p]);
                    fails++;
                }
            }
        }

        /* Boundary shift: sign(ctx="ab", m="cd") must reject on
         * ("a","bcd"),
         * ("abc","d"), ("","abcd"), and ("abcd",""). */
        if (crypto_sign_signature_ctx_rnd(sig2, &sl_split, abcd + 2, 2,
                                          abcd, 2, sk, rnd) != 0 ||
            crypto_sign_verify_ctx(sig2, sl_split, abcd + 2, 2, abcd, 2,
                                   pk) != 0) {
            printf("  [FAIL] boundary-shift baseline failed\n");
            fails++;
        } else if (crypto_sign_verify_ctx(sig2, sl_split, abcd + 1, 3,
                                          abcd, 1, pk) == 0 ||
                   crypto_sign_verify_ctx(sig2, sl_split, abcd + 3, 1,
                                          abcd, 3, pk) == 0 ||
                   crypto_sign_verify_ctx(sig2, sl_split, abcd, 4, NULL, 0,
                                          pk) == 0 ||
                   crypto_sign_verify_ctx(sig2, sl_split, NULL, 0, abcd, 4,
                                          pk) == 0) {
            printf("  [FAIL] ctx/m boundary-shift collision accepted\n");
            fails++;
        }
    }

    /* 3. Hedged APIs (crypto_sign_signature_ctx, crypto_sign_ctx,
     *    crypto_sign_open_ctx), max valid ctxlen=255, and invalid
     * ctxlen>=256 or (ctx==NULL, ctxlen>0) rejections. */
    {
        size_t sl = 0, smlen = 0, omlen = 0;
        const uint8_t *ctx255 = ctx_arena;

        if (crypto_sign_signature_ctx(sig0, &sl, msg_arena, 53, ctx255,
                                      255, sk) != 0 ||
            crypto_sign_verify_ctx(sig0, sl, msg_arena, 53, ctx255, 255,
                                   pk) != 0) {
            printf("  [FAIL] hedged sign/verify at ctxlen=255 failed\n");
            fails++;
        }

        if (crypto_sign_ctx(sm, &smlen, msg_arena, 53, ctx255, 255, sk) !=
                0 ||
            smlen != (size_t)CRYPTO_BYTES + 53) {
            printf("  [FAIL] crypto_sign_ctx(ctxlen=255) failed\n");
            fails++;
        } else {
            memset(opened, 0xAA, 128);
            if (crypto_sign_open_ctx(opened, &omlen, sm, smlen, ctx255,
                                     255, pk) != 0 ||
                omlen != 53 || memcmp(opened, msg_arena, 53) != 0) {
                printf(
                    "  [FAIL] crypto_sign_open_ctx(ctxlen=255) failed\n");
                fails++;
            }
            /* Wrong ctx in open_ctx must reject and zeroize output buffer.
             */
            memset(opened, 0xAA, 53);
            if (crypto_sign_open_ctx(opened, &omlen, sm, smlen, ctx255,
                                     254, pk) == 0 ||
                omlen != 0) {
                printf(
                    "  [FAIL] crypto_sign_open_ctx wrong ctx accepted\n");
                fails++;
            } else {
                size_t k;
                uint8_t nz = 0;
                for (k = 0; k < 53; ++k)
                    nz |= opened[k];
                if (nz != 0) {
                    printf(
                        "  [FAIL] crypto_sign_open_ctx did not zeroize\n");
                    fails++;
                }
            }
            if (crypto_sign_open(opened, &omlen, sm, smlen, pk) == 0) {
                printf(
                    "  [FAIL] crypto_sign_open accepted non-empty ctx\n");
                fails++;
            }
        }

        /* Invalid ctxlen (> 255) and NULL ctx with nonzero ctxlen. */
        {
            static const size_t bad_lens[] = {256, 257, 1024, (size_t)-1};
            size_t b;
            for (b = 0; b < sizeof(bad_lens) / sizeof(bad_lens[0]); ++b) {
                size_t bl = bad_lens[b];
                if (crypto_sign_signature_ctx(sig1, &sl, msg_arena, 16,
                                              ctx_arena, bl, sk) == 0 ||
                    crypto_sign_signature_ctx_rnd(sig1, &sl, msg_arena, 16,
                                                  ctx_arena, bl, sk,
                                                  rnd) == 0 ||
                    crypto_sign_ctx(sm, &smlen, msg_arena, 16, ctx_arena,
                                    bl, sk) == 0 ||
                    crypto_sign_verify_ctx(sig0, (size_t)CRYPTO_BYTES,
                                           msg_arena, 53, ctx_arena, bl,
                                           pk) == 0 ||
                    crypto_sign_open_ctx(opened, &omlen, sm,
                                         (size_t)CRYPTO_BYTES + 16,
                                         ctx_arena, bl, pk) == 0) {
                    printf("  [FAIL] bad ctxlen=%zu not rejected\n", bl);
                    fails++;
                }
            }
            if (crypto_sign_signature_ctx(sig1, &sl, msg_arena, 16, NULL,
                                          1, sk) == 0 ||
                crypto_sign_signature_ctx_rnd(sig1, &sl, msg_arena, 16,
                                              NULL, 1, sk, rnd) == 0 ||
                crypto_sign_ctx(sm, &smlen, msg_arena, 16, NULL, 1, sk) ==
                    0 ||
                crypto_sign_verify_ctx(sig0, (size_t)CRYPTO_BYTES,
                                       msg_arena, 53, NULL, 1, pk) == 0 ||
                crypto_sign_open_ctx(opened, &omlen, sm,
                                     (size_t)CRYPTO_BYTES + 16, NULL, 1,
                                     pk) == 0) {
                printf("  [FAIL] (ctx=NULL, ctxlen=1) not rejected\n");
                fails++;
            }
        }
    }

    /* 4. Unaligned pointer + block-boundary sweep (64 B SM3, 136 B
     * SHAKE256, SHUTTLE-512 pos=131 5-byte remainder, and >1360 B prehash
     * tail). */
    for (i = 0; i < sizeof(sweep_ctxlens) / sizeof(sweep_ctxlens[0]);
         ++i) {
        size_t clen = sweep_ctxlens[i];
        size_t mlen = sweep_mlens[i];
        const uint8_t *cptr =
            (clen == 0 && (i & 1u)) ? NULL : (ctx_arena + (i & 7u));
        const uint8_t *mptr =
            (mlen == 0 && (i & 1u)) ? NULL : (msg_arena + ((i * 3u) & 7u));
        size_t sl = 0;
        uint8_t rnd_i[RNDBYTES];
        size_t r;

        for (r = 0; r < RNDBYTES; ++r)
            rnd_i[r] = (uint8_t)(rnd[r] ^ (uint8_t)(i * 17u + r));

        if (crypto_sign_signature_ctx_rnd(sig0, &sl, mptr, mlen, cptr,
                                          clen, sk, rnd_i) != 0 ||
            sl != (size_t)CRYPTO_BYTES) {
            printf("  [FAIL] sweep[%zu] sign(clen=%zu, mlen=%zu) failed\n",
                   i, clen, mlen);
            fails++;
            continue;
        }
        if (crypto_sign_verify_ctx(sig0, sl, mptr, mlen, cptr, clen, pk) !=
            0) {
            printf(
                "  [FAIL] sweep[%zu] verify(clen=%zu, mlen=%zu) failed\n",
                i, clen, mlen);
            fails++;
            continue;
        }
        sweep_fnv = fnv1a_step(sweep_fnv, sig0, sl);
    }

    printf(
        "  [PASS] domain separation, bounds (255 ok / >=256 rejected), "
        "and %zu unaligned boundary cases\n",
        sizeof(sweep_ctxlens) / sizeof(sweep_ctxlens[0]));
    printf("CTX_SWEEP_FNV=%016llx\n", (unsigned long long)sweep_fnv);

done:
    shuttle_zeroize(sk, CRYPTO_SECRETKEYBYTES);
    free(pk);
    free(sk);
    free(sig0);
    free(sig1);
    free(sig2);
    free(sm);
    free(opened);
    free(msg_arena);

    printf("== SHUTTLE-%d test_ctx: %s ==\n", (int)LAMBDA,
           fails == 0 ? "PASS" : "FAIL");
    return fails == 0 ? 0 : 1;
}
