/*
 * Correctness test for the 16-way AVX-512 SM3 Hash_DRBG XOF vs scalar
 * sm3xof.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "drng_avx512.h"
#include "sm3xof.h"

#define NWAY SM3XOF_WAY_AVX512

static uint64_t rng_state = 0xfeedface12345678ULL;
static uint8_t rb(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return (uint8_t)(rng_state >> 24);
}

static int state_matches(const sm3xof_ctx *ref,
                         const sm3xof_ctx_avx512 *avx, int k)
{
    return ref->state == avx->state &&
           memcmp(ref->V, avx->V[k], SM3XOF_SEEDLEN) == 0 &&
           memcmp(ref->C, avx->C[k], SM3XOF_SEEDLEN) == 0 &&
           memcmp(ref->ctr, avx->ctr[k], SM3XOF_SEEDLEN) == 0;
}

static int run_case(size_t seed_len, const size_t *gens, int ngen)
{
    uint8_t *seed[NWAY];
    const uint8_t *cseed[NWAY];
    sm3xof_ctx ref[NWAY];
    sm3xof_ctx_avx512 avx;
    int ok = 1;
    int k, g;
    size_t i;

    for (k = 0; k < NWAY; k++) {
        seed[k] = (uint8_t *)malloc(seed_len ? seed_len : 1u);
        for (i = 0; i < seed_len; i++) {
            seed[k][i] = rb();
        }
        cseed[k] = seed[k];
    }

    for (k = 0; k < NWAY; k++) {
        sm3xof_init(&ref[k], seed[k], seed_len);
    }
    sm3xof_avx512_init(&avx, cseed, seed_len);

    for (k = 0; k < NWAY && ok; k++) {
        if (!state_matches(&ref[k], &avx, k)) {
            printf("  [FAIL] init state lane=%d seed_len=%zu\n", k,
                   seed_len);
            ok = 0;
        }
    }

    for (g = 0; g < ngen && ok; g++) {
        size_t obytes = gens[g];
        uint8_t *oref[NWAY], *oavx[NWAY];
        uint8_t *coavx[NWAY];
        for (k = 0; k < NWAY; k++) {
            oref[k] = (uint8_t *)malloc(obytes ? obytes : 1u);
            oavx[k] = (uint8_t *)malloc(obytes ? obytes : 1u);
            memset(oref[k], 0xAA, obytes ? obytes : 1u);
            memset(oavx[k], 0x55, obytes ? obytes : 1u);
            coavx[k] = oavx[k];
        }
        for (k = 0; k < NWAY; k++) {
            sm3xof_squeeze(&ref[k], oref[k], obytes);
        }
        sm3xof_avx512_squeeze(&avx, coavx, obytes);

        for (k = 0; k < NWAY; k++) {
            if (obytes && memcmp(oref[k], oavx[k], obytes) != 0) {
                printf(
                    "  [FAIL] gen output lane=%d seed_len=%zu bytes=%zu\n",
                    k, seed_len, obytes);
                ok = 0;
            }
            if (!state_matches(&ref[k], &avx, k)) {
                printf(
                    "  [FAIL] gen state lane=%d seed_len=%zu bytes=%zu\n",
                    k, seed_len, obytes);
                ok = 0;
            }
        }
        for (k = 0; k < NWAY; k++) {
            free(oref[k]);
            free(oavx[k]);
        }
    }

    for (k = 0; k < NWAY; k++) {
        free(seed[k]);
    }
    return ok;
}

/* Output blocks SM3(V), SM3(V+1), ... when V ends in long runs of 0xFF:
 * lane k sets the last (k * 7) % 56 bytes of V to 0xFF and the byte
 * before the run to 0xFF - (k % 4), so the 440-bit increment carries
 * across every word boundary, at different block indices, and wraps
 * mod 2^440 for the all-0xFF value. */
static int run_carry_case(unsigned int variant)
{
    sm3xof_ctx_avx512 avx;
    uint8_t out_avx[NWAY][320];
    uint8_t out_ref[320];
    uint8_t *op[NWAY];
    int k, ok = 1;

    memset(&avx, 0, sizeof(avx));
    for (k = 0; k < NWAY; k++) {
        size_t run = ((size_t)k * 7u + variant) % (SM3XOF_SEEDLEN + 1u);
        size_t i;
        for (i = 0; i < SM3XOF_SEEDLEN; i++) {
            avx.V[k][i] = rb();
        }
        for (i = SM3XOF_SEEDLEN - run; i < SM3XOF_SEEDLEN; i++) {
            avx.V[k][i] = 0xFFu;
        }
        if (run < SM3XOF_SEEDLEN) {
            avx.V[k][SM3XOF_SEEDLEN - 1u - run] =
                (uint8_t)(0xFFu - (unsigned int)(k % 4));
        }
        op[k] = out_avx[k];
    }
    avx.state = 0u;
    sm3xof_avx512_squeeze(&avx, op, sizeof(out_ref) - variant);
    for (k = 0; k < NWAY && ok; k++) {
        sm3xof_ctx ref;
        memset(&ref, 0, sizeof(ref));
        memcpy(ref.V, avx.V[k], SM3XOF_SEEDLEN);
        ref.state = 0u;
        sm3xof_squeeze(&ref, out_ref, sizeof(out_ref) - variant);
        if (memcmp(out_ref, out_avx[k], sizeof(out_ref) - variant) != 0) {
            printf("  [FAIL] carry case variant=%u lane=%d\n", variant, k);
            ok = 0;
        }
    }
    return ok;
}

int main(void)
{
    int pass = 0, total = 0;
    size_t seed_lens[] = {0, 1, 16, 32, 48, 55, 56, 64, 100, 256, 600};
    size_t gens[] = {0, 1, 7, 31, 32, 33, 55, 64, 125, 255, 256, 512};
    int nseed = (int)(sizeof(seed_lens) / sizeof(seed_lens[0]));
    int ngen = (int)(sizeof(gens) / sizeof(gens[0]));
    int s, g;

    printf("== correctness: AVX-512 16-way sm3xof vs scalar sm3xof ==\n");
    for (s = 0; s < nseed; s++) {
        total++;
        pass += run_case(seed_lens[s], gens, ngen);
    }
    for (s = 0; s < nseed; s++) {
        for (g = 0; g < ngen; g++) {
            total++;
            pass += run_case(seed_lens[s], &gens[g], 1);
        }
    }

    for (s = 0; s < 64; s++) {
        total++;
        pass += run_carry_case((unsigned int)s);
    }

    printf("16-way sm3xof correctness: %d/%d scenarios passed\n", pass,
           total);
    if (pass != total) {
        printf("\nRESULT: FAIL\n");
        return 1;
    }
    printf("\nRESULT: PASS\n");
    return 0;
}
