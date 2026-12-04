/*
 * drng_avx512.h -- 16-way (AVX-512) SM3 Hash_DRBG XOF for SHUTTLE (NGCC
 * mode).
 *
 * Evaluates 16 independent SM3 Hash_DRBG XOF instances in parallel on top
 * of sm3hash_avx512(). Output and evolved per-lane (V, C, ctr) state match
 * running the scalar sm3xof_init() / sm3xof_squeeze() once per lane.
 *
 * Caller contract: seed_len and out_len are shared across all 16 lanes;
 * seed[k] and out[k] are valid per-lane pointers. Uses fixed-size stack
 * buffers only (no dynamic allocation and no error path).
 */
#ifndef SHUTTLE_DRNG_AVX512_H
#define SHUTTLE_DRNG_AVX512_H

#include <stddef.h>
#include <stdint.h>

#include "sm3xof.h"

#define SM3XOF_WAY_AVX512 16

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint8_t V[SM3XOF_WAY_AVX512][SM3XOF_SEEDLEN];
    uint8_t C[SM3XOF_WAY_AVX512][SM3XOF_SEEDLEN];
    uint8_t ctr[SM3XOF_WAY_AVX512][SM3XOF_SEEDLEN];
    uint8_t state;
} sm3xof_ctx_avx512;

void sm3xof_avx512_init(sm3xof_ctx_avx512 *ctx,
                        const uint8_t *const seed[SM3XOF_WAY_AVX512],
                        size_t seed_len);

void sm3xof_avx512_squeeze(sm3xof_ctx_avx512 *ctx,
                           uint8_t *const out[SM3XOF_WAY_AVX512],
                           size_t out_len);

#ifdef __cplusplus
}
#endif

#endif /* SHUTTLE_DRNG_AVX512_H */
