/*
 * sm3xof.h -- self-contained SM3 Hash_DRBG XOF for SHUTTLE (NGCC mode).
 *
 * Implements the deterministic SM3 Hash_DRBG construction used as
 * SHUTTLE's internal extendable-output function in the default NGCC
 * symmetric mode:
 *   - sm3xof_init / sm3xof_init_parts : instantiate (V, C, ctr) from an
 *     arbitrary-length seed (single buffer or segmented stream) via
 *     Hash_df with SM3 (no nonce or personalization).
 *   - sm3xof_squeeze : generate out_len whole bytes from V, V+1, ... with
 * SM3 and advance V <- (V + H + C + ctr) mod 2^440, ctr++.
 *
 * Uses fixed-size stack buffers only (no dynamic allocation, no reseed
 * limit, and no failure path). Public symbols are namespaced via config.h
 * -> namespace.h so all parameter sets and backends co-link cleanly.
 */
#ifndef SHUTTLE_SM3XOF_H
#define SHUTTLE_SM3XOF_H

#include <stddef.h>
#include <stdint.h>

#include "config.h"

#define SM3XOF_SEEDLEN 55
#define SM3XOF_OUTLEN 32

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint8_t V[SM3XOF_SEEDLEN];
    uint8_t C[SM3XOF_SEEDLEN];
    uint8_t ctr[SM3XOF_SEEDLEN];
    /* Public call-sequence state: 0 = fresh (V=V0, C uncomputed),
     * 1 = squeezed once (V=V0, C uncomputed, update pending),
     * 2 = advanced (C valid, update pending). */
    uint8_t state;
} sm3xof_ctx;

void sm3xof_init(sm3xof_ctx *ctx, const uint8_t *seed, size_t seed_len);
void sm3xof_init_parts(sm3xof_ctx *ctx, const uint8_t *const parts[],
                       const size_t lens[], size_t nparts);
void sm3xof_prepare_squeeze(sm3xof_ctx *ctx);
void sm3xof_squeeze(sm3xof_ctx *ctx, uint8_t *out, size_t out_len);

static inline uint64_t sm3xof_load_be64(const uint8_t p[8])
{
    return ((uint64_t)p[0] << 56) | ((uint64_t)p[1] << 48) |
           ((uint64_t)p[2] << 40) | ((uint64_t)p[3] << 32) |
           ((uint64_t)p[4] << 24) | ((uint64_t)p[5] << 16) |
           ((uint64_t)p[6] << 8) | (uint64_t)p[7];
}

static inline void sm3xof_store_be64(uint8_t p[8], uint64_t v)
{
    p[0] = (uint8_t)(v >> 56);
    p[1] = (uint8_t)(v >> 48);
    p[2] = (uint8_t)(v >> 40);
    p[3] = (uint8_t)(v >> 32);
    p[4] = (uint8_t)(v >> 24);
    p[5] = (uint8_t)(v >> 16);
    p[6] = (uint8_t)(v >> 8);
    p[7] = (uint8_t)v;
}

static inline uint64_t sm3xof_load_be56(const uint8_t p[7])
{
    return ((uint64_t)p[0] << 48) | ((uint64_t)p[1] << 40) |
           ((uint64_t)p[2] << 32) | ((uint64_t)p[3] << 24) |
           ((uint64_t)p[4] << 16) | ((uint64_t)p[5] << 8) | (uint64_t)p[6];
}

static inline void sm3xof_store_be56(uint8_t p[7], uint64_t v)
{
    p[0] = (uint8_t)(v >> 48);
    p[1] = (uint8_t)(v >> 40);
    p[2] = (uint8_t)(v >> 32);
    p[3] = (uint8_t)(v >> 24);
    p[4] = (uint8_t)(v >> 16);
    p[5] = (uint8_t)(v >> 8);
    p[6] = (uint8_t)v;
}

static inline uint64_t sm3xof_add64_carry(uint64_t u, uint64_t v,
                                          uint64_t *sum)
{
    uint64_t s = u + v;
    *sum = s;
    /* Branchless carry-out of u + v mod 2^64. */
    return ((u & v) | ((u | v) & ~s)) >> 63;
}

/* Constant-time big-endian 440-bit increment modulo 2^440 (64-bit limbs).
 */
static inline void sm3xof_inc_bn55(uint8_t bn[SM3XOF_SEEDLEN])
{
    uint64_t carry = 1u;
    size_t off;

    for (off = SM3XOF_SEEDLEN; off > 7u; off -= 8u) {
        size_t pos = off - 8u;
        uint64_t x = sm3xof_load_be64(bn + pos);
        uint64_t s = x + carry;
        sm3xof_store_be64(bn + pos, s);
        /* For carry in {0, 1}, x + carry wraps iff MSB(x) == 1 and MSB(s)
         * == 0. */
        carry = (x & ~s) >> 63;
    }
    sm3xof_store_be56(bn, sm3xof_load_be56(bn) + carry);
}

/* Constant-time four-operand big-endian 440-bit addition modulo 2^440. */
static inline void sm3xof_plus_bn55(uint8_t bn1[SM3XOF_SEEDLEN],
                                    const uint8_t bn2[SM3XOF_SEEDLEN],
                                    const uint8_t bn3[SM3XOF_SEEDLEN],
                                    const uint8_t bn4[SM3XOF_SEEDLEN])
{
    uint64_t carry = 0u;
    size_t off;

    for (off = SM3XOF_SEEDLEN; off > 7u; off -= 8u) {
        size_t pos = off - 8u;
        uint64_t a = sm3xof_load_be64(bn1 + pos);
        uint64_t b = sm3xof_load_be64(bn2 + pos);
        uint64_t c = sm3xof_load_be64(bn3 + pos);
        uint64_t d = sm3xof_load_be64(bn4 + pos);
        uint64_t s = a + carry;
        /* Incoming carry is in [0, 3], so a + carry wraps iff MSB(a) == 1
         * and MSB(s) == 0. */
        uint64_t c_out = (a & ~s) >> 63;

        c_out += sm3xof_add64_carry(s, b, &s);
        c_out += sm3xof_add64_carry(s, c, &s);
        c_out += sm3xof_add64_carry(s, d, &s);
        sm3xof_store_be64(bn1 + pos, s);
        carry = c_out;
    }

    {
        uint64_t top = sm3xof_load_be56(bn1) + sm3xof_load_be56(bn2) +
                       sm3xof_load_be56(bn3) + sm3xof_load_be56(bn4) +
                       carry;
        sm3xof_store_be56(bn1, top);
    }
}

#ifdef __cplusplus
}
#endif

#endif /* SHUTTLE_SM3XOF_H */
