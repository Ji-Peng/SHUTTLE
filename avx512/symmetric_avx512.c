/*
 * symmetric_avx512.c -- AVX512 lane-batched XOF variant bodies.
 *
 * Implements xof128/256_avx512_init/squeeze on top of the N-way
 * primitives.  Same contract as symmetric_avx2.c (lengths shared, pointer
 * arrays per-lane), at the AVX512 lane width:
 *
 *   NGCC_MODE: lanes = XOF_LANES_AVX512 = 16 (SM3 Hash_DRBG XOF).  Body =
 *       sm3xof_avx512_init / sm3xof_avx512_squeeze (multi-call refills
 *       match scalar sm3xof_squeeze for any out_len).
 *
 *   SHA3_MODE: lanes = XOF_LANES_AVX512 = 8 (Keccak).  Body =
 *       shake{128,256}x8_absorb_once + full-rate
 *       shake{128,256}x8_squeezeblocks.  The context does NOT buffer
 *       leftover sub-block bytes: any squeeze with out_len % RATE != 0
 *       discards the remainder of that final rate block and marks
 *       ctx->finalized = 1; any subsequent squeeze on a finalized context
 *       poisons out[], wipes ctx->st, sets ctx->finalized = 2, and returns
 *       -1.
 */

#ifdef SHUTTLE_DEBUG
#    include <assert.h>
#endif
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#define SHUTTLE_XOF_DECLARE_AVX512 1
#include "symmetric.h"
#include "zeroize.h"

#if defined(SHA3_MODE)

#    include "fips202x8.h"

/* 8-lane SHAKE squeeze with unbuffered final partial-block tail.  out[k]
 * receives out_len bytes for lane k.  Whole rate blocks are squeezed
 * straight into the destination; if out_len % RATE != 0, one extra block
 * is squeezed into a zeroized scratch array to copy the tail, discarding
 * the remaining RATE - tail bytes and finalizing `ctx` (subsequent
 * squeezes poison out[] with SHUTTLE_XOF_FINALIZED_POISON and return -1).
 *
 * RATE is a COMPILE-TIME CONSTANT (SHAKE128_RATE / SHAKE256_RATE), passed
 * as a template parameter through SHAKEX8_SQUEEZE_BODY.  An accumulator
 * loop computes nblocks/off without emitting a hardware `div` under -Os,
 * keeping tools/ct_scan.py clean. */
#    ifdef SHUTTLE_DEBUG
#        define SHAKEX8_DBG_ASSERT_UNFINALIZED() \
            assert(0 && "squeeze on finalized xof_ctx_avx512")
#    else
#        define SHAKEX8_DBG_ASSERT_UNFINALIZED() ((void)0)
#    endif

#    define SHAKEX8_SQUEEZE_BODY(out, out_len, ctx, RATE, SQBLK)         \
        do {                                                             \
            if ((ctx)->finalized) {                                      \
                size_t pk_;                                              \
                for (pk_ = 0; pk_ < 8u; pk_++)                           \
                    if ((out_len) > 0)                                   \
                        memset((out)[pk_], SHUTTLE_XOF_FINALIZED_POISON, \
                               (out_len));                               \
                shuttle_zeroize(&(ctx)->st, sizeof((ctx)->st));          \
                (ctx)->finalized = 2u;                                   \
                SHAKEX8_DBG_ASSERT_UNFINALIZED();                        \
                return -1;                                               \
            }                                                            \
            size_t off_ = 0, nblocks_ = 0;                               \
            while (off_ + (RATE) <= (out_len)) {                         \
                off_ += (RATE);                                          \
                ++nblocks_;                                              \
            }                                                            \
            size_t tail_ = (out_len)-off_;                               \
            if (nblocks_)                                                \
                SQBLK((out)[0], (out)[1], (out)[2], (out)[3], (out)[4],  \
                      (out)[5], (out)[6], (out)[7], nblocks_,            \
                      &(ctx)->st);                                       \
            if (tail_) {                                                 \
                size_t k_;                                               \
                uint8_t b_[8][RATE];                                     \
                SQBLK(b_[0], b_[1], b_[2], b_[3], b_[4], b_[5], b_[6],   \
                      b_[7], 1, &(ctx)->st);                             \
                for (k_ = 0; k_ < 8; k_++)                               \
                    memcpy((out)[k_] + off_, b_[k_], tail_);             \
                shuttle_zeroize(b_, sizeof(b_));                         \
                (ctx)->finalized = 1u;                                   \
            }                                                            \
            return 0;                                                    \
        } while (0)

void xof128_avx512_init(xof_ctx_avx512 *ctx,
                        const uint8_t *const seed[XOF_LANES_AVX512],
                        size_t seed_len)
{
    shake128x8_absorb_once(&ctx->st, seed[0], seed[1], seed[2], seed[3],
                           seed[4], seed[5], seed[6], seed[7], seed_len);
    ctx->finalized = 0u;
}

int xof128_avx512_squeeze(xof_ctx_avx512 *ctx,
                          uint8_t *const out[XOF_LANES_AVX512],
                          size_t out_len)
{
    SHAKEX8_SQUEEZE_BODY(out, out_len, ctx, SHAKE128_RATE,
                         shake128x8_squeezeblocks);
}

void xof256_avx512_init(xof_ctx_avx512 *ctx,
                        const uint8_t *const seed[XOF_LANES_AVX512],
                        size_t seed_len)
{
    shake256x8_absorb_once(&ctx->st, seed[0], seed[1], seed[2], seed[3],
                           seed[4], seed[5], seed[6], seed[7], seed_len);
    ctx->finalized = 0u;
}

int xof256_avx512_squeeze(xof_ctx_avx512 *ctx,
                          uint8_t *const out[XOF_LANES_AVX512],
                          size_t out_len)
{
    SHAKEX8_SQUEEZE_BODY(out, out_len, ctx, SHAKE256_RATE,
                         shake256x8_squeezeblocks);
}

/* Four-lane SHAKE256 on lanes 0-3 of one keccakx8 state (declared in
 * symmetric.h; the scalar schedule in symmetric.c produces the same
 * bytes).  Lanes 4-7 repeat the inputs of lanes 0-3 and their output is
 * discarded: one eight-way permutation costs less than two scalar ones. */
void shake256_lanes4(uint8_t *const out[SHAKE256_LANES], size_t outlen,
                     const uint8_t *const in[SHAKE256_LANES], size_t inlen)
{
    struct {
        keccakx8_state st;
        uint8_t blk[SHAKE256_LANES][SHAKE256_RATE];
        uint8_t spare[SHAKE256_RATE];
    } s;
    size_t off = 0;
    unsigned k;

    shake256x8_absorb_once(&s.st, in[0], in[1], in[2], in[3], in[0], in[1],
                           in[2], in[3], inlen);
    while (off + SHAKE256_RATE <= outlen) {
        shake256x8_squeezeblocks(out[0] + off, out[1] + off, out[2] + off,
                                 out[3] + off, s.spare, s.spare, s.spare,
                                 s.spare, 1, &s.st);
        off += SHAKE256_RATE;
    }
    if (off < outlen) {
        shake256x8_squeezeblocks(s.blk[0], s.blk[1], s.blk[2], s.blk[3],
                                 s.spare, s.spare, s.spare, s.spare, 1,
                                 &s.st);
        for (k = 0; k < SHAKE256_LANES; k++)
            memcpy(out[k] + off, s.blk[k], outlen - off);
    }
    shuttle_zeroize(&s, sizeof s);
}

#else /* NGCC_MODE: 16-way SM3 Hash_DRBG XOF ============================ \
       */

#    include "drng_avx512.h"

void xof256_avx512_init(xof_ctx_avx512 *ctx,
                        const uint8_t *const seed[XOF_LANES_AVX512],
                        size_t seed_len)
{
    sm3xof_avx512_init(ctx, seed, seed_len);
}

int xof256_avx512_squeeze(xof_ctx_avx512 *ctx,
                          uint8_t *const out[XOF_LANES_AVX512],
                          size_t out_len)
{
    sm3xof_avx512_squeeze(ctx, out, out_len);
    return 0;
}

void xof128_avx512_init(xof_ctx_avx512 *ctx,
                        const uint8_t *const seed[XOF_LANES_AVX512],
                        size_t seed_len)
{
    xof256_avx512_init(ctx, seed, seed_len);
}

int xof128_avx512_squeeze(xof_ctx_avx512 *ctx,
                          uint8_t *const out[XOF_LANES_AVX512],
                          size_t out_len)
{
    return xof256_avx512_squeeze(ctx, out, out_len);
}

#endif /* SHA3_MODE / NGCC_MODE */
