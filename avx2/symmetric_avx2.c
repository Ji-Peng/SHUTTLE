/*
 * symmetric_avx2.c -- AVX2 lane-batched XOF variant bodies.
 *
 * Implements xof128/256_avx2_init/squeeze on top of the already-built
 * N-way primitives.  Lengths are SHARED across lanes; the pointer arrays
 * are PER-LANE.
 *
 *   NGCC_MODE: lanes = XOF_LANES_AVX2 = 8 (SM3 Hash_DRBG XOF).  Body =
 *       sm3xof_avx2_init / sm3xof_avx2_squeeze (multi-call refills match
 *       scalar sm3xof_squeeze for any out_len).
 *       xof128_avx2_* alias xof256_avx2_* (the 128/256 collapse).
 *
 *   SHA3_MODE: lanes = XOF_LANES_AVX2 = 4 (Keccak).  Body =
 *       shake{128,256}x4_absorb_once over the per-lane seeds, then
 *       full-rate shake{128,256}x4_squeezeblocks.  The context does NOT
 *       buffer leftover sub-block bytes: any squeeze with
 *       out_len % RATE != 0 discards the remainder of that final rate
 *       block and marks ctx->finalized = 1; any subsequent squeeze on a
 *       finalized context poisons out[], wipes ctx->st, sets
 *       ctx->finalized = 2, and returns -1.  xof128 = SHAKE128 (rate 168),
 *       xof256 = SHAKE256 (rate 136).
 *
 * Compiled only in the avx2 build (USE_AVX2_SHAKE4X selects the SHA3 path;
 * the NGCC path is the default).
 */

#ifdef SHUTTLE_DEBUG
#    include <assert.h>
#endif
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* Pull in the xof_ctx_avx2 typedef + the four xof*_avx2_* prototypes
 * (declared in symmetric.h under this guard); our definitions below must
 * match them. */
#define SHUTTLE_XOF_DECLARE_AVX2 1
#include "symmetric.h"
#include "zeroize.h"

#if defined(SHA3_MODE)

/* 4-lane SHAKE squeeze with unbuffered final partial-block tail.  out[k]
 * receives out_len bytes for lane k.  Whole rate blocks are squeezed
 * straight into the destination; if out_len % RATE != 0, one extra block
 * is squeezed into a zeroized scratch array to copy the tail, discarding
 * the remaining RATE - tail bytes and finalizing `ctx` (subsequent
 * squeezes poison out[] with SHUTTLE_XOF_FINALIZED_POISON and return -1).
 *
 * RATE is a COMPILE-TIME CONSTANT (SHAKE128_RATE / SHAKE256_RATE), passed
 * as a template parameter through SHAKEX4_SQUEEZE_BODY.  An accumulator
 * loop computes nblocks/off without emitting a hardware `div` under -Os,
 * keeping tools/ct_scan.py clean. */
#    ifdef SHUTTLE_DEBUG
#        define SHAKEX4_DBG_ASSERT_UNFINALIZED() \
            assert(0 && "squeeze on finalized xof_ctx_avx2")
#    else
#        define SHAKEX4_DBG_ASSERT_UNFINALIZED() ((void)0)
#    endif

#    define SHAKEX4_SQUEEZE_BODY(out, out_len, ctx, RATE, SQBLK)         \
        do {                                                             \
            if ((ctx)->finalized) {                                      \
                size_t pk_;                                              \
                for (pk_ = 0; pk_ < 4u; pk_++)                           \
                    if ((out_len) > 0)                                   \
                        memset((out)[pk_], SHUTTLE_XOF_FINALIZED_POISON, \
                               (out_len));                               \
                shuttle_zeroize(&(ctx)->st, sizeof((ctx)->st));          \
                (ctx)->finalized = 2u;                                   \
                SHAKEX4_DBG_ASSERT_UNFINALIZED();                        \
                return -1;                                               \
            }                                                            \
            size_t off_ = 0, nblocks_ = 0;                               \
            while (off_ + (RATE) <= (out_len)) {                         \
                off_ += (RATE);                                          \
                ++nblocks_;                                              \
            }                                                            \
            size_t tail_ = (out_len)-off_;                               \
            if (nblocks_)                                                \
                SQBLK((out)[0], (out)[1], (out)[2], (out)[3], nblocks_,  \
                      &(ctx)->st);                                       \
            if (tail_) {                                                 \
                uint8_t b_[4][RATE];                                     \
                SQBLK(b_[0], b_[1], b_[2], b_[3], 1, &(ctx)->st);        \
                memcpy((out)[0] + off_, b_[0], tail_);                   \
                memcpy((out)[1] + off_, b_[1], tail_);                   \
                memcpy((out)[2] + off_, b_[2], tail_);                   \
                memcpy((out)[3] + off_, b_[3], tail_);                   \
                shuttle_zeroize(b_, sizeof(b_));                         \
                (ctx)->finalized = 1u;                                   \
            }                                                            \
            return 0;                                                    \
        } while (0)

void xof128_avx2_init(xof_ctx_avx2 *ctx,
                      const uint8_t *const seed[XOF_LANES_AVX2],
                      size_t seed_len)
{
    shake128x4_absorb_once(&ctx->st, seed[0], seed[1], seed[2], seed[3],
                           seed_len);
    ctx->finalized = 0u;
}

int xof128_avx2_squeeze(xof_ctx_avx2 *ctx,
                        uint8_t *const out[XOF_LANES_AVX2], size_t out_len)
{
    SHAKEX4_SQUEEZE_BODY(out, out_len, ctx, SHAKE128_RATE,
                         shake128x4_squeezeblocks);
}

void xof256_avx2_init(xof_ctx_avx2 *ctx,
                      const uint8_t *const seed[XOF_LANES_AVX2],
                      size_t seed_len)
{
    shake256x4_absorb_once(&ctx->st, seed[0], seed[1], seed[2], seed[3],
                           seed_len);
    ctx->finalized = 0u;
}

int xof256_avx2_squeeze(xof_ctx_avx2 *ctx,
                        uint8_t *const out[XOF_LANES_AVX2], size_t out_len)
{
    SHAKEX4_SQUEEZE_BODY(out, out_len, ctx, SHAKE256_RATE,
                         shake256x4_squeezeblocks);
}

/* Four-lane SHAKE256 on one f1600x4 state (declared in symmetric.h; the
 * scalar schedule in symmetric.c produces the same bytes). */
void shake256_lanes4(uint8_t *const out[SHAKE256_LANES], size_t outlen,
                     const uint8_t *const in[SHAKE256_LANES], size_t inlen)
{
    struct {
        keccakx4_state st;
        uint8_t blk[SHAKE256_LANES][SHAKE256_RATE];
    } s;
    size_t off = 0;
    unsigned k;

    shake256x4_absorb_once(&s.st, in[0], in[1], in[2], in[3], inlen);
    while (off + SHAKE256_RATE <= outlen) {
        shake256x4_squeezeblocks(out[0] + off, out[1] + off, out[2] + off,
                                 out[3] + off, 1, &s.st);
        off += SHAKE256_RATE;
    }
    if (off < outlen) {
        shake256x4_squeezeblocks(s.blk[0], s.blk[1], s.blk[2], s.blk[3], 1,
                                 &s.st);
        for (k = 0; k < SHAKE256_LANES; k++)
            memcpy(out[k] + off, s.blk[k], outlen - off);
    }
    shuttle_zeroize(&s, sizeof s);
}

#else /* NGCC_MODE: 8-way SM3 Hash_DRBG XOF ============================= \
       */

#    include "drng_avx2.h"

void xof256_avx2_init(xof_ctx_avx2 *ctx,
                      const uint8_t *const seed[XOF_LANES_AVX2],
                      size_t seed_len)
{
    sm3xof_avx2_init(ctx, seed, seed_len);
}

int xof256_avx2_squeeze(xof_ctx_avx2 *ctx,
                        uint8_t *const out[XOF_LANES_AVX2], size_t out_len)
{
    sm3xof_avx2_squeeze(ctx, out, out_len);
    return 0;
}

void xof128_avx2_init(xof_ctx_avx2 *ctx,
                      const uint8_t *const seed[XOF_LANES_AVX2],
                      size_t seed_len)
{
    xof256_avx2_init(ctx, seed, seed_len);
}

int xof128_avx2_squeeze(xof_ctx_avx2 *ctx,
                        uint8_t *const out[XOF_LANES_AVX2], size_t out_len)
{
    return xof256_avx2_squeeze(ctx, out, out_len);
}

#endif /* SHA3_MODE / NGCC_MODE */
