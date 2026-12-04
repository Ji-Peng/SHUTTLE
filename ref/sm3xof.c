/*
 * sm3xof.c -- self-contained SM3 Hash_DRBG XOF for SHUTTLE (NGCC mode).
 *
 * Incremental SM3 hashing in Hash_df handles arbitrary seed lengths
 * without heap allocation. All multi-precision updates on the 440-bit
 * state run in fixed iteration counts without data-dependent branches or
 * divisions.
 */
#include "sm3xof.h"

#include <string.h>

#include "sm3_lanes.h"
#include "zeroize.h"

typedef struct {
    uint32_t dgst[8];
    uint64_t nbytes;
    uint8_t buf[64];
} sm3_state;

static inline uint32_t sm3_rotl32(uint32_t x, unsigned int n)
{
    n &= 31u;
    return (x << n) | (x >> ((32u - n) & 31u));
}

static inline uint32_t sm3_p0(uint32_t x)
{
    return x ^ sm3_rotl32(x, 9u) ^ sm3_rotl32(x, 17u);
}

static inline uint32_t sm3_p1(uint32_t x)
{
    return x ^ sm3_rotl32(x, 15u) ^ sm3_rotl32(x, 23u);
}

static inline uint32_t sm3_load_be32(const uint8_t p[4])
{
    return ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) |
           ((uint32_t)p[2] << 8) | (uint32_t)p[3];
}

static inline void sm3_store_be32(uint8_t p[4], uint32_t v)
{
    p[0] = (uint8_t)(v >> 24);
    p[1] = (uint8_t)(v >> 16);
    p[2] = (uint8_t)(v >> 8);
    p[3] = (uint8_t)v;
}

/* SM3 round constant T_j rotated left by j mod 32 (GB/T 32905-2016),
 * as a constant expression. */
#define SM3_TJ(j)                                             \
    ((((j) < 16 ? 0x79CC4519U : 0x7A879D8AU) << ((j) % 32)) | \
     (((j) < 16 ? 0x79CC4519U : 0x7A879D8AU) >> ((32 - (j) % 32) % 32)))

#define SM3_FF0(x, y, z) ((x) ^ (y) ^ (z))
#define SM3_FF1(x, y, z) (((x) & (y)) | (((x) | (y)) & (z)))
#define SM3_GG0(x, y, z) ((x) ^ (y) ^ (z))
#define SM3_GG1(x, y, z) ((((y) ^ (z)) & (x)) ^ (z))

/* One SM3 round on the rotating register names (A..H). The variables that
 * the textbook round shifts (D <- C, C <- B <<< 9, ...) are renamed by the
 * caller instead of moved, so only B, D, F, H are written here. */
#define SM3_ROUND(A, B, C, D, E, F, G, H, FF, GG, j, wj, wj4)    \
    do {                                                         \
        uint32_t a12_ = sm3_rotl32(A, 12u);                      \
        uint32_t ss1_ = sm3_rotl32(a12_ + (E + SM3_TJ(j)), 7u);  \
        uint32_t ss2_ = ss1_ ^ a12_;                             \
        uint32_t tt1_ = FF(A, B, C) + D + ((wj) ^ (wj4)) + ss2_; \
        uint32_t tt2_ = GG(E, F, G) + H + (wj) + ss1_;           \
        B = sm3_rotl32(B, 9u);                                   \
        F = sm3_rotl32(F, 19u);                                  \
        D = tt1_;                                                \
        H = sm3_p0(tt2_);                                        \
    } while (0)

/* Message expansion on a 16-word ring: W[i mod 16] <- W_i for i >= 16. */
#define SM3_EXPAND(i)                                          \
    (w[(i)&15] = sm3_p1(w[(i)&15] ^ w[((i) + 7) & 15] ^        \
                        sm3_rotl32(w[((i) + 13) & 15], 15u)) ^ \
                 sm3_rotl32(w[((i) + 3) & 15], 7u) ^ w[((i) + 10) & 15])
#define SM3_WJ4(j) \
    (((j) + 4 < 16) ? w[((j) + 4) & 15] : SM3_EXPAND((j) + 4))

/* Four rounds j..j+3; after them the register names are back in order. */
#define SM3_ROUND4(FF, GG, j)                                             \
    SM3_ROUND(a, b, c, d, e, f, g, h, FF, GG, (j), w[(j)&15],             \
              SM3_WJ4(j));                                                \
    SM3_ROUND(d, a, b, c, h, e, f, g, FF, GG, (j) + 1, w[((j) + 1) & 15], \
              SM3_WJ4((j) + 1));                                          \
    SM3_ROUND(c, d, a, b, g, h, e, f, FF, GG, (j) + 2, w[((j) + 2) & 15], \
              SM3_WJ4((j) + 2));                                          \
    SM3_ROUND(b, c, d, a, f, g, h, e, FF, GG, (j) + 3, w[((j) + 3) & 15], \
              SM3_WJ4((j) + 3))

/* SM3 compression, fully unrolled. W_{j+4} is expanded just before round j
 * reads it, so the ring holds W_j .. W_{j+4} when round j runs. */
static void sm3_compress(uint32_t dgst[8], const uint8_t *msg,
                         size_t blocks)
{
    uint32_t w[16];
    uint32_t a, b, c, d, e, f, g, h;
    unsigned int i;

    while (blocks-- > 0) {
        for (i = 0; i < 16u; i++) {
            w[i] = sm3_load_be32(msg + 4u * i);
        }
        a = dgst[0];
        b = dgst[1];
        c = dgst[2];
        d = dgst[3];
        e = dgst[4];
        f = dgst[5];
        g = dgst[6];
        h = dgst[7];

        SM3_ROUND4(SM3_FF0, SM3_GG0, 0);
        SM3_ROUND4(SM3_FF0, SM3_GG0, 4);
        SM3_ROUND4(SM3_FF0, SM3_GG0, 8);
        SM3_ROUND4(SM3_FF0, SM3_GG0, 12);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 16);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 20);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 24);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 28);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 32);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 36);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 40);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 44);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 48);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 52);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 56);
        SM3_ROUND4(SM3_FF1, SM3_GG1, 60);

        dgst[0] ^= a;
        dgst[1] ^= b;
        dgst[2] ^= c;
        dgst[3] ^= d;
        dgst[4] ^= e;
        dgst[5] ^= f;
        dgst[6] ^= g;
        dgst[7] ^= h;
        msg += 64;
    }
    shuttle_zeroize(w, sizeof(w));
}

static void sm3_init(sm3_state *st)
{
    st->dgst[0] = 0x7380166FU;
    st->dgst[1] = 0x4914B2B9U;
    st->dgst[2] = 0x172442D7U;
    st->dgst[3] = 0xDA8A0600U;
    st->dgst[4] = 0xA96F30BCU;
    st->dgst[5] = 0x163138AAU;
    st->dgst[6] = 0xE38DEE4DU;
    st->dgst[7] = 0xB0FB0E4EU;
    st->nbytes = 0;
}

static void sm3_update(sm3_state *st, const uint8_t *in, size_t len)
{
    size_t pos = (size_t)(st->nbytes & 63u);
    st->nbytes += (uint64_t)len;

    if (pos > 0 && len >= 64u - pos) {
        size_t take = 64u - pos;
        memcpy(st->buf + pos, in, take);
        sm3_compress(st->dgst, st->buf, 1u);
        in += take;
        len -= take;
        pos = 0;
    }
    if (len >= 64u) {
        size_t nblk = len >> 6;
        sm3_compress(st->dgst, in, nblk);
        in += nblk << 6;
        len &= 63u;
    }
    if (len > 0) {
        memcpy(st->buf + pos, in, len);
    }
}

static void sm3_final(sm3_state *st, uint8_t out[SM3XOF_OUTLEN])
{
    size_t pos = (size_t)(st->nbytes & 63u);
    uint64_t bitlen = st->nbytes << 3;
    unsigned int i;

    st->buf[pos++] = 0x80u;
    if (pos > 56u) {
        memset(st->buf + pos, 0, 64u - pos);
        sm3_compress(st->dgst, st->buf, 1u);
        pos = 0;
    }
    memset(st->buf + pos, 0, 56u - pos);
    sm3_store_be32(st->buf + 56, (uint32_t)(bitlen >> 32));
    sm3_store_be32(st->buf + 60, (uint32_t)bitlen);
    sm3_compress(st->dgst, st->buf, 1u);

    for (i = 0; i < 8u; i++) {
        sm3_store_be32(out + 4u * i, st->dgst[i]);
    }
}

static void sm3_oneshot(uint8_t out[SM3XOF_OUTLEN], const uint8_t *in,
                        size_t len)
{
    sm3_state st;
    sm3_init(&st);
    if (len > 0) {
        sm3_update(&st, in, len);
    }
    sm3_final(&st, out);
    shuttle_zeroize(&st, sizeof(st));
}

#if SM3L_LANES >= 2
/* Point every lane of a lane-kernel call at m0, except lane 1 at m1. */
static void sm3l_two_chains(sm3l_state *st, const uint8_t *m0,
                            const uint8_t *m1, size_t nblk)
{
    const uint8_t *m[SM3L_LANES];
    unsigned int k;

    for (k = 0; k < SM3L_LANES; k++) {
        m[k] = m0;
    }
    m[1] = m1;
    sm3l_compress(st, m, nblk);
}

/* Hash_df deriving SM3XOF_SEEDLEN (55) bytes = first 55 bytes of two SM3
 * digests over (counter || u32_be(440) || parts[0] || ... || parts[n-1])
 * for counter = 1, 2.
 *
 * The two chains hash the same bytes except the counter byte, which lies
 * in the first block. They run as lanes 0 and 1 of the lane kernel: the
 * first block is staged once per chain (buf[0], buf[1]); every later
 * block is read by both lanes from the same buffer or straight from the
 * input. */
static void sm3xof_df_parts(uint8_t out[SM3XOF_SEEDLEN],
                            const uint8_t *const parts[],
                            const size_t lens[], size_t nparts)
{
    uint8_t buf[2][64];
    uint8_t dg[SM3L_LANES][SM3XOF_OUTLEN];
    sm3l_state st;
    uint64_t nbytes = 5u;
    size_t pos = 5u;
    /* 1 while the first block (which differs per chain) is staged. */
    unsigned int first = 1u;
    size_t i;

    buf[0][0] = 0x01u;
    buf[1][0] = 0x02u;
    sm3_store_be32(buf[0] + 1, (uint32_t)(8u * SM3XOF_SEEDLEN));
    sm3_store_be32(buf[1] + 1, (uint32_t)(8u * SM3XOF_SEEDLEN));
    sm3l_init(&st);

    for (i = 0; i < nparts; i++) {
        const uint8_t *in = parts[i];
        size_t len = lens[i];

        nbytes += (uint64_t)len;
        while (len > 0) {
            if (pos == 0 && len >= 64u) {
                size_t nblk = len >> 6;
                sm3l_two_chains(&st, in, in, nblk);
                in += nblk << 6;
                len &= 63u;
            } else {
                size_t take = 64u - pos;
                if (take > len) {
                    take = len;
                }
                memcpy(buf[0] + pos, in, take);
                if (first) {
                    memcpy(buf[1] + pos, in, take);
                }
                pos += take;
                in += take;
                len -= take;
                if (pos == 64u) {
                    sm3l_two_chains(&st, buf[0], buf[first], 1u);
                    first = 0u;
                    pos = 0;
                }
            }
        }
    }

    /* Padding: 0x80, zeros, 64-bit big-endian bit length; one or two
     * blocks. */
    {
        uint64_t bitlen = nbytes << 3;
        size_t k;

        buf[0][pos] = 0x80u;
        for (k = pos + 1u; k < 64u; k++) {
            buf[0][k] = 0;
        }
        if (first) {
            memcpy(buf[1] + pos, buf[0] + pos, 64u - pos);
        }
        if (pos + 1u > 56u) {
            sm3l_two_chains(&st, buf[0], buf[first], 1u);
            first = 0u;
            memset(buf[0], 0, 56u);
        }
        sm3_store_be32(buf[0] + 56, (uint32_t)(bitlen >> 32));
        sm3_store_be32(buf[0] + 60, (uint32_t)bitlen);
        if (first) {
            memcpy(buf[1] + 56, buf[0] + 56, 8u);
        }
        sm3l_two_chains(&st, buf[0], buf[first], 1u);
    }

    sm3l_store(&st, dg);
    memcpy(out, dg[0], SM3XOF_OUTLEN);
    memcpy(out + SM3XOF_OUTLEN, dg[1], SM3XOF_SEEDLEN - SM3XOF_OUTLEN);
    shuttle_zeroize(buf, sizeof(buf));
    shuttle_zeroize(dg, sizeof(dg));
    shuttle_zeroize(&st, sizeof(st));
}
#else
/* Hash_df deriving SM3XOF_SEEDLEN (55) bytes = first 55 bytes of two SM3
 * blocks over (counter || u32_be(440) || parts[0] || ... || parts[n-1])
 * for counter = 1, 2. */
static void sm3xof_df_parts(uint8_t out[SM3XOF_SEEDLEN],
                            const uint8_t *const parts[],
                            const size_t lens[], size_t nparts)
{
    uint8_t temp[2 * SM3XOF_OUTLEN];
    uint8_t hdr[5];
    sm3_state st;
    unsigned int ctr;
    size_t i;

    sm3_store_be32(hdr + 1, (uint32_t)(8u * SM3XOF_SEEDLEN));
    for (ctr = 1u; ctr <= 2u; ctr++) {
        hdr[0] = (uint8_t)ctr;
        sm3_init(&st);
        sm3_update(&st, hdr, sizeof(hdr));
        for (i = 0; i < nparts; i++) {
            if (lens[i] > 0) {
                sm3_update(&st, parts[i], lens[i]);
            }
        }
        sm3_final(&st, temp + (size_t)(ctr - 1u) * SM3XOF_OUTLEN);
    }
    memcpy(out, temp, SM3XOF_SEEDLEN);
    shuttle_zeroize(temp, sizeof(temp));
    shuttle_zeroize(&st, sizeof(st));
}

#endif /* SM3L_LANES */

void sm3xof_init_parts(sm3xof_ctx *ctx, const uint8_t *const parts[],
                       const size_t lens[], size_t nparts)
{
    memset(ctx, 0, sizeof(*ctx));
    sm3xof_df_parts(ctx->V, parts, lens, nparts);
    ctx->ctr[SM3XOF_SEEDLEN - 1] = 0x01u;
    ctx->state = 0u;
}

void sm3xof_init(sm3xof_ctx *ctx, const uint8_t *seed, size_t seed_len)
{
    const uint8_t *parts[1];
    size_t lens[1];

    parts[0] = seed;
    lens[0] = seed_len;
    sm3xof_init_parts(ctx, parts, lens, 1u);
}

void sm3xof_prepare_squeeze(sm3xof_ctx *ctx)
{
    if (ctx->state != 0u) {
        uint8_t padded_v[1 + SM3XOF_SEEDLEN];
        uint8_t h[SM3XOF_SEEDLEN];

        if (ctx->state == 1u) {
            const uint8_t *c_parts[1];
            size_t c_lens[1];

            padded_v[0] = 0x00u;
            memcpy(padded_v + 1, ctx->V, SM3XOF_SEEDLEN);
            c_parts[0] = padded_v;
            c_lens[0] = sizeof(padded_v);
            sm3xof_df_parts(ctx->C, c_parts, c_lens, 1u);
            ctx->state = 2u;
        }

        memset(h, 0, sizeof(h));
        padded_v[0] = 0x03u;
        memcpy(padded_v + 1, ctx->V, SM3XOF_SEEDLEN);
        sm3_oneshot(h + (SM3XOF_SEEDLEN - SM3XOF_OUTLEN), padded_v,
                    sizeof(padded_v));
        sm3xof_plus_bn55(ctx->V, h, ctx->C, ctx->ctr);
        sm3xof_inc_bn55(ctx->ctr);
        shuttle_zeroize(padded_v, sizeof(padded_v));
        shuttle_zeroize(h, sizeof(h));
    } else {
        ctx->state = 1u;
    }
}

#if SM3L_LANES >= 2
/* Squeeze out_len bytes: block i of the output is SM3(V + i), a one-block
 * message (55 bytes, 0x80, length 440). Up to SM3L_LANES blocks run as
 * lanes of one kernel call; a single-block squeeze stays scalar. */
void sm3xof_squeeze(sm3xof_ctx *ctx, uint8_t *out, size_t out_len)
{
    uint8_t data[SM3XOF_SEEDLEN];
    uint8_t blk[SM3L_LANES][64];
    uint8_t dg[SM3L_LANES][SM3XOF_OUTLEN];
    const uint8_t *m[SM3L_LANES];
    sm3l_state st;
    size_t rem = out_len;
    size_t off = 0;
    unsigned int k;

    sm3xof_prepare_squeeze(ctx);
    memcpy(data, ctx->V, SM3XOF_SEEDLEN);

    if (out_len <= SM3XOF_OUTLEN) {
        if (out_len > 0) {
            sm3_oneshot(dg[0], data, SM3XOF_SEEDLEN);
            memcpy(out, dg[0], out_len);
        }
    } else {
        for (k = 0; k < SM3L_LANES; k++) {
            memset(blk[k], 0, sizeof(blk[k]));
            blk[k][SM3XOF_SEEDLEN] = 0x80u;
            sm3_store_be32(blk[k] + 60, (uint32_t)(8u * SM3XOF_SEEDLEN));
            m[k] = blk[k];
        }
        while (rem > 0) {
            /* Lanes beyond the remaining output hash spare counter
             * values; their digests are discarded. */
            for (k = 0; k < SM3L_LANES; k++) {
                memcpy(blk[k], data, SM3XOF_SEEDLEN);
                sm3xof_inc_bn55(data);
            }
            sm3l_init(&st);
            sm3l_compress(&st, m, 1u);
            sm3l_store(&st, dg);
            for (k = 0; k < SM3L_LANES && rem > 0; k++) {
                size_t take = (rem >= SM3XOF_OUTLEN) ? SM3XOF_OUTLEN : rem;
                memcpy(out + off, dg[k], take);
                off += take;
                rem -= take;
            }
        }
        shuttle_zeroize(&st, sizeof(st));
    }

    shuttle_zeroize(data, sizeof(data));
    shuttle_zeroize(blk, sizeof(blk));
    shuttle_zeroize(dg, sizeof(dg));
}
#else
void sm3xof_squeeze(sm3xof_ctx *ctx, uint8_t *out, size_t out_len)
{
    uint8_t data[SM3XOF_SEEDLEN];
    uint8_t w[SM3XOF_OUTLEN];
    size_t rem = out_len;
    size_t off = 0;

    sm3xof_prepare_squeeze(ctx);

    memcpy(data, ctx->V, SM3XOF_SEEDLEN);
    while (rem > 0) {
        size_t take = (rem >= SM3XOF_OUTLEN) ? SM3XOF_OUTLEN : rem;
        sm3_oneshot(w, data, SM3XOF_SEEDLEN);
        memcpy(out + off, w, take);
        off += take;
        rem -= take;
        if (rem > 0) {
            sm3xof_inc_bn55(data);
        }
    }

    shuttle_zeroize(data, sizeof(data));
    shuttle_zeroize(w, sizeof(w));
}
#endif /* SM3L_LANES */
