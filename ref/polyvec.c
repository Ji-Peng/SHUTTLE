/*
 * polyvec.c -- vector-level XOF-driven sampling surface (scalar
 * reference).
 *
 * Implements ExpandSeeds, ExpandSigningSeeds, ExpandA, ExpandS, SampleC,
 * and SampleY.
 *
 * PRNG byte schedules (KAT-normative):
 *   ExpandSeeds        : absorb 0x00 || xi || LE16(EM) || LE32(kappa);
 *                        squeeze 6*LAMBDA/8 bytes.
 *   ExpandSigningSeeds : absorb 0x01 || K || rnd || mu || LE32(kappa);
 *                        squeeze 2*LAMBDA/8 bytes.
 *   ExpandA (per lane) : absorb 0x02 || seedA || LE16(t);
 * UNIFORM_DRAW-byte squeezes; agen chunk then hAgen chunk. ExpandS (per
 * lane) : absorb 0x03 || seedsk || LE16(t); 392-byte noise mini-batches; s
 * chunk then e chunk. SampleC            : absorb 0x07 || seedC ||
 * LE16(0); SAMPLEC_DRAW-byte squeezes; Fisher-Yates over TAU positions.
 *   SampleY            : L sub-streams XOF(0x08 || seedY || LE8(j)), 0 <=
 * j < L (SHA3-128: SHAKE128, L=8, U=168 B; SHA3-256/512: SHAKE256, L=8,
 * U=136 B; NGCC: L=16, U=128 B), concatenated in lane-major L x U units
 * into one continuous stream: sign block (ceil(KVEC*N/8) B) || pool block
 * (SAMPLE_Y_POOL_BYTES B) || up to SAMPLE_Y_BATCH_CAP 128-byte
 * mini-batches.
 */
#include "polyvec.h"

#include <string.h>

#include "rcdt_tables.h"
#include "test/prof.h"
#include "zeroize.h"

#ifdef MEASURE_JK
/* Off-path measurement hook counting XOF refill blocks / units J. */
unsigned long shuttle_jk_blocks = 0;
unsigned long shuttle_jk_hist[8192] = {0};
static unsigned long shuttle_jk_snap = 0;
static void shuttle_jk_begin(void)
{
    shuttle_jk_snap = shuttle_jk_blocks;
}
static void shuttle_jk_end(void)
{
    unsigned long j = shuttle_jk_blocks - shuttle_jk_snap;
    shuttle_jk_hist[j < 8192 ? j : 8191]++;
}
#endif

static void put_le16(uint8_t *p, uint16_t x)
{
    p[0] = (uint8_t)(x & 0xFFu);
    p[1] = (uint8_t)((x >> 8) & 0xFFu);
}

static void put_le32(uint8_t *p, uint32_t x)
{
    p[0] = (uint8_t)(x & 0xFFu);
    p[1] = (uint8_t)((x >> 8) & 0xFFu);
    p[2] = (uint8_t)((x >> 16) & 0xFFu);
    p[3] = (uint8_t)((x >> 24) & 0xFFu);
}

static uint32_t get_le_masked(const uint8_t *p, unsigned nbytes,
                              uint32_t mask)
{
    uint32_t x = 0;
    unsigned i;
    for (i = 0; i < nbytes; i++)
        x |= (uint32_t)p[i] << (8 * i);
    return x & mask;
}

/* ===================================================================== *
 *  ExpandSeeds (DS 0x00, xof256, single one-shot)                       *
 * ===================================================================== */
void expand_seeds(uint8_t T[EXPAND_SEEDS_BYTES],
                  const uint8_t xi[SECRETSEEDBYTES], uint32_t kappa)
{
    uint8_t in[1 + SECRETSEEDBYTES + 2 + 4];
    xof_ctx ctx;
    in[0] = DS_EXPAND_SEEDS;
    memcpy(in + 1, xi, SECRETSEEDBYTES);
    put_le16(in + 1 + SECRETSEEDBYTES, (uint16_t)EM);
    put_le32(in + 1 + SECRETSEEDBYTES + 2, kappa);
    xof256_init(&ctx, in, sizeof(in));
    xof256_squeeze(&ctx, T, EXPAND_SEEDS_BYTES);
    shuttle_zeroize(in, sizeof(in));
    shuttle_zeroize(&ctx, sizeof(ctx));
}

/* ===================================================================== *
 *  ExpandSigningSeeds (DS 0x01, xof256, single one-shot, Sign-only)     *
 * ===================================================================== */
void expand_signing_seeds(uint8_t seedY[SECRETSEEDBYTES],
                          const uint8_t K[CHALLENGESEEDBYTES],
                          const uint8_t rnd[RNDBYTES],
                          const uint8_t mu[CHALLENGESEEDBYTES],
                          uint32_t kappa)
{
    uint8_t in[1 + CHALLENGESEEDBYTES + RNDBYTES + CHALLENGESEEDBYTES + 4];
    size_t off = 0;
    xof_ctx ctx;
    in[off++] = DS_EXPAND_SIGNING;
    memcpy(in + off, K, CHALLENGESEEDBYTES);
    off += CHALLENGESEEDBYTES;
    memcpy(in + off, rnd, RNDBYTES);
    off += RNDBYTES;
    memcpy(in + off, mu, CHALLENGESEEDBYTES);
    off += CHALLENGESEEDBYTES;
    put_le32(in + off, kappa);
    off += 4;
    xof256_init(&ctx, in, off);
    xof256_squeeze(&ctx, seedY, SECRETSEEDBYTES);
    shuttle_zeroize(in, sizeof(in));
    shuttle_zeroize(&ctx, sizeof(ctx));
}

/* ===================================================================== *
 *  16-lane uniform-reject stream (ExpandA)                              *
 * ===================================================================== */
_Static_assert(UNIFORM_DRAW >= (size_t)BQ &&
                   (UNIFORM_DRAW % (size_t)BQ) == 0,
               "UNIFORM_DRAW must be a positive multiple of BQ");
_Static_assert(SAMPLEC_DRAW >= (size_t)BN &&
                   (SAMPLEC_DRAW % (size_t)BN) == 0,
               "SAMPLEC_DRAW must be a positive multiple of BN");

typedef struct {
    uint8_t nonce[1 + SEEDBYTES + 2];
    size_t nonce_len;
    uint16_t lane;
    size_t pos, avail;
    size_t drawn;
    int ctx_ready;
    xof_ctx ctx;
    uint8_t buf[UNIFORM_DRAW];
} uniform_stream;

static void us_draw_slice(uniform_stream *us)
{
    if (!us->ctx_ready) {
        put_le16(us->nonce + 1 + SEEDBYTES, us->lane);
        xof128_init(&us->ctx, us->nonce, us->nonce_len);
        if (us->drawn) {
            uint8_t skip[UNIFORM_DRAW];
            size_t left = us->drawn;
            while (left) {
                size_t s = left < UNIFORM_DRAW ? left : UNIFORM_DRAW;
                xof128_squeeze(&us->ctx, skip, s);
                left -= s;
            }
        }
        us->ctx_ready = 1;
    }
    xof128_squeeze(&us->ctx, us->buf, UNIFORM_DRAW);
    us->pos = 0;
    us->avail = UNIFORM_DRAW;
    us->drawn += UNIFORM_DRAW;
}

static void us_fill(uniform_stream *us)
{
    us->ctx_ready = 0;
    us->drawn = 0;
    us_draw_slice(us);
}

static void us_init(uniform_stream *us, const uint8_t *seedA,
                    unsigned lane)
{
    us->nonce[0] = DS_EXPAND_A;
    memcpy(us->nonce + 1, seedA, SEEDBYTES);
    us->nonce_len = 1 + SEEDBYTES + 2;
    us->lane = (uint16_t)lane;
    us_fill(us);
}

static uint16_t us_next_candidate(uniform_stream *us)
{
    uint32_t mask = (1u << DQ_BITS) - 1u;
    uint16_t a;
    if (us->pos + BQ > us->avail)
        us_draw_slice(us);
    a = (uint16_t)get_le_masked(us->buf + us->pos, BQ, mask);
    us->pos += BQ;
    return a;
}

static void uniform_reject_chunk(uniform_stream *us, uint16_t *dst,
                                 size_t count)
{
    size_t k;
    for (k = 0; k < count; k++) {
        uint16_t a;
        do {
            a = us_next_candidate(us);
        } while (a >= (uint16_t)Q);
        dst[k] = a;
    }
}

int expand_a(poly16 agen[EM], poly16 hAgen[EM * ELL],
             const uint8_t seedA[SEEDBYTES])
{
    uint16_t *abar = (uint16_t *)agen;
    uint16_t *hbar = (uint16_t *)hAgen;
    const size_t na = (size_t)EM * N;
    const size_t nh = (size_t)EM * ELL * N;
    const size_t wa = na / XOF_STREAMS;
    const size_t wh = nh / XOF_STREAMS;
    unsigned t;

    _Static_assert(((EM * N) % XOF_STREAMS) == 0,
                   "EM*n must split into 16 lanes");
    _Static_assert(((EM * ELL * N) % XOF_STREAMS) == 0,
                   "EM*ELL*n must split into 16 lanes");
    _Static_assert(sizeof(poly16) == 2 * N, "poly16 flat layout");

    for (t = 0; t < XOF_STREAMS; t++) {
        uniform_stream us;
        us_init(&us, seedA, t);
        uniform_reject_chunk(&us, abar + (size_t)t * wa, wa);
        uniform_reject_chunk(&us, hbar + (size_t)t * wh, wh);
    }
    return 0;
}

/* ===================================================================== *
 *  16-lane noise stream (ExpandS) -- one fixed squeeze per fill         *
 * ===================================================================== */
void gauss_stream_init(gauss_stream *gs, uint8_t tag, const uint8_t *seed,
                       unsigned lane)
{
    uint8_t nonce[1 + CHALLENGESEEDBYTES + 2];
    size_t seedlen =
        (tag == DS_SAMPLE_Y) ? SECRETSEEDBYTES : CHALLENGESEEDBYTES;
    gs->tag = tag;
    gs->seed = seed;
    gs->lane = (uint16_t)lane;
    gs->pos = 0;
    gs->avail = 0;
    gs->bulk_ptr = NULL;
    gs->bulk_left = 0;
    gs->ff_blocks = 0;
    gs->fill_count = 0;
    nonce[0] = tag;
    memcpy(nonce + 1, seed, seedlen);
    put_le16(nonce + 1 + seedlen, gs->lane);
    xof256_init(&gs->ctx, nonce, 1 + seedlen + 2);
    shuttle_zeroize(nonce, sizeof(nonce));
}

static void gs_fill(gauss_stream *gs)
{
    size_t blk = gauss_block_bytes(gs->tag, gs->fill_count);
#ifdef MEASURE_JK
    shuttle_jk_blocks++;
#endif
    xof256_squeeze(&gs->ctx, gs->buf + gs->avail, blk);
    gs->avail += blk;
    gs->fill_count++;
}

void gs_ensure(gauss_stream *gs, size_t need)
{
    if (gs->avail - gs->pos >= need)
        return;
    {
        size_t left = gs->avail - gs->pos;
        if (left)
            memmove(gs->buf, gs->buf + gs->pos, left);
        gs->pos = 0;
        gs->avail = left;
        gs_fill(gs);
    }
}

static void noise_minibatch(gauss_stream *gs, int32_t *dst, size_t *cnt,
                            size_t want, const uint32_t Z[][3],
                            int entries)
{
    int32_t mag[NOISE_BATCH];
    const uint8_t *tailp;
    int j;
    gs_ensure(gs, NOISE_MINIBATCH_RAND_BYTES);
    noise_magnitude_batch(mag, gs->buf + gs->pos, Z, entries);
    tailp = gs->buf + gs->pos + NOISE_CDT_BYTES;
    for (j = 0; j < NOISE_BATCH; j++) {
        uint32_t f = (uint32_t)(tailp[j >> 2] >> (2 * (j & 3))) & 3u;
        uint32_t reject = ct_is_zero_u32((uint32_t)mag[j]) & (f >> 1);
        int32_t r = ct_sel_i32(f & 1u, -mag[j], mag[j]);
        if (*cnt < want && !reject)
            dst[(*cnt)++] = r;
    }
    gs->pos += NOISE_MINIBATCH_RAND_BYTES;
    shuttle_zeroize(mag, sizeof(mag));
}

int expand_s(poly s1s2[ELL + EM], const uint8_t seedsk[CHALLENGESEEDBYTES])
{
    int32_t *sbar = s1s2[0].coeffs;
    int32_t *ebar = s1s2[ELL].coeffs;
    const size_t ns = (size_t)ELL * N;
    const size_t ne = (size_t)EM * N;
    const size_t ws = ns / XOF_STREAMS;
    const size_t we = ne / XOF_STREAMS;
    unsigned t;

    _Static_assert(((ELL * N) % XOF_STREAMS) == 0,
                   "ELL*n must split into 16 lanes");
    _Static_assert(((EM * N) % XOF_STREAMS) == 0,
                   "EM*n must split into 16 lanes");
    _Static_assert(sizeof(poly) == 4 * N, "poly flat layout");
    _Static_assert(ELL + EM >= 2,
                   "s1s2 holds ELL s-polys then EM e-polys");

    for (t = 0; t < XOF_STREAMS; t++) {
        gauss_stream gs;
        size_t cnt;
#ifdef MEASURE_JK
        shuttle_jk_begin();
#endif
        gauss_stream_init(&gs, DS_EXPAND_S, seedsk, t);
        cnt = 0;
        while (cnt < ws)
            noise_minibatch(&gs, sbar + (size_t)t * ws, &cnt, ws,
                            RCDT_NOISE_S, RCDT_NOISE_S_ENTRIES);
        cnt = 0;
        while (cnt < we)
            noise_minibatch(&gs, ebar + (size_t)t * we, &cnt, we,
                            RCDT_NOISE_E, RCDT_NOISE_E_ENTRIES);
#ifdef MEASURE_JK
        shuttle_jk_end();
#endif
        shuttle_zeroize(&gs, sizeof(gs));
    }
    return 0;
}

/* ===================================================================== *
 *  SampleC (DS 0x07, xof256, single ctx; partial Fisher-Yates)          *
 * ===================================================================== */
void sample_c(poly *c, const uint8_t seedC[CHALLENGESEEDBYTES])
{
    uint8_t nonce[1 + CHALLENGESEEDBYTES + 2];
    uint8_t block[SAMPLEC_DRAW];
    size_t pos = 0, avail = 0;
    uint32_t mask = (1u << DN_BITS) - 1u;
    int i;
    xof_ctx ctx;

    nonce[0] = DS_SAMPLE_C;
    memcpy(nonce + 1, seedC, CHALLENGESEEDBYTES);
    put_le16(nonce + 1 + CHALLENGESEEDBYTES, 0u);
    xof256_init(&ctx, nonce, sizeof(nonce));

    for (i = 0; i < N; i++)
        c->coeffs[i] = 0;

    for (i = N - TAU; i < N; i++) {
        uint32_t j;
        do {
            if (pos + BN > avail) {
                xof256_squeeze(&ctx, block, SAMPLEC_DRAW);
                pos = 0;
                avail = SAMPLEC_DRAW;
            }
            j = get_le_masked(block + pos, BN, mask);
            pos += BN;
        } while (j > (uint32_t)i);
        c->coeffs[i] = c->coeffs[j];
        c->coeffs[j] = 1;
    }
    shuttle_zeroize(nonce, sizeof(nonce));
    shuttle_zeroize(block, sizeof(block));
    shuttle_zeroize(&ctx, sizeof(ctx));
}

/* ===================================================================== *
 *  SampleY (DS 0x08, single combined lane-major stream)                 *
 * ===================================================================== *
 * Sub-stream j (0 <= j < SAMPLE_Y_LANES) absorbs 0x08 || seedY || LE8(j)
 * via sample_y_xof_init (SHAKE128 at SHA3-128, SHAKE256 at SHA3-256/512,
 * SM3 Hash_DRBG XOF in NGCC default mode).  Because units are lane-major
 * (lane 0's U bytes, lane 1's U bytes, ...), squeezing one lane
 * (U = SAMPLE_Y_LANE_UNIT_BYTES bytes: 168 in SHA3-128, 136 in
 * SHA3-256/512, 128 in NGCC default mode) per refill in cycling lane order
 * produces the exact same byte stream as squeezing all L lanes per unit in
 * SIMD while avoiding unused trailing-lane work on the final unit in
 * scalar builds. */
void sample_y_stream_init(sample_y_stream *ys,
                          const uint8_t seedY[SECRETSEEDBYTES])
{
    uint8_t in[1 + SECRETSEEDBYTES + 1];
    unsigned j;
    in[0] = DS_SAMPLE_Y;
    memcpy(in + 1, seedY, SECRETSEEDBYTES);
    for (j = 0; j < SAMPLE_Y_LANES; j++) {
        in[1 + SECRETSEEDBYTES] = (uint8_t)j;
        sample_y_xof_init(&ys->lanes[j], in, sizeof(in));
    }
    shuttle_zeroize(in, sizeof(in));
    ys->next_lane = 0;
    ys->pos = 0;
    ys->avail = 0;
    ys->err = 0;
}

int sample_y_stream_ensure(sample_y_stream *ys, size_t need)
{
    if (ys->err != 0)
        return -1;
    while (ys->avail < need) {
        if (ys->pos + ys->avail + (size_t)SAMPLE_Y_LANE_UNIT_BYTES >
            sizeof(ys->buf)) {
            if (ys->avail)
                memmove(ys->buf, ys->buf + ys->pos, ys->avail);
            ys->pos = 0;
        }
        {
            PROF_START(ts);
            sample_y_xof_squeeze(&ys->lanes[ys->next_lane],
                                 ys->buf + ys->pos + ys->avail,
                                 SAMPLE_Y_LANE_UNIT_BYTES);
            PROF_STOP(PT_G_SHAKE, ts);
        }
#ifdef MEASURE_JK
        if (ys->next_lane == 0)
            shuttle_jk_blocks++;
#endif
        ys->next_lane = (ys->next_lane + 1u) & (SAMPLE_Y_LANES - 1u);
        ys->avail += SAMPLE_Y_LANE_UNIT_BYTES;
    }
    return 0;
}

int sample_y_stream_vec(sample_y_stream *ys, int32_t *dst, size_t total,
                        size_t batch_cap)
{
    uint8_t signs[SAMPLE_Y_SIGN_BYTES + SAMPLE_Y_SIGN_PAD];
    const size_t sign_bytes = (total + 7u) / 8u;
    size_t coefcnt = 0;
    size_t batches = 0;
    int32_t x[GAUSS_BATCH];
    uint8_t yv[GAUSS_BATCH];
    uint64_t thr[GAUSS_BATCH];
    gauss_pool pool;
    int exhausted;

    if (total > (size_t)KVEC * (size_t)N)
        return 1;

    if (sample_y_stream_ensure(ys, sign_bytes) != 0) {
        shuttle_zeroize(dst, total * sizeof(int32_t));
        return -1;
    }
    memcpy(signs, ys->buf + ys->pos, sign_bytes);
    memset(signs + sign_bytes, 0, sizeof(signs) - sign_bytes);
    PROF_USE(PU_SIGNS, sign_bytes);
    ys->pos += sign_bytes;
    ys->avail -= sign_bytes;

    if (sample_y_stream_ensure(ys, SAMPLE_Y_POOL_BYTES) != 0) {
        shuttle_zeroize(signs, sizeof(signs));
        shuttle_zeroize(dst, total * sizeof(int32_t));
        return -1;
    }
    gauss_pool_load(&pool, ys->buf + ys->pos);
    ys->pos += SAMPLE_Y_POOL_BYTES;
    ys->avail -= SAMPLE_Y_POOL_BYTES;

    while (coefcnt < total && batches < batch_cap) {
        const uint8_t *batch;
        int consumed;

        if (sample_y_stream_ensure(ys, SAMPLE_Y_BATCH_BYTES) != 0) {
            shuttle_zeroize(signs, sizeof(signs));
            shuttle_zeroize(x, sizeof(x));
            shuttle_zeroize(yv, sizeof(yv));
            shuttle_zeroize(thr, sizeof(thr));
            shuttle_zeroize(&pool, sizeof(pool));
            shuttle_zeroize(dst, total * sizeof(int32_t));
            return -1;
        }
        batch = ys->buf + ys->pos;

        {
            PROF_START(tb);
            sampler_sigma2(x, batch, &pool);
            PROF_STOP(PT_G_BASESAMP, tb);
            PROF_USE(PU_SIGMA_S, SAMPLE_Y_CDT_RAND_BYTES);
        }

        memcpy(yv, batch + SAMPLE_Y_CDT_RAND_BYTES, SAMPLE_Y_Y_RAND_BYTES);
        PROF_USE(PU_Y, SAMPLE_Y_Y_RAND_BYTES);

        {
            PROF_START(te);
            sampler_thresh63_batch(thr, x, yv);
            PROF_STOP(PT_G_APPROXEXP, te);
        }

        {
            PROF_START(tf);
            consumed = gauss_finalize_batch(
                dst, &coefcnt, total, x, yv, thr,
                batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES,
                signs, &pool);
            PROF_USE(PU_GTAIL,
                     (size_t)consumed * (size_t)SAMPLE_Y_TAIL_FRESH_BYTES);
            (void)consumed;
            PROF_STOP(PT_G_FINAL, tf);
        }

        ys->pos += SAMPLE_Y_BATCH_BYTES;
        ys->avail -= SAMPLE_Y_BATCH_BYTES;
        batches++;
    }

    exhausted = (int)((pool.exhausted != 0u) | (coefcnt < total));
    shuttle_zeroize(signs, sizeof(signs));
    shuttle_zeroize(x, sizeof(x));
    shuttle_zeroize(yv, sizeof(yv));
    shuttle_zeroize(thr, sizeof(thr));
    shuttle_zeroize(&pool, sizeof(pool));
    return exhausted;
}

int sample_y(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES])
{
    sample_y_stream ys;
    int exhausted;

    _Static_assert(sizeof(poly) == 4 * N, "poly flat layout");

#ifdef MEASURE_JK
    shuttle_jk_begin();
#endif
    sample_y_stream_init(&ys, seedY);
    exhausted = sample_y_stream_vec(&ys, y[0].coeffs, (size_t)KVEC * N,
                                    SAMPLE_Y_BATCH_CAP);
#ifdef MEASURE_JK
    shuttle_jk_end();
#endif
    shuttle_zeroize(&ys, sizeof(ys));
    return exhausted;
}
