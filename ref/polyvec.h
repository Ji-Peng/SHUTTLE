/*
 * polyvec.h -- vector-level XOF-driven sampling surface for SHUTTLE.
 *
 * Owns the deterministic seed expanders and matrix/vector samplers sitting
 * between the unified XOF layer and KeyGen/Sign/Verify:
 *
 *     expand_seeds          (DS 0x00, xof256, single one-shot)
 *     expand_signing_seeds  (DS 0x01, xof256, single one-shot)
 *     expand_a              (DS 0x02, xof128, 16 lanes; A direct in NTT)
 *     expand_s              (DS 0x03, xof256, 16 lanes; BaseSampler+fold)
 *     sample_c              (DS 0x07, xof256, single ctx; Fisher-Yates)
 *     sample_y              (DS 0x08, xof128 at 128 / xof256 at 256,512)
 *
 * ===================================================================== *
 *  THE NGCC DRBG NO-RATE-CURSOR RULE (binding)                          *
 * ===================================================================== *
 * Under NGCC_MODE the SM3 Hash_DRBG behind xof256_squeeze has no sub-call
 * rate cursor: every squeeze produces bytes from V and then advances V by
 * one step, regardless of requested length.  Consequently every XOF sub-
 * stream is opened with one xof_init and advanced purely by fixed-size
 * xof_squeeze calls off that persisted context, with the per-call squeeze
 * size pinned identically across ref/avx2/avx512:
 *   - ExpandA : UNIFORM_DRAW bytes per lane squeeze
 *   - ExpandS : GAUSS_BLOCK_S (392) bytes per lane squeeze
 *   - SampleC : SAMPLEC_DRAW bytes per squeeze
 *   - SampleY : SAMPLE_Y_LANE_UNIT_BYTES (168 B in SHA3-128, 136 B in
 * SHA3-256/512, 128 B in NGCC) per lane squeeze, assembled into lane-major
 * units across SAMPLE_Y_LANES sub-streams (8 in SHA3, 16 in NGCC).
 */
#ifndef SHUTTLE_POLYVEC_H
#define SHUTTLE_POLYVEC_H

#include <stddef.h>
#include <stdint.h>

#include "params.h"
#include "poly.h"
#include "sampler.h"
#include "xof.h"

#ifndef RNDBYTES
#    define RNDBYTES (LAMBDA / 8)
#endif

/* ===================================================================== *
 *  Deterministic seed expanders (single-context one-shot, xof256)       *
 * ===================================================================== */
#define EXPAND_SEEDS_BYTES (6 * LAMBDA / 8) /* 96 / 192 / 384 */
_Static_assert(EXPAND_SEEDS_BYTES == SEEDBYTES + 2 * CHALLENGESEEDBYTES,
               "EXPAND_SEEDS_BYTES must match seedA || seedsk || masterK");
void expand_seeds(uint8_t T[EXPAND_SEEDS_BYTES],
                  const uint8_t xi[SECRETSEEDBYTES], uint32_t kappa);

void expand_signing_seeds(uint8_t seedY[SECRETSEEDBYTES],
                          const uint8_t K[CHALLENGESEEDBYTES],
                          const uint8_t rnd[RNDBYTES],
                          const uint8_t mu[CHALLENGESEEDBYTES],
                          uint32_t kappa);

/* ===================================================================== *
 *  ExpandA (xof128, tag 0x02, 16 lanes; A_gen direct in NTT domain)     *
 *  Returns 0 on success, -1 on N-way XOF squeeze failure.               *
 * ===================================================================== */
int expand_a(poly16 agen[EM], poly16 hAgen[EM * ELL],
             const uint8_t seedA[SEEDBYTES]);

#define UNIFORM_LANE_COEFFS ((size_t)EM * N * (1u + ELL) / XOF_STREAMS)
#define UNIFORM_DRAW_RAW                                                \
    ((6u * UNIFORM_LANE_COEFFS * (size_t)BQ * (size_t)(1u << DQ_BITS) + \
      5u * (size_t)Q - 1u) /                                            \
     (5u * (size_t)Q))
#ifndef UNIFORM_DRAW
#    define UNIFORM_DRAW                                              \
        (((UNIFORM_DRAW_RAW + (size_t)XOF_SQUEEZE_GRANULARITY_BYTES - \
           1u) /                                                      \
          (size_t)XOF_SQUEEZE_GRANULARITY_BYTES) *                    \
         (size_t)XOF_SQUEEZE_GRANULARITY_BYTES)
#endif

/* ===================================================================== *
 *  ExpandS (xof256, tag 0x03, 16 lanes; BaseSampler + zero-fold + sign) *
 *  Returns 0 on success, -1 on N-way XOF squeeze failure.               *
 * ===================================================================== */
int expand_s(poly s1s2[ELL + EM],
             const uint8_t seedsk[CHALLENGESEEDBYTES]);

/* ===================================================================== *
 *  SampleC (xof256, tag 0x07, single ctx; partial Fisher-Yates)         *
 * ===================================================================== */
void sample_c(poly *c, const uint8_t seedC[CHALLENGESEEDBYTES]);

#define SAMPLEC_DRAW_RAW (((size_t)TAU * (size_t)BN * 5u + 3u) / 4u)
#ifndef SAMPLEC_DRAW
#    if defined(SHA3_MODE)
#        define SAMPLEC_DRAW ((size_t)SHAKE256_RATE)
#    else
#        define SAMPLEC_DRAW                                              \
            (((SAMPLEC_DRAW_RAW + (size_t)XOF_SQUEEZE_GRANULARITY_BYTES - \
               1u) /                                                      \
              (size_t)XOF_SQUEEZE_GRANULARITY_BYTES) *                    \
             (size_t)XOF_SQUEEZE_GRANULARITY_BYTES)
#    endif
#endif

/* ===================================================================== *
 *  SampleY (tag 0x08, xof128 at 128 / xof256 at 256,512; D_{Z,r=825})   *
 * ===================================================================== */
#if defined(SHA3_MODE) && SHUTTLE_MODE == 128
#    define SAMPLE_Y_SHAKE_RATE SHAKE128_RATE
#    define sample_y_xof_init xof128_init
#    define sample_y_xof_squeeze xof128_squeeze
#else
#    if defined(SHA3_MODE)
#        define SAMPLE_Y_SHAKE_RATE SHAKE256_RATE
#    endif
#    define sample_y_xof_init xof256_init
#    define sample_y_xof_squeeze xof256_squeeze
#endif
#if defined(SHA3_MODE)
_Static_assert(SAMPLE_Y_LANE_UNIT_BYTES == SAMPLE_Y_SHAKE_RATE,
               "SHA3 SampleY lane unit must equal one SHAKE rate block");
#endif
/* Largest single contiguous read from sample_y_stream (sign, pool, batch).
 */
#define SAMPLE_Y_MAX_REQ                                 \
    ((SAMPLE_Y_SIGN_BYTES > SAMPLE_Y_POOL_BYTES)         \
         ? ((SAMPLE_Y_SIGN_BYTES > SAMPLE_Y_BATCH_BYTES) \
                ? SAMPLE_Y_SIGN_BYTES                    \
                : SAMPLE_Y_BATCH_BYTES)                  \
         : ((SAMPLE_Y_POOL_BYTES > SAMPLE_Y_BATCH_BYTES) \
                ? SAMPLE_Y_POOL_BYTES                    \
                : SAMPLE_Y_BATCH_BYTES))
#if defined(USE_AVX512_XOF_NWAY) && defined(SHA3_MODE)
#    define SAMPLE_Y_BUF_UNITS 12u
#else
#    define SAMPLE_Y_BUF_UNITS 2u
#endif
#define SAMPLE_Y_STREAM_BUF                             \
    (SAMPLE_Y_BUF_UNITS * (size_t)SAMPLE_Y_UNIT_BYTES + \
     (size_t)SAMPLE_Y_MAX_REQ + 64u)

#if defined(USE_AVX512_XOF_NWAY)
#    if defined(SHA3_MODE)
#        define SAMPLE_Y_NWAY_U64S 200
#    else
#        define SAMPLE_Y_NWAY_U64S 336
#    endif
#elif defined(USE_AVX2_XOF_NWAY) || defined(USE_AVX2_SAMPLER)
#    define SAMPLE_Y_AVX2_STREAM 1
#    if defined(SHA3_MODE)
#        define SAMPLE_Y_NWAY_U64S 200
#    else
#        define SAMPLE_Y_NWAY_U64S 336
#    endif
#endif

typedef struct {
#if defined(USE_AVX512_XOF_NWAY)
    uint64_t nway_opaque[SAMPLE_Y_NWAY_U64S] __attribute__((aligned(64)));
#elif defined(SAMPLE_Y_AVX2_STREAM)
    uint64_t nway_opaque[SAMPLE_Y_NWAY_U64S] __attribute__((aligned(32)));
    unsigned next_lane;
#else
    xof_ctx lanes[SAMPLE_Y_LANES];
    unsigned next_lane;
#endif
    size_t pos;   /* offset of first unread byte in buf */
    size_t avail; /* unread bytes starting at buf + pos */
    int err;      /* sticky nonzero error if an N-way XOF squeeze failed */
#if defined(USE_AVX512_XOF_NWAY)
    size_t hwm; /* high-water mark of bytes written into buf */
#endif
    uint8_t buf[SAMPLE_Y_STREAM_BUF];
} sample_y_stream;

/* sample_y_stream_ensure returns 0 on success, -1 on XOF squeeze error.
 * sample_y_stream_vec and sample_y return 0 on success, 1 on
 * pool/batch-cap exhaustion (restartable), and -1 on XOF squeeze failure
 * (must abort). */
void sample_y_stream_init(sample_y_stream *ys,
                          const uint8_t seedY[SECRETSEEDBYTES]);
int sample_y_stream_ensure(sample_y_stream *ys, size_t need);
int sample_y_stream_vec(sample_y_stream *ys, int32_t *dst, size_t total,
                        size_t batch_cap);
int sample_y(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES]);

/* ===================================================================== *
 *  gauss_stream -- persistent per-lane XOF buffer for ExpandS           *
 * ===================================================================== */
#define GAUSS_BLOCK_S ((size_t)NOISE_MINIBATCH_RAND_BYTES)
#define GAUSS_STREAM_BLOCK GAUSS_BLOCK_S
typedef struct {
    xof_ctx ctx;
    uint8_t tag;
    const uint8_t *seed;
    uint16_t lane;
    size_t pos, avail;
    size_t fill_count;
    const uint8_t *bulk_ptr;
    size_t bulk_left;
    size_t ff_blocks;
    uint8_t buf[GAUSS_STREAM_BLOCK + GAUSS_BLOCK_S];
} gauss_stream;

#if SHUTTLE_MODE == 128
#    define BULK_K_EXPAND_S 6
#elif SHUTTLE_MODE == 256
#    define BULK_K_EXPAND_S 9
#elif SHUTTLE_MODE == 512
#    define BULK_K_EXPAND_S 17
#endif

static inline size_t gauss_bulk_k(uint8_t tag)
{
    (void)tag;
    return (size_t)BULK_K_EXPAND_S;
}

static inline size_t gauss_block_bytes(uint8_t tag, size_t fill_index)
{
    (void)tag;
    (void)fill_index;
    return (size_t)GAUSS_BLOCK_S;
}

void gauss_stream_init(gauss_stream *gs, uint8_t tag, const uint8_t *seed,
                       unsigned lane);
void gs_ensure(gauss_stream *gs, size_t need);

#endif /* SHUTTLE_POLYVEC_H */
