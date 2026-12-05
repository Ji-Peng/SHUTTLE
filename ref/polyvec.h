/*
 * polyvec.h -- vector-level XOF-driven sampling surface for SHUTTLE.
 *
 * This header owns the deterministic seed expanders and the 16-lane
 * matrix/vector samplers that sit between the unified XOF layer and
 * the top-level KeyGen/Sign orchestration:
 *
 *     expand_seeds          (DS 0x00, xof256, single one-shot)
 *     expand_signing_seeds  (DS 0x01, xof256, single one-shot)
 *     expand_a              (DS 0x02, xof128, 16 lanes; A direct in NTT)
 *     expand_s              (DS 0x03, xof256, 16 lanes; BaseSampler+fold)
 *     sample_c              (DS 0x07, xof256, single ctx; Fisher-Yates)
 *     sample_y              (DS 0x08, xof256, 16 lanes; wide Gaussian r)
 *
 * It pins the exact per-attempt PRNG byte schedule, the 16-lane stream
 * partition, the OUTPUT-indexed sign stream, the candidate-indexed fold
 * stream, the cursor-advance
 * determinism rule, and the batch-orchestration plumbing
 * (gauss_stream) so that ref == avx2 == avx512 is byte-exact within each
 * MODE.  It is the KAT-fragile heart of the scheme.
 *
 * ===================================================================== *
 *  THE NGCC DRBG NO-RATE-CURSOR RULE (binding) -- read this.         *
 * ===================================================================== *
 * Under NGCC_MODE the SM3 Hash-DRBG behind xof256_squeeze has NO sub-call
 * rate cursor: every squeeze is a FRESH `SM3_DRNG_Generate` that produces
 * bytes from the current internal state V and then advances V by exactly
 * ONE step, regardless of how many bytes were requested.  Two consecutive
 * xof256_squeeze calls therefore DO NOT concatenate like SHAKE's
 * rate-buffered squeeze: the first byte of the second squeeze restarts
 * from a fresh generate, not from where the first left off.  (Verified
 * empirically: a 64-byte squeeze's prefix equals a 32-byte squeeze, but
 * its tail differs from a following 32-byte squeeze.)
 *
 * CONSEQUENCE: each logical stream is opened with ONE xof_init and then
 * advanced purely by repeated FIXED-SIZE xof_squeeze calls off the SAME
 * persisted ctx.  Under NGCC each squeeze is one Generate that advances V
 * by exactly one step (independent of length), so a chain of fixed-size
 * squeezes is a proper per-lane DRBG stream; under SHA3 the squeezes are
 * the rate-buffered continuation of one stream.  Because the per-squeeze
 * block size is byte-determining under NGCC, it is PINNED identically
 * across ref/avx2/avx512 (the gauss_block_bytes / UNIFORM_DRAW /
 * SAMPLEC_DRAW units, all multiples of XOF_SQUEEZE_GRANULARITY_BYTES). The
 * two MODEs are two DISTINCT KAT sets; within each MODE, ref/avx2/avx512
 * must be byte-exact.
 *
 * The absorbed nonce layout for the 16-lane / single-ctx producers is thus
 *
 *     tag || seed || IntegerToBytes(stream_idx, 2)
 *
 * (no refill counter -- the persisted-ctx chain supplies every block); the
 * single-context one-shots (ExpandSeeds/ExpandSigningSeeds) need no stream
 * index because their output length is fixed and small.  SampleC is
 * single-stream, so it uses stream_idx = 0.
 */
#ifndef SHUTTLE_POLYVEC_H
#define SHUTTLE_POLYVEC_H

#include <stddef.h>
#include <stdint.h>

#include "params.h"
#include "poly.h"
#include "sampler.h"
#include "xof.h"

/* RNDBYTES: the per-signature randomness length fed to ExpandSigningSeeds.
 * For deterministic/KAT signing this is a fixed value owned by Sign;
 * this header only fixes the byte LENGTH (= SEEDBYTES, the Dilithium rnd
 * width).  lambda bits suffice: rnd is only ever hashed together with the
 * 2*lambda-bit secret K, so a guess of rnd alone cannot be checked against
 * public data.
 */
#ifndef RNDBYTES
#    define RNDBYTES SEEDBYTES
#endif

/* ===================================================================== *
 *  Deterministic seed expanders (single-context one-shot, xof256)       *
 * ===================================================================== */

/* T (len = 5*LAMBDA/8) = ExpandSeeds(0x00 || xi || IntToBytes(EM,2) ||
 *                                    IntToBytes(kappa,4)).
 * Slice T into seedA(SEEDBYTES) | seedsk(CHALLENGESEEDBYTES) |
 * masterSeed K(CHALLENGESEEDBYTES).  KeyGen passes kappa>=1. */
#define EXPAND_SEEDS_BYTES (5 * LAMBDA / 8) /* 80 / 160 / 320 */
void expand_seeds(uint8_t T[EXPAND_SEEDS_BYTES],
                  const uint8_t xi[SECRETSEEDBYTES], uint32_t kappa);

/* seedY (len = SECRETSEEDBYTES) = ExpandSigningSeeds(0x01 || K || rnd ||
 * mu || IntToBytes(kappa,4)). K = masterSeed (CHALLENGESEEDBYTES), rnd
 * (RNDBYTES), mu (CHALLENGESEEDBYTES).  Sign passes the CURRENT kappa
 * (first iter 0). */
void expand_signing_seeds(uint8_t seedY[SECRETSEEDBYTES],
                          const uint8_t K[CHALLENGESEEDBYTES],
                          const uint8_t rnd[RNDBYTES],
                          const uint8_t mu[CHALLENGESEEDBYTES],
                          uint32_t kappa);

/* ===================================================================== *
 *  ExpandA (xof128, tag 0x02, 16 lanes; A_gen direct in NTT domain)     *
 * ===================================================================== */
/* agen : coeff-domain, EM polys, every coeff in [0,q).
 * hAgen: NTT-domain, EM*ELL polys, every coeff in [0,q).  hAgen is written
 * in canonical (ref ascending-index == bit-reversed) NTT order; the
 * scalar ref needs no nttunpack (the AVX forks import via
 * poly_ntt_import).
 */
void expand_a(poly16 agen[EM], poly16 hAgen[EM * ELL],
              const uint8_t seedA[SEEDBYTES]);

/* Per-lane squeeze block size for ExpandA (single source of truth across
 * ref/avx2/avx512; derived and verified by tools/gen_draw_sizes.py).
 * Exact mean lane byte need is UNIFORM_LANE_COEFFS * BQ * 2^DQ_BITS / Q;
 * we take 1.2x (6/5) of that mean and round up to
 * XOF_SQUEEZE_GRANULARITY_BYTES:
 *   NGCC (gran=128): 512 / 768 / 1408 bytes (modes 128 / 256 / 512)
 *   SHA3 (gran=168): 504 / 672 / 1512 bytes (modes 128 / 256 / 512)
 * Guarded by #ifndef so unit tests can override to force continuation
 * shortfalls. */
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
 * ===================================================================== */
/* s1s2: ONE contiguous poly[ELL+EM]; the caller aliases
 *   poly *s = s1s2;  poly *e = s1s2 + ELL;
 * |s|<=L_sigma1, |e|<=L_sigma2.  Coefficient domain (signed int32). */
void expand_s(poly s1s2[ELL + EM],
              const uint8_t seedsk[CHALLENGESEEDBYTES]);

/* ===================================================================== *
 *  SampleC (xof256, tag 0x07, single ctx; partial Fisher-Yates)         *
 * ===================================================================== */
/* Binary challenge c in {0,1}^n, Hamming weight TAU, all set bits +1. */
void sample_c(poly *c, const uint8_t seedC[CHALLENGESEEDBYTES]);

/* Per-squeeze block size for SampleC (single source of truth across
 * ref/avx2/avx512; derived and verified by tools/gen_draw_sizes.py).
 *
 * NGCC: ceil(1.25 * TAU * BN) rounded up to the squeeze granularity, 128 /
 * 256 / 384 bytes (modes 128 / 256 / 512).  Each squeeze is one SM3
 * Generate, so the size is byte-determining.
 *
 * SHA3: one SHAKE256 block (136 bytes).  The SHAKE squeeze is one
 * continuous stream, so the draw size never changes the bytes, only how
 * many permutations are computed ahead of the Fisher-Yates loop; one block
 * per draw computes no block that the loop does not read.
 *
 * Guarded by #ifndef so unit tests can override to force continuation
 * shortfalls. */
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
 *  SampleY / SampleDGauss (xof256, tag 0x08, 16 lanes; D_{Z,r=825})     *
 * ===================================================================== */
/* y: KVEC (= 1+ELL+EM) polys, flattened across 16 lanes; each coeff is a
 * wide discrete-Gaussian sample (scheme/coefficient domain, signed int32).
 * Returns 1 when a lane's pool ran out (sampler.h pool format; the caller
 * restarts the signing attempt), else 0.  The return value depends only on
 * the attempt's own randomness. */
int sample_y(poly y[KVEC], const uint8_t seedY[SECRETSEEDBYTES]);

/* ===================================================================== *
 *  gauss_stream -- persistent per-lane XOF buffer for the wide sampler   *
 *                                                                       *
 *  The scalar reference services one lane at a time (the degenerate      *
 *  LANES=1 fold of the fixed 16-stream flow).  gauss_stream wraps the    *
 *  SINGLE-INIT-THEN-SQUEEZE discipline: gauss_stream_init opens the lane *
 *  ctx ONCE (nonce = tag||seed||LE16(lane), no refill); gs_fill draws    *
 *  the next gauss_block_bytes block in a single xof256 squeeze off that  *
 *  persisted ctx; gs_ensure advances the chain (one more squeeze) when   *
 *  the cursor would run past `avail`.  The whole mini-batch tail is      *
 *  requested at once so the cursor advances identically across backends.
 */
/* The wide-sampler lane chunk is KVEC*n/16 coeffs; its OUTPUT-indexed sign
 * stream is therefore (KVEC*n/16 + 7)/8 bytes (+ AVX512 LE64 read pad). */
#define SIGN_BYTES_PER_CHUNK (((KVEC * N / XOF_STREAMS) + 7) / 8)

/* ---- Per-squeeze block sizes ------------------------------------------
 * Each gauss_stream block is one xof256 squeeze (under NGCC one SM3
 * Hash_DRBG Generate) off the persisted per-lane ctx; the sizes are pinned
 * identically across ref/avx2/avx512.
 *
 *   SampleY (tag 0x08): the FIRST block holds the OUTPUT-indexed sign
 * stream (SIGN_BYTES_PER_CHUNK bytes), the lane's pool
 * (SAMPLE_Y_POOL_BYTES) and SAMPLE_Y_FIRST_BATCHES mini-batches of
 * SAMPLE_Y_BATCH_BYTES; every later block holds one mini-batch.
 * SAMPLE_Y_FIRST_BATCHES minimizes the expected number of SM3 compressions
 * per lane (a Generate of L bytes costs ceil(L/32) + 2): it suffices with
 * probability 0.76 / 0.95 / 0.99, and a lane needs fewer batches with
 * probability 0 / 0 / 0.015 (tools/certify_pool.py, log in
 * tools/log/pool_certify.txt).
 *
 *   ExpandS (tag 0x03): one noise mini-batch, NOISE_MINIBATCH_RAND_BYTES.
 *
 * gauss_block_bytes(tag, fill_index) picks the tag- and fill-indexed size.
 * The buffer holds the first block, or a later block plus the leftover of
 * the previous one (less than one unit). */
#if SHUTTLE_MODE == 128
#    define SAMPLE_Y_FIRST_BATCHES 4
#elif SHUTTLE_MODE == 256
#    define SAMPLE_Y_FIRST_BATCHES 7
#elif SHUTTLE_MODE == 512
#    define SAMPLE_Y_FIRST_BATCHES 14
#endif
#define GAUSS_BLOCK_Y                                     \
    ((size_t)SIGN_BYTES_PER_CHUNK + SAMPLE_Y_POOL_BYTES + \
     (size_t)SAMPLE_Y_FIRST_BATCHES * SAMPLE_Y_BATCH_BYTES)
#define GAUSS_BLOCK_S ((size_t)NOISE_MINIBATCH_RAND_BYTES)
#define GAUSS_STREAM_BLOCK \
    (GAUSS_BLOCK_Y > GAUSS_BLOCK_S ? GAUSS_BLOCK_Y : GAUSS_BLOCK_S)
typedef struct {
    xof_ctx ctx;         /* persisted per-lane xof256 state            */
    uint8_t tag;         /* domain-separation tag (DS_SAMPLE_Y)        */
    const uint8_t *seed; /* lane seed (seed_y or seedsk)              */
    uint16_t lane;       /* logical stream index 0..15                 */
    size_t pos, avail;   /* cursor into buf                            */
    size_t fill_count;   /* number of XOF blocks already produced      */
    /* AVX N-way bulk source (ref leaves these 0 -> gs_fill always XOF).
     * When the AVX forks pre-fill K blocks N-at-a-time, gs_fill draws each
     * block from `bulk_ptr` (bulk_left counts the remaining pre-filled
     * blocks) instead of squeezing; once exhausted it falls back to a
     * scalar squeeze off ctx (already advanced to V_K -- copied out of the
     * N-way ctx under NGCC, or re-derived by ff_blocks fast-forward under
     * SHA3). */
    const uint8_t *bulk_ptr; /* next pre-filled block, or NULL          */
    size_t bulk_left;        /* pre-filled blocks remaining             */
    size_t ff_blocks;        /* SHA3 fallback: blocks to fast-forward    */
    uint8_t buf[GAUSS_STREAM_BLOCK +
                GAUSS_BLOCK_S]; /* one block + memmoved leftover */
} gauss_stream;

/* Cost-optimal N-way bulk preset K (blocks pre-filled per lane by the AVX
 * forks before per-lane scalar consume).  Measured empirically (320k J
 * samples/cell via the MEASURE_JK hook) and pinned to K* = the smallest K
 * with per-lane overflow P(J>K) <= 1/16 -- the zero-crossing of the cost
 * model E[cost](K) = K + 16*sum_{j>K}(j-K)P(J=j) (one extra bulk block
 * costs one N-way squeeze and saves the ~1 of 16 lanes still active
 * there). The fallback path is mandatory anyway (a fixed K can be exceeded
 * by an unlucky seed) -- K only trades bulk-waste against fallback-cost,
 * it is NEVER a correctness constant (KAT is identical for any K).
 * Reproduced (and CI-checkable via --check) by tools/gen_bulk_k.sh; per
 * (sampler,mode), 320k samples/cell, with the measured per-lane overflow
 * P(J>K*): ExpandS  jmax 7 / 10 / 19,  K* = 6 / 9 / 17,  P(J>K*)
 * 2e-4/0.0077/0.0029; SampleY (first block = SAMPLE_Y_FIRST_BATCHES
 * batches, then one batch per block) jmax 2 / 2 / 2,  K* = 2 / 1 / 1,
 * P(J>K*) 0 / 0.051 / 0.013 */
#if SHUTTLE_MODE == 128
#    define BULK_K_EXPAND_S 6
#    define BULK_K_SAMPLE_Y 2
#elif SHUTTLE_MODE == 256
#    define BULK_K_EXPAND_S 9
#    define BULK_K_SAMPLE_Y 1
#elif SHUTTLE_MODE == 512
#    define BULK_K_EXPAND_S 17
#    define BULK_K_SAMPLE_Y 1
#endif
static inline size_t gauss_bulk_k(uint8_t tag)
{
    return (tag == DS_SAMPLE_Y) ? (size_t)BULK_K_SAMPLE_Y
                                : (size_t)BULK_K_EXPAND_S;
}

/* Tag- and fill-indexed per-squeeze block size.  SampleY uses the first
 * sign/pool/candidate block once, then one-batch refill blocks; ExpandS
 * remains fixed at one 392-byte block per fill. */
static inline size_t gauss_block_bytes(uint8_t tag, size_t fill_index)
{
    if (tag == DS_SAMPLE_Y)
        return (fill_index == 0) ? (size_t)GAUSS_BLOCK_Y
                                 : (size_t)SAMPLE_Y_BATCH_BYTES;
    return (size_t)GAUSS_BLOCK_S;
}

void gauss_stream_init(gauss_stream *gs, uint8_t tag, const uint8_t *seed,
                       unsigned lane);
/* Ensure at least `need` contiguous bytes are available at
 * gs->buf+gs->pos; memmoves the leftover to the front and draws a fresh
 * one-shot block. */
void gs_ensure(gauss_stream *gs, size_t need);
/* Produce a flat run of `count` wide-Gaussian samples into dst[0..count).
 * The OUTPUT-indexed sign stream covers exactly these `count` outputs and
 * the lane's pool follow it in the first block; the wide mini-batches then
 * fill them.  `count` is the lane chunk width KVEC*n/16.  Returns the
 * lane's pool-exhaustion flag (secret until SampleY returns). */
int gauss_stream_chunk(gauss_stream *gs, int32_t *dst, size_t count);

#endif /* SHUTTLE_POLYVEC_H */
