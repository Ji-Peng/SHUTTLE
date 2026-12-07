/*
 * fips202x8.h -- 8-way (AVX-512) SHAKE128/SHAKE256 for SHUTTLE SHA3_MODE.
 *
 * Vendored from an AVX-512 reference (fips202x8.c / keccakf1600x8.c);
 * self-contained inside SHUTTLE/.  The namespace macro
 * FIPS202X8_NAMESPACE is bound to the SHUTTLE per-set/per-backend
 * SHUTTLE_NAMESPACE (config.h) so all sets co-link.  Compiled ONLY under
 * SHA3_MODE; the default NGCC_MODE avx512 build never links it.
 *
 * 8-way Keccak (XOF_LANES_AVX512 for SHA3): packs one 64-bit lane per
 * __m512i qword.  Derived from the XKCP 8-way Keccak-f[1600] path.  The
 * scalar KeccakF_RoundConstants table (ref/fips202.c) is reused by
 * keccakf1600x8.c.
 */
#ifndef SHUTTLE_FIPS202X8_H
#define SHUTTLE_FIPS202X8_H

#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>

#include "config.h" /* SHUTTLE_NAMESPACE (per set x backend) */

#ifndef SHUTTLE_NAMESPACE
#    define SHUTTLE_NAMESPACE(s) s
#endif
#define FIPS202X8_NAMESPACE(s) SHUTTLE_NAMESPACE(fips202x8_##s)

typedef struct {
    __m512i s[25];
} keccakx8_state;

#define shake128x8_absorb_once FIPS202X8_NAMESPACE(shake128x8_absorb_once)
void shake128x8_absorb_once(keccakx8_state *state, const uint8_t *in0,
                            const uint8_t *in1, const uint8_t *in2,
                            const uint8_t *in3, const uint8_t *in4,
                            const uint8_t *in5, const uint8_t *in6,
                            const uint8_t *in7, size_t inlen);

#define shake128x8_squeezeblocks \
    FIPS202X8_NAMESPACE(shake128x8_squeezeblocks)
void shake128x8_squeezeblocks(uint8_t *out0, uint8_t *out1, uint8_t *out2,
                              uint8_t *out3, uint8_t *out4, uint8_t *out5,
                              uint8_t *out6, uint8_t *out7, size_t nblocks,
                              keccakx8_state *state);

#define shake256x8_absorb_once FIPS202X8_NAMESPACE(shake256x8_absorb_once)
void shake256x8_absorb_once(keccakx8_state *state, const uint8_t *in0,
                            const uint8_t *in1, const uint8_t *in2,
                            const uint8_t *in3, const uint8_t *in4,
                            const uint8_t *in5, const uint8_t *in6,
                            const uint8_t *in7, size_t inlen);

#define shake256x8_squeezeblocks \
    FIPS202X8_NAMESPACE(shake256x8_squeezeblocks)
void shake256x8_squeezeblocks(uint8_t *out0, uint8_t *out1, uint8_t *out2,
                              uint8_t *out3, uint8_t *out4, uint8_t *out5,
                              uint8_t *out6, uint8_t *out7, size_t nblocks,
                              keccakx8_state *state);

#define shake128x8_squeezeblock_contig \
    FIPS202X8_NAMESPACE(shake128x8_squeezeblock_contig)
void shake128x8_squeezeblock_contig(uint8_t *dst, keccakx8_state *state);

#define shake128x8_squeezeblocks_contig \
    FIPS202X8_NAMESPACE(shake128x8_squeezeblocks_contig)
void shake128x8_squeezeblocks_contig(uint8_t *dst, size_t nblocks,
                                     keccakx8_state *state);

#define shake256x8_squeezeblock_contig \
    FIPS202X8_NAMESPACE(shake256x8_squeezeblock_contig)
void shake256x8_squeezeblock_contig(uint8_t *dst, keccakx8_state *state);

#define shake256x8_squeezeblocks_contig \
    FIPS202X8_NAMESPACE(shake256x8_squeezeblocks_contig)
void shake256x8_squeezeblocks_contig(uint8_t *dst, size_t nblocks,
                                     keccakx8_state *state);

#define shake128x8 FIPS202X8_NAMESPACE(shake128x8)
void shake128x8(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                uint8_t *out4, uint8_t *out5, uint8_t *out6, uint8_t *out7,
                size_t outlen, const uint8_t *in0, const uint8_t *in1,
                const uint8_t *in2, const uint8_t *in3, const uint8_t *in4,
                const uint8_t *in5, const uint8_t *in6, const uint8_t *in7,
                size_t inlen);

#define shake256x8 FIPS202X8_NAMESPACE(shake256x8)
void shake256x8(uint8_t *out0, uint8_t *out1, uint8_t *out2, uint8_t *out3,
                uint8_t *out4, uint8_t *out5, uint8_t *out6, uint8_t *out7,
                size_t outlen, const uint8_t *in0, const uint8_t *in1,
                const uint8_t *in2, const uint8_t *in3, const uint8_t *in4,
                const uint8_t *in5, const uint8_t *in6, const uint8_t *in7,
                size_t inlen);

/* Fused 8-way SHAKE256 for four HashCh leaves (lanes 0..3, digest length
 * ch_diglen) and four IRS coin streams (lanes 4..7, irs_lane_bytes each).
 * Preconditions (enforced at runtime via abort()):
 *   ch_diglen <= SHAKE256_RATE, ch_chunk >= SHAKE256_RATE - 2,
 *   (seed_y_len % 8) == 0, and 3 + seed_y_len < SHAKE256_RATE. */
#define shake256_hash_ch_and_irs_x8 \
    FIPS202X8_NAMESPACE(shake256_hash_ch_and_irs_x8)
void shake256_hash_ch_and_irs_x8(uint8_t *const ch_dig[4],
                                 size_t ch_diglen, uint8_t ch_leaf_tag,
                                 const uint8_t *ch_in, size_t ch_chunk,
                                 uint8_t *irs_coins, size_t irs_lane_bytes,
                                 uint8_t irs_tag, const uint8_t *seed_y,
                                 size_t seed_y_len);

#include "fips202.h"

#define shake128x8_squeezeblock_strided_and_1x \
    FIPS202X8_NAMESPACE(shake128x8_squeezeblock_strided_and_1x)
void shake128x8_squeezeblock_strided_and_1x(uint8_t *dst, size_t stride,
                                            keccakx8_state *state8,
                                            uint64_t state1[25],
                                            uint64_t tmp1[25]);

#define expand_a_and_prehash FIPS202X8_NAMESPACE(expand_a_and_prehash)
void expand_a_and_prehash(uint16_t *abar, uint16_t *hbar,
                          const uint8_t *seedA, uint8_t *mu,
                          uint8_t *seedY0, keccak_state *ess_base_out,
                          const uint8_t *tr, const uint8_t *ctx,
                          size_t ctxlen, const uint8_t *m, size_t mlen,
                          const uint8_t *masterK, const uint8_t *rnd);

#if defined(__AVX512VL__)
#    define KeccakF1600_StatePermute2x \
        FIPS202_NAMESPACE(KeccakF1600_StatePermute2x)
void KeccakF1600_StatePermute2x(uint64_t s0[25], uint64_t s1[25]);
#endif

#endif /* SHUTTLE_FIPS202X8_H */
