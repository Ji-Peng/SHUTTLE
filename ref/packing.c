/*
 * packing.c -- byte primitives + scheme (de)serialization for SHUTTLE.
 * Pure C99 scalar; the KAT oracle for the wire format.
 *
 * See packing.h for the full API + bit/byte-order contract.  Everything
 * here is constant-time in the sense that matters: the byte SCHEDULE
 * (which byte/shift is touched at each step) depends only on loop indices,
 * never on the coefficient values.  The range checks at decode time use
 * the branchless ct_range_reject accumulator and branch only ONCE at the
 * end of each fixed-length loop.  No hardware divide on any path: the
 * /alpha_b is a power-of-two shift, and the decode "mod" is a range
 * compare, never an idiv.
 */
#include "packing.h"

#include <stdint.h>
#include <string.h>

#include "params.h"
#include "poly.h"
#include "rans.h"
#include "zeroize.h"

/* ceil(q / alpha_b): the legal value range [0, CEIL_Q_ALPHA_B) of a packed
 * pk field b1 = b/alpha_b.  Reproducible closed form of (q, alpha_b):
 * 7681 / 30721 / 14849.  NOTE 2^d_b can EXCEED this (8192>7681,
 * 32768>30721, 16384>14849), so a malformed pk can carry an over-range b1
 * -> pk_decode must range-check it. */
#define CEIL_Q_ALPHA_B (((Q) + (ALPHA_B)-1) / (ALPHA_B))

/* alpha_b is a power of two for all sets; the /alpha_b on encode and the
 * *alpha_b on decode are both shifts by LOG2_ALPHA_B. */
_Static_assert((ALPHA_B & (ALPHA_B - 1)) == 0,
               "alpha_b must be a power of two for the shift rescale");
#define LOG2_ALPHA_B ((ALPHA_B) == 2 ? 1 : 2)

/* ====================================================================== *
 *  Byte primitives                                                       *
 * ======================================================================
 */

int integer_to_bytes(uint8_t *out, uint64_t x, unsigned len)
{
    unsigned i;
    /* Bottom check: x must fit in `len` bytes.  For len >= 8 every uint64
     * fits, so only the small-len case can overflow (1<<(8*len) would
     * itself overflow for len==8). */
    if (len < 8 && x >= ((uint64_t)1 << (8 * len)))
        return -1;
    for (i = 0; i < len; ++i)
        out[i] = (uint8_t)((x >> (8 * i)) & 0xFF);
    return 0;
}

uint64_t bytes_to_integer(const uint8_t *in, unsigned len)
{
    uint64_t x = 0;
    unsigned i;
    for (i = 0; i < len; ++i)
        x |= (uint64_t)in[i] << (8 * i);
    return x;
}

/* poly_to_bytes / bytes_to_poly: the LSB-first d-bit packer.  For every
 * SHUTTLE field N*d is a multiple of 8 (asserted in params.h) and N is a
 * multiple of 8, so the coefficients split into groups of 8 that occupy
 * exactly d bytes each.  For d <= 16 a group is assembled in two 64-bit
 * words (bits [0,64) and [64,8d)); coefficient j of a group sits at bit
 * p = j*d.  The byte schedule depends only on (j, d), never on the
 * coefficient values.  (Shift counts are reduced mod 64 only so that the
 * branches not taken for a given p stay well-defined.)  The hot widths are
 * dispatched with a constant d so the group code compiles to straight-line
 * shifts; other widths (and
 * d > 16) use the generic bit accumulator. */
#define PACK_GROUP_STEP(j, D)                            \
    do {                                                 \
        const unsigned p_ = (unsigned)(j) * (D);         \
        uint64_t v_ = (uint64_t)((uint32_t)c[j] & mask); \
        if (p_ < 64u) {                                  \
            lo |= v_ << p_;                              \
            if (p_ + (D) > 64u)                          \
                hi |= v_ >> ((64u - p_) & 63u);          \
        } else {                                         \
            hi |= v_ << ((p_ - 64u) & 63u);              \
        }                                                \
    } while (0)

static inline void pack_group8(uint8_t *out, const int32_t *c, unsigned d)
{
    const uint32_t mask = ((uint32_t)1u << d) - 1u;
    uint64_t lo = 0, hi = 0;
    unsigned j;

    PACK_GROUP_STEP(0, d);
    PACK_GROUP_STEP(1, d);
    PACK_GROUP_STEP(2, d);
    PACK_GROUP_STEP(3, d);
    PACK_GROUP_STEP(4, d);
    PACK_GROUP_STEP(5, d);
    PACK_GROUP_STEP(6, d);
    PACK_GROUP_STEP(7, d);
    for (j = 0; j < d && j < 8u; j++)
        out[j] = (uint8_t)(lo >> (8u * j));
    for (j = 8; j < d; j++)
        out[j] = (uint8_t)(hi >> (8u * (j - 8u)));
}

#define UNPACK_GROUP_STEP(j, D)                  \
    do {                                         \
        const unsigned p_ = (unsigned)(j) * (D); \
        uint64_t v_;                             \
        if (p_ < 64u) {                          \
            v_ = lo >> p_;                       \
            if (p_ + (D) > 64u)                  \
                v_ |= hi << ((64u - p_) & 63u);  \
        } else {                                 \
            v_ = hi >> ((p_ - 64u) & 63u);       \
        }                                        \
        c[j] = (int32_t)((uint32_t)v_ & mask);   \
    } while (0)

static inline void unpack_group8(int32_t *c, const uint8_t *in, unsigned d)
{
    const uint32_t mask = ((uint32_t)1u << d) - 1u;
    uint64_t lo = 0, hi = 0;
    unsigned j;

    for (j = 0; j < d && j < 8u; j++)
        lo |= (uint64_t)in[j] << (8u * j);
    for (j = 8; j < d; j++)
        hi |= (uint64_t)in[j] << (8u * (j - 8u));
    UNPACK_GROUP_STEP(0, d);
    UNPACK_GROUP_STEP(1, d);
    UNPACK_GROUP_STEP(2, d);
    UNPACK_GROUP_STEP(3, d);
    UNPACK_GROUP_STEP(4, d);
    UNPACK_GROUP_STEP(5, d);
    UNPACK_GROUP_STEP(6, d);
    UNPACK_GROUP_STEP(7, d);
}

_Static_assert(N % 8 == 0, "groups of 8 coefficients");

#define PACK_GROUPS_IF(D)                                          \
    if (d == (D)) {                                                \
        for (i = 0; i < N; i += 8u)                                \
            pack_group8(out + (i / 8u) * (D), &w->coeffs[i], (D)); \
        return;                                                    \
    }
#define UNPACK_GROUPS_IF(D)                                         \
    if (d == (D)) {                                                 \
        for (i = 0; i < N; i += 8u)                                 \
            unpack_group8(&w->coeffs[i], in + (i / 8u) * (D), (D)); \
        return;                                                     \
    }

void poly_to_bytes(uint8_t *out, const poly *w, unsigned d)
{
    const uint32_t mask =
        (d >= 32) ? 0xFFFFFFFFu : (((uint32_t)1u << d) - 1u);
    uint32_t acc = 0;     /* LSB-first bit accumulator        */
    unsigned accbits = 0; /* valid bits currently in acc      */
    unsigned outpos = 0;
    unsigned i;

    PACK_GROUPS_IF(1u)
    PACK_GROUPS_IF(DH_BITS)
    PACK_GROUPS_IF(DB_BITS)
    if (d >= 1u && d <= 16u) {
        for (i = 0; i < N; i += 8u)
            pack_group8(out + (i / 8u) * d, &w->coeffs[i], d);
        return;
    }
    for (i = 0; i < N; ++i) {
        acc |= ((uint32_t)w->coeffs[i] & mask) << accbits;
        accbits += d;
        /* Emit whole bytes while available.  Schedule is index-driven. */
        while (accbits >= 8) {
            out[outpos++] = (uint8_t)(acc & 0xFF);
            acc >>= 8;
            accbits -= 8;
        }
    }
    /* Flush a final partial byte zero-padded (no-op when N*d % 8 == 0). */
    if (accbits > 0)
        out[outpos++] = (uint8_t)(acc & 0xFF);
}

void bytes_to_poly(poly *w, const uint8_t *in, unsigned d)
{
    const uint32_t mask =
        (d >= 32) ? 0xFFFFFFFFu : (((uint32_t)1u << d) - 1u);
    uint32_t acc = 0;
    unsigned accbits = 0;
    unsigned inpos = 0;
    unsigned i;

    UNPACK_GROUPS_IF(1u)
    UNPACK_GROUPS_IF(DH_BITS)
    UNPACK_GROUPS_IF(DB_BITS)
    if (d >= 1u && d <= 16u) {
        for (i = 0; i < N; i += 8u)
            unpack_group8(&w->coeffs[i], in + (i / 8u) * d, d);
        return;
    }
    for (i = 0; i < N; ++i) {
        while (accbits < d) {
            acc |= (uint32_t)in[inpos++] << accbits;
            accbits += 8;
        }
        w->coeffs[i] = (int32_t)(acc & mask);
        acc >>= d;
        accbits -= d;
    }
}

/* ====================================================================== *
 *  ct_range_reject                                                       *
 * ======================================================================
 */

uint32_t ct_range_reject(int32_t v, int32_t lo, int32_t hi)
{
    /* (v < lo) | (v > hi), as a 0/1 accumulator.  Branchless: the two
     * comparisons lower to set-on-condition, not a control-flow branch. */
    uint32_t below = (uint32_t)(v < lo);
    uint32_t above = (uint32_t)(v > hi);
    return below | above;
}

/* ====================================================================== *
 *  Public key                                                            *
 * ======================================================================
 */

void pack_pk(uint8_t pk[CRYPTO_PUBLICKEYBYTES],
             const uint8_t seedA[SEEDBYTES], const poly b[EM])
{
    unsigned i, k;
    poly b1;
    memcpy(pk, seedA, SEEDBYTES);
    for (i = 0; i < (unsigned)EM; ++i) {
        /* b1 = b / alpha_b (exact: every coeff is a multiple of alpha_b
         * after RoundB).  Public data -> a plain shift is fine. */
        for (k = 0; k < N; ++k)
            b1.coeffs[k] = b[i].coeffs[k] >> LOG2_ALPHA_B;
        poly_to_bytes(pk + SEEDBYTES + (size_t)i * POLYPK_PACKEDBYTES, &b1,
                      DB_BITS);
    }
}

int unpack_pk(uint8_t seedA[SEEDBYTES], poly b[EM],
              const uint8_t pk[CRYPTO_PUBLICKEYBYTES])
{
    unsigned i, k;
    uint32_t fail = 0;
    memcpy(seedA, pk, SEEDBYTES);
    for (i = 0; i < (unsigned)EM; ++i) {
        poly b1;
        bytes_to_poly(&b1, pk + SEEDBYTES + (size_t)i * POLYPK_PACKEDBYTES,
                      DB_BITS);
        for (k = 0; k < N; ++k) {
            /* RANGE-CHECK: b1 must be < ceil(q/alpha_b) (2^d_b over-covers
             * it).  Accumulate the reject decision; branch once at the
             * end.
             */
            fail |= ct_range_reject(b1.coeffs[k], 0, CEIL_Q_ALPHA_B - 1);
            /* Rescale *alpha_b; lands in [0,q) for a legal b1. */
            b[i].coeffs[k] = b1.coeffs[k] << LOG2_ALPHA_B;
        }
    }
    return fail ? -1 : 0;
}

/* ====================================================================== *
 *  Secret key                                                            *
 * ======================================================================
 */

void pack_sk(uint8_t sk[CRYPTO_SECRETKEYBYTES],
             const uint8_t seedA[SEEDBYTES], const poly b[EM],
             const uint8_t masterSeed[CHALLENGESEEDBYTES],
             const uint8_t tr[CHALLENGESEEDBYTES], const poly s[ELL],
             const poly ep[EM])
{
    unsigned i, k;
    size_t cur = 0;
    poly tmp;

    /* (1) seedA */
    memcpy(sk + cur, seedA, SEEDBYTES);
    cur += SEEDBYTES;

    /* (2) PolyToBytes(b/alpha_b, d_b) over EM polys (== pk body). */
    for (i = 0; i < (unsigned)EM; ++i) {
        for (k = 0; k < N; ++k)
            tmp.coeffs[k] = b[i].coeffs[k] >> LOG2_ALPHA_B;
        poly_to_bytes(sk + cur, &tmp, DB_BITS);
        cur += POLYPK_PACKEDBYTES;
    }

    /* (3) masterSeed (K) */
    memcpy(sk + cur, masterSeed, CHALLENGESEEDBYTES);
    cur += CHALLENGESEEDBYTES;

    /* (4) tr */
    memcpy(sk + cur, tr, CHALLENGESEEDBYTES);
    cur += CHALLENGESEEDBYTES;

    /* (5) PolyToBytes(s + BS_ENC, d_s) over ELL polys (shift into
     * [0, 2 BS_ENC] subset [0, 2^d_s)). */
    for (i = 0; i < (unsigned)ELL; ++i) {
        for (k = 0; k < N; ++k)
            tmp.coeffs[k] = s[i].coeffs[k] + BS_ENC;
        poly_to_bytes(sk + cur, &tmp, DS_BITS);
        cur += POLYS_PACKEDBYTES;
    }

    /* (6) PolyToBytes(e' + BE_ENC, d_e) over EM polys. */
    for (i = 0; i < (unsigned)EM; ++i) {
        for (k = 0; k < N; ++k)
            tmp.coeffs[k] = ep[i].coeffs[k] + BE_ENC;
        poly_to_bytes(sk + cur, &tmp, DE_BITS);
        cur += POLYE_PACKEDBYTES;
    }

    /* The byte cursor is data-independent; it must land exactly at the
     * declared sk size (layout-drift guard). */
    _Static_assert(SEEDBYTES + (size_t)EM * POLYPK_PACKEDBYTES +
                           2 * CHALLENGESEEDBYTES +
                           (size_t)ELL * POLYS_PACKEDBYTES +
                           (size_t)EM * POLYE_PACKEDBYTES ==
                       CRYPTO_SECRETKEYBYTES,
                   "skEncode layout must sum to CRYPTO_SECRETKEYBYTES");
    (void)cur;
    shuttle_zeroize(&tmp, sizeof(tmp)); /* held shifted s / e' coeffs */
}

int unpack_sk(uint8_t seedA[SEEDBYTES], poly b[EM],
              uint8_t masterSeed[CHALLENGESEEDBYTES],
              uint8_t tr[CHALLENGESEEDBYTES], poly s[ELL], poly ep[EM],
              const uint8_t sk[CRYPTO_SECRETKEYBYTES])
{
    unsigned i, k;
    size_t cur = 0;
    uint32_t fail = 0;
    poly t; /* scratch for decoded secret fields, wiped on return */

    /* (1) seedA */
    memcpy(seedA, sk + cur, SEEDBYTES);
    cur += SEEDBYTES;

    /* (2) b/alpha_b -> rescale *alpha_b.  The sk is locally produced, so
     * this is the trusted path; we still rescale via the shift.  (A
     * malformed sk is a local-only fault; we do not range-check b here
     * since the same bytes also appear in the pk which pk_decode does
     * check.) */
    for (i = 0; i < (unsigned)EM; ++i) {
        poly b1;
        bytes_to_poly(&b1, sk + cur, DB_BITS);
        for (k = 0; k < N; ++k)
            b[i].coeffs[k] = b1.coeffs[k] << LOG2_ALPHA_B;
        cur += POLYPK_PACKEDBYTES;
    }

    /* (3) masterSeed (K) */
    memcpy(masterSeed, sk + cur, CHALLENGESEEDBYTES);
    cur += CHALLENGESEEDBYTES;

    /* (4) tr */
    memcpy(tr, sk + cur, CHALLENGESEEDBYTES);
    cur += CHALLENGESEEDBYTES;

    /* (5) s : unshift -BS_ENC, RANGE-CHECK into [-BS_ENC, BS_ENC]. */
    for (i = 0; i < (unsigned)ELL; ++i) {
        bytes_to_poly(&t, sk + cur, DS_BITS);
        for (k = 0; k < N; ++k) {
            int32_t v = t.coeffs[k] - BS_ENC;
            fail |= ct_range_reject(v, -(int32_t)BS_ENC, (int32_t)BS_ENC);
            s[i].coeffs[k] = v;
        }
        cur += POLYS_PACKEDBYTES;
    }

    /* (6) e' : unshift -BE_ENC, RANGE-CHECK into [-BE_ENC, BE_ENC]. */
    for (i = 0; i < (unsigned)EM; ++i) {
        bytes_to_poly(&t, sk + cur, DE_BITS);
        for (k = 0; k < N; ++k) {
            int32_t v = t.coeffs[k] - BE_ENC;
            fail |= ct_range_reject(v, -(int32_t)BE_ENC, (int32_t)BE_ENC);
            ep[i].coeffs[k] = v;
        }
        cur += POLYE_PACKEDBYTES;
    }

    (void)cur;
    shuttle_zeroize(&t, sizeof(t));
    return fail ? -1 : 0;
}

/* ====================================================================== *
 *  Commitment                                                            *
 * ======================================================================
 */

void pack_com(uint8_t out[ENCODECOM_BYTES], const poly *comY_h,
              const poly *comY_0)
{
    /* EncodeCom = PolyToBytes(comY_h, d_h) || PolyToBytes(comY_0, 1).
     * Preconditions (caller-guaranteed): comY_h[k] in [0,H_h),
     * comY_0[k] in {0,1}.  The 1-bit comY_0 packing is the degenerate
     * d=1 case of poly_to_bytes. */
    poly_to_bytes(out, comY_h, DH_BITS);
    poly_to_bytes(out + POLYWH_PACKEDBYTES, comY_0, 1);
}

int unpack_com(poly *comY_h, poly *comY_0,
               const uint8_t in[ENCODECOM_BYTES])
{
    unsigned k;
    uint32_t fail = 0;

    /* comY_h: decode d_h-bit fields, then RANGE-CHECK each into [0, H_h).
     * H_h = 30/120/58 is NOT a power of two and d_h=5/7/6 over-covers it,
     * so the gap [H_h, 2^d_h) is a non-empty per-coeff reject region.  We
     * range-CHECK then REJECT -- we do NOT reduce mod H_h (that would
     * break injectivity -> SUF-CMA). */
    bytes_to_poly(comY_h, in, DH_BITS);
    for (k = 0; k < N; ++k)
        fail |= ct_range_reject(comY_h->coeffs[k], 0, (int32_t)HH - 1);

    /* comY_0: a 1-bit field, so every decoded value is in {0,1} -- the
     * range check is structurally a no-op (kept for symmetry / clarity).
     */
    bytes_to_poly(comY_0, in + POLYWH_PACKEDBYTES, 1);
    for (k = 0; k < N; ++k)
        fail |= ct_range_reject(comY_0->coeffs[k], 0, 1);

    return fail ? -1 : 0;
}

/* ====================================================================== *
 *  Signature serialization (sigEncode / sigDecode)                       *
 * ====================================================================== *
 *
 *  Symbol counts (logical order Q0 ++ Qs ++ h, polynomial-major then
 *  coefficient-major): the z0 block is the FIRST poly of z1; the z_s block
 * is the next ELL polys; the hint is EM polys.  z1 has Z1LEN = 1 + ELL
 * polys.
 */
#define SIG_NQ0 ((size_t)N)       /* z0 quotients: 1 poly       */
#define SIG_NQS ((size_t)ELL * N) /* z_s quotients: ELL polys   */
#define SIG_NH ((size_t)EM * N)   /* hint: EM polys             */
#define SIG_NTOT (SIG_NQ0 + SIG_NQS + SIG_NH)

/* sig_split_z: the signed-arithmetic block-adaptive peel.
 *   head = z >> b  (arithmetic shift = floor(z / 2^b) for negative z too);
 *   low  = z & (2^b - 1)  (always in [0, 2^b));
 * reconstruction z = (head << b) | low = 2^b*head + low, NO modular
 * reduction (Description.tex:2602 for the reconstruction line and the
 * canonical-decoding condition 2 at Description.tex:2621). */
static inline void sig_split_z(int32_t z, int b, int32_t *head,
                               int32_t *low)
{
    *head = z >> b; /* arithmetic shift */
    *low = z & ((1 << b) - 1);
}

static inline int32_t sig_join_z(int32_t head, int32_t low, int b)
{
    /* = 2^b*head + low, no modular reduction.  Done in UNSIGNED
     * arithmetic: `head` is a signed quotient whose low slot is negative
     * (RANS_Q0_LO is -26/-17/-16, RANS_QS_LO is -15/-24), and C99 6.5.7
     * makes left-shifting a negative value undefined behaviour even though
     * every compiler we use emits an arithmetic shift.  The bit pattern
     * (hence the reconstructed coefficient) is identical to `(head << b) |
     * low`; verified exhaustively over the reachable (head, low, b)
     * ranges. */
    return (int32_t)(((uint32_t)head << b) | (uint32_t)low);
}

/* pack_sig_zlow / unpack_sig_zlow: the raw low-bit body R, LSB-first per
 * the PolyToBytes convention.  Each poly's N coeffs contribute b low
 * bits. A 64-bit accumulator handles b up to 7 with margin (b0=2, b_s<=7).
 */
static void pack_sig_zlow(uint8_t *out, const poly *z1i, int b)
{
    const uint32_t mask = (1u << b) - 1u;
    uint64_t acc = 0;
    int accbits = 0;
    size_t outpos = 0;
    for (int k = 0; k < N; k++) {
        int32_t head, low;
        sig_split_z(z1i->coeffs[k], b, &head, &low);
        acc |= (uint64_t)((uint32_t)low & mask) << accbits;
        accbits += b;
        while (accbits >= 8) {
            out[outpos++] = (uint8_t)acc;
            acc >>= 8;
            accbits -= 8;
        }
    }
    if (accbits > 0)
        out[outpos] = (uint8_t)acc;
}

/* Reconstruct z1i->coeffs from the already-decoded heads (in z1i) + the b
 * low bits.  The head was placed in z1i by the rANS decode; this
 * multiplies it back in.  Low part is in [0,2^b) by construction (an
 * unsigned b-bit field), so NO modular reduction is needed (decode
 * condition 2). */
static void unpack_sig_zlow(poly *z1i, const uint8_t *in, int b)
{
    const uint32_t mask = (1u << b) - 1u;
    uint64_t acc = 0;
    int accbits = 0;
    size_t inpos = 0;
    for (int k = 0; k < N; k++) {
        while (accbits < b) {
            acc |= (uint64_t)in[inpos++] << accbits;
            accbits += 8;
        }
        int32_t low = (int32_t)((uint32_t)acc & mask);
        acc >>= b;
        accbits -= b;
        z1i->coeffs[k] = sig_join_z(z1i->coeffs[k], low, b);
    }
}

static void sig_clear_outputs(poly z1[Z1LEN], poly h[EM])
{
    memset(z1, 0, (size_t)Z1LEN * sizeof z1[0]);
    memset(h, 0, (size_t)EM * sizeof h[0]);
}

/* ---- RAW path (validation; un-rANS'd) ---- */
void pack_sig_raw(uint8_t *sig, const uint8_t seedC[CHALLENGESEEDBYTES],
                  const poly z1[Z1LEN], const poly h[EM])
{
    uint8_t *p = sig;
    int i, k;
    memcpy(p, seedC, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;
    /* z1: 2 bytes/coeff, little-endian signed int16 (centered coeffs fit).
     */
    for (i = 0; i < Z1LEN; i++) {
        for (k = 0; k < N; k++) {
            int16_t v = (int16_t)z1[i].coeffs[k];
            p[2 * k] = (uint8_t)((uint16_t)v & 0xff);
            p[2 * k + 1] = (uint8_t)(((uint16_t)v >> 8) & 0xff);
        }
        p += SIG_RAW_Z1_PACKEDBYTES;
    }
    /* hint: d_h-bit fields (in [0,H_h) by construction). */
    for (i = 0; i < EM; i++) {
        poly_to_bytes(p, &h[i], DH_BITS);
        p += SIG_RAW_H_PACKEDBYTES;
    }
}

int unpack_sig_raw(uint8_t seedC[CHALLENGESEEDBYTES], poly z1[Z1LEN],
                   poly h[EM], const uint8_t *sig)
{
    const uint8_t *p = sig;
    int i, k;
    uint32_t fail = 0;
    memcpy(seedC, p, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;
    for (i = 0; i < Z1LEN; i++) {
        for (k = 0; k < N; k++) {
            uint16_t u =
                (uint16_t)p[2 * k] | ((uint16_t)p[2 * k + 1] << 8);
            z1[i].coeffs[k] = (int32_t)(int16_t)u;
        }
        p += SIG_RAW_Z1_PACKEDBYTES;
    }
    /* hint: decode d_h-bit fields, RANGE-CHECK each into [0,H_h)
     * (never reduce mod H_h -- range-CHECK then reject). */
    for (i = 0; i < EM; i++) {
        bytes_to_poly(&h[i], p, DH_BITS);
        for (k = 0; k < N; k++)
            fail |= ct_range_reject(h[i].coeffs[k], 0, (int32_t)HH - 1);
        p += SIG_RAW_H_PACKEDBYTES;
    }
    if (fail) {
        sig_clear_outputs(z1, h);
        return -1;
    }
    return 0;
}

/* ---- Production path (rANS com + raw z-low) ---- */
/* Gather the merged symbol arrays from (z1, h): Q0 from z1[0], Qs from
 * z1[1..ELL], hint from h[0..EM-1]. */
static void sig_gather_symbols(const poly z1[Z1LEN], const poly h[EM],
                               int32_t *q0, int32_t *qs, int32_t *hh)
{
    int i, k;
    for (k = 0; k < N; k++) {
        int32_t head, low;
        sig_split_z(z1[0].coeffs[k], RANS_B0, &head, &low);
        q0[k] = head;
    }
    for (i = 0; i < ELL; i++)
        for (k = 0; k < N; k++) {
            int32_t head, low;
            sig_split_z(z1[i + 1].coeffs[k], RANS_BS, &head, &low);
            qs[(size_t)i * N + k] = head;
        }
    for (i = 0; i < EM; i++)
        for (k = 0; k < N; k++)
            hh[(size_t)i * N + k] = h[i].coeffs[k];
}

int pack_sig(uint8_t *sig, const uint8_t seedC[CHALLENGESEEDBYTES],
             const poly z1[Z1LEN], const poly h[EM])
{
    uint8_t *p = sig;
    int i;
    int32_t q0[SIG_NQ0], qs[SIG_NQS], hh[SIG_NH];

    /* (1) seedC verbatim prefix. */
    memcpy(p, seedC, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;

    /* (2) Self-delimiting rANS com region (fixed RANS_RESERVED_BYTES, no
     * 2-byte length prefix).  The encoder depends solely on the public
     * (z1, h) values; out-of-support or reserve overflow returns -2 so
     * Sign restarts with kappa advanced. */
    uint8_t *rp = p;

    sig_gather_symbols(z1, h, q0, qs, hh);
    size_t rlen;
    if (shuttle_rans_encode(rp, &rlen, RANS_RESERVED_BYTES, q0, qs, hh,
                            SIG_NQ0, SIG_NQS, SIG_NH) != 0)
        return -2;
    /* Zero the trailing padding [rlen, RANS_RESERVED_BYTES) so every byte
     * of the fixed container is uniquely pinned (no malleability). */
    memset(rp + rlen, 0, RANS_RESERVED_BYTES - rlen);
    p += RANS_RESERVED_BYTES;

    /* (3) Raw low-bit body R: z0 block (b0), then z_s block (b_s). */
    pack_sig_zlow(p, &z1[0], RANS_B0);
    p += RANS_Z0_LO_PACKEDBYTES;
    for (i = 0; i < ELL; i++) {
        pack_sig_zlow(p, &z1[i + 1], RANS_BS);
        p += (RANS_ZS_LO_PACKEDBYTES / ELL);
    }

    _Static_assert(SIG_PACKED_BYTES == CRYPTO_BYTES,
                   "compact signature length must equal CRYPTO_BYTES");
    _Static_assert((N * RANS_B0) % 8 == 0,
                   "z0 low-bit body must have no spare padding bits");
    _Static_assert((N * RANS_BS) % 8 == 0,
                   "z_s low-bit body must have no spare padding bits");
    _Static_assert(RANS_ZS_LO_PACKEDBYTES % ELL == 0,
                   "z_s low-bit body must split evenly across ELL polys");
    return 0;
}

int unpack_sig(uint8_t seedC[CHALLENGESEEDBYTES], poly z1[Z1LEN],
               poly h[EM], const uint8_t *sig)
{
    const uint8_t *p = sig;
    int i;
    int32_t q0[SIG_NQ0], qs[SIG_NQS], hh[SIG_NH];
    uint8_t recom[RANS_RESERVED_BYTES];
    uint32_t fail = 0;

    /* (1) seedC verbatim. */
    memcpy(seedC, p, CHALLENGESEEDBYTES);
    p += CHALLENGESEEDBYTES;

    /* (2) Self-delimiting canonical rANS decode over the fixed
     * RANS_RESERVED_BYTES container (no 2-byte length prefix).
     *
     * Canonicity argument (required for strong unforgeability):
     * Each signature has fixed byte length SIG_PACKED_BYTES partitioned
     * into (seedC, rp[0..RANS_RESERVED_BYTES), R_low).
     *   - seedC is verbatim.
     *   - R_low has exact byte widths N*RANS_B0/8 and ELL*N*RANS_BS/8
     *     with zero spare padding bits (asserted in pack_sig), so each
     *     z1 low-bit block is in 1-to-1 correspondence with its bytes.
     *   - For the fixed symbol count SIG_NQ0 + SIG_NQS + SIG_NH,
     *     shuttle_rans_decode checks initial states in [RANS_L,
     * 256*RANS_L), decodes exactly that many symbols stopping at byte
     * cursor `consumed <= RANS_RESERVED_BYTES`, checks terminal states ==
     *     RANS_L, and verifies every padding byte rp[consumed..RESERVED)
     *     is 0x00.  Because each rANS decode step is the exact inverse of
     *     enc_put on [RANS_L, 256*RANS_L), `consumed` is uniquely pinned
     *     even if the final encoded byte of com is 0x00.
     *   - Step (5) re-encodes the recovered (z1, h) and requires
     *     relen == consumed and memcmp(recom, rp, consumed) == 0.
     * Combined with the zero-padding check on [consumed, RESERVED),
     * unpack_sig accepts `sig` ONLY if `sig` is byte-for-byte identical
     * to pack_sig(seedC, z1, h); hence unpack_sig is injective on all
     * accepted signatures. */
    const uint8_t *rp = p;
    size_t consumed = 0;
    if (shuttle_rans_decode(q0, qs, hh, SIG_NQ0, SIG_NQS, SIG_NH, rp,
                            RANS_RESERVED_BYTES, &consumed) != 0) {
        sig_clear_outputs(z1, h);
        return -1;
    }
    p += RANS_RESERVED_BYTES;

    /* (3) Place decoded heads into z1, hint into h.  Per-block support is
     * guaranteed by the decode table (decoded quotient lands in
     * [LO, LO+N)); we additionally range-check the hint into [0, H_h)
     * (check then reject, NEVER reduce mod H_h). */
    for (int k = 0; k < N; k++)
        z1[0].coeffs[k] = q0[k];
    for (i = 0; i < ELL; i++)
        for (int k = 0; k < N; k++)
            z1[i + 1].coeffs[k] = qs[(size_t)i * N + k];
    for (i = 0; i < EM; i++)
        for (int k = 0; k < N; k++) {
            int32_t v = hh[(size_t)i * N + k];
            fail |= ct_range_reject(v, 0, (int32_t)HH - 1);
            h[i].coeffs[k] = v;
        }
    if (fail) {
        sig_clear_outputs(z1, h);
        return -1;
    }

    /* (4) Raw low-bit body R: reconstruct z = 2^b*head + low. */
    unpack_sig_zlow(&z1[0], p, RANS_B0);
    p += RANS_Z0_LO_PACKEDBYTES;
    for (i = 0; i < ELL; i++) {
        unpack_sig_zlow(&z1[i + 1], p, RANS_BS);
        p += (RANS_ZS_LO_PACKEDBYTES / ELL);
    }

    /* (5) Byte-for-byte re-encode injectivity check: re-encode (z1, h)
     * and verify exact match with rp[0..consumed) (padding bytes
     * [consumed, RANS_RESERVED_BYTES) were already verified zero in
     * shuttle_rans_decode, and any mismatch here rejects). */
    {
        int32_t r0[SIG_NQ0], rs[SIG_NQS], rh[SIG_NH];
        size_t relen;
        sig_gather_symbols(z1, h, r0, rs, rh);
        if (shuttle_rans_encode(recom, &relen, RANS_RESERVED_BYTES, r0, rs,
                                rh, SIG_NQ0, SIG_NQS, SIG_NH) != 0 ||
            relen != consumed || memcmp(recom, rp, consumed) != 0) {
            sig_clear_outputs(z1, h);
            return -1;
        }
    }
    return 0;
}
