/*
 * sampler.c -- 96-bit reverse-CDT (RCDT) discrete-Gaussian base sampler
 *              (AVX2 FORK).
 *
 * =========================================================================
 *  What this is
 * =========================================================================
 * This is the AVX2 fork of ref/sampler.c.  It is BYTE-EXACT to the scalar
 * reference: the public `cdt_scan96` writes the IDENTICAL `batch` int32
 * magnitudes the scalar oracle writes for the same grouped PRNG buffer, so
 * `make check-kat` reproduces the EXACT ref NGCC/SHA3 hashes.  Only the
 * INSTRUCTION SELECTION inside the RCDT scan changes (an 8-way SIMD borrow
 * chain instead of a per-sample scalar loop); the consumed bytes, the
 * table, the borrow-fold arithmetic and the output values are all
 * unchanged.
 *
 * The scalar body below (`cdt_scan96_scalar`, `sampler_sigma2`,
 * `noise_magnitude_batch`, `gauss_finalize`) is copied VERBATIM from
 * ref/sampler.c (the KAT oracle).  Under -DUSE_AVX2_SAMPLER the public
 * entry point `cdt_scan96` dispatches the 16-sample-aligned bulk through
 * the AVX2 kernel `cdt_scan96_avx2` and finishes any `batch % 16`
 * remainder with the scalar loop (in practice GAUSS_BATCH == NOISE_BATCH
 * == 32, an exact 2x 16-sample tiling, so the scalar tail never runs for
 * the production mini-batches -- it exists only for
 * completeness/robustness).  When USE_AVX2_SAMPLER is NOT defined the file
 * is bit-for-bit the scalar ref.
 *
 * =========================================================================
 *  The AVX2 SIMD scan (cdt_scan96_avx2) -- why it is byte-exact
 * =========================================================================
 * The scan replaced is the per-sample scalar loop in cdt_scan96_scalar.
 * For each sample s the scalar code reads three 32-bit limbs at the
 * grouped byte offsets group*96 + lane*4 + {0,32,64} (group = s>>3, lane =
 * s&7) and counts z = #{ i : v <_u Z[i] } via the borrow-FOLD chain
 * b0=[v0<Z0], b1=[v1<Z1+b0], b2=[v2<Z2+b1].
 *
 * In the grouped layout the 8 lanes of one group hold their v0 limbs in
 * the contiguous 32 bytes at group*96+0, their v1 limbs at group*96+32 and
 * their v2 limbs at group*96+64.  So a single _mm256_loadu_si256 at
 * group*96+{0,32, 64} loads the 8 lanes' v0/v1/v2 in lane order 0..7 --
 * the SIMD lane l is exactly scalar sample group*8+l.  The kernel
 * processes TWO groups per call (stream a = group 2k, stream b = group
 * 2k+1 => 16 samples), running the two independent 8-lane borrow chains in
 * parallel to hide the per-entry latency.
 *
 * AVX2 has no unsigned 32-bit compare, so we flip to the signed domain
 * with K = CDT96_FLIP = 0x80000000 (x^K == x + 2^31 mod 2^32,
 * order-preserving): a <_u b  <=>  (a^K) <_s (b^K). To fold the incoming
 * borrow on a PRE-FLIPPED threshold we use the flip-commute lemma  (Z+b)^K
 * == (Z^K)+b (mod 2^32)  [both = Z+b+2^31], so the table is XOR-K'd once
 * (Zf below, on the stack per dispatch since cdt_scan96 takes an arbitrary
 * public table), v is XOR-K'd once on load, and the borrow folds into Zf
 * by _mm256_sub_epi32(Zf, b_vec) where b_vec is the {0,-1} vpcmpgtd mask.
 * This is byte-for-byte the validated kernel exercised by the
 * basesampler demo's avx2_count8 (4e6-case fuzz: 0 mismatches vs the
 * scalar eq|lt reference).
 * Under INV-NOMAX (mid/high limb != 0xFFFFFFFF) the threshold-side add
 * never wraps, so the fold is bit-exact to the textbook 96-bit compare and
 * hence to the scalar oracle (the table invariant).  The accumulate is
 * _mm256_sub_epi32(z, b_vec) (+= the {0,1} borrow), identical to the
 * scalar `z += b`.
 *
 * =========================================================================
 *  Constant-time
 * =========================================================================
 * The SIMD scan is data-oblivious by construction, exactly like the
 * scalar:
 *   - The outer loop count is batch/16 (public) and the inner loop count
 * is the PUBLIC table length `entries`; no early-out on v or z.
 *   - The body is pure SIMD arithmetic (vpxor / vpcmpgtd / vpsubd) on
 * whole registers -- no branch, no v-indexed memory access (the only loads
 * are the contiguous grouped rand buffer at a PUBLIC sequential offset and
 * the broadcast of the PUBLIC table limb), no v-dependent shift count, no
 *     gather/scatter, no division/modulo, no float.
 *   - The per-dispatch table flip writes a public table to a public stack
 *     buffer; INV-NOMAX is a public-table property checked offline.
 * The AVX2 path therefore has the SAME (data-independent) timing profile
 * as the scalar oracle; the only data-dependent timing that escapes is the
 * caller's BLISS/zero-fold accept COUNT (a public masking-sampler
 * property, whitelisted by the constant-time policy), which lives in
 * polyvec.c, not here.
 *
 * NB the scalar fallback path keeps the `volatile z` gather-barrier from
 * the reference (see the long comment below) so that even the `batch % 16`
 * tail (when present) is not auto-vectorized into a secret-index gather.
 */
#include "sampler.h"

#include "approx_exp.h"
#include "rcdt_tables.h" /* SHUTTLE_RCDT_Z, SHUTTLE_RCDT_NOISE_* (static const) */
#include "zeroize.h"

#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
#    include <immintrin.h>
#    define SHUTTLE_SAMPLER_Y_AVX2 1
#endif

/*
 * ===================== CT GATHER HARDENING (gather defense) =============
 *
 * (Verbatim from ref/sampler.c.)  The scalar scan below is a
 * data-independent linear sweep over the PUBLIC RCDT table length and the
 * SEQUENTIAL PRNG byte buffer.  It is source-level constant-time, but some
 * compilers AUTO-VECTORIZE the per-sample LE32 limb reads into a SIMD
 * GATHER over the (public, sequential) offsets.  The machine-code CT
 * scanner cannot prove the index is public and conservatively FLAGS any
 * gather/scatter in a secret-handling object.  We force the scalar scan to
 * stay scalar by carrying the per-sample accumulator in a `volatile`
 * int32_t (C99 6.7.3: each `z += b` is a real side-effecting memory op the
 * optimizer may not remove, reorder, or pack across lanes), so no compiler
 * emits a gather/scatter for it.  The arithmetic is unchanged, so the
 * result is bit-exact (KAT-neutral).  On the AVX2 path the explicit
 * intrinsics below already pin the instruction selection, so the volatile
 * barrier matters only for the (normally unused) scalar tail.
 */

/*
 * cdt_scan96_scalar -- scalar borrow-FOLD RCDT scan over a public table.
 * Reads the grouped 12-byte-per-sample layout (group*96 + lane*4 +
 * {0,32,64}; group = s>>3, lane = s&7) and writes `batch` int32 magnitudes
 * to `out` in sample order.  This is the BYTE-EXACT oracle the AVX2 kernel
 * reproduces. Only used on the non-AVX2 fallback build (the AVX2 dispatch
 * inlines its own scalar tail for the normally-absent batch % 16
 * remainder).
 */
#if !(defined(USE_AVX2_SAMPLER) && defined(__AVX2__))
static void cdt_scan96_scalar(int32_t *out, const uint8_t *rand,
                              const uint32_t Z[][3], int entries,
                              int batch)
{
    int s;
    for (s = 0; s < batch; s++) {
        int group = s >> 3;
        int lane = s & 7;
        int base = group * 96 + lane * 4;
        uint32_t v0 = load_le32(rand + base + 0);
        uint32_t v1 = load_le32(rand + base + 32);
        uint32_t v2 = load_le32(rand + base + 64);
        volatile int32_t z = 0; /* gather barrier */
        int i;
        for (i = 0; i < entries; i++) {
            uint32_t b = ct_lt_u32(v0, Z[i][0]); /* b0 = [v0 <_u Z0]     */
            b = ct_lt_u32(v1, Z[i][1] + b);      /* b1 = [v1 <_u Z1+b0]  */
            b = ct_lt_u32(v2, Z[i][2] + b);      /* b2 = [v2 <_u Z2+b1]  */
            z = z + (int32_t)b;                  /* unconditional += b   */
        }
        out[s] = z;
    }
}
#endif /* !(USE_AVX2_SAMPLER && __AVX2__) */

#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
/*
 * cdt_scan96_avx2 -- the 16-sample (two 8-lane streams a/b) AVX2
 * borrow-fold scan over a PRE-FLIPPED table Zf (Zf[i][j] = Z[i][j] ^
 * CDT96_FLIP).
 *
 * `rand` points at the start of two consecutive 96-byte groups (192
 * bytes): stream a limbs: rand+{0,32,64}      (group g,   8 lanes ->
 * out[0..7]) stream b limbs: rand+{96,128,160}   (group g+1, 8 lanes ->
 * out[8..15]) Byte-identical to two scalar groups; bit-identical to the
 * scalar borrow chain under INV-NOMAX (see the file header and
 * demo_basesampler.c).
 */
/* The borrow-fold core on PRE-FLIPPED limbs (v ^ CDT96_FLIP) of two 8-lane
 * streams a/b; writes 16 counts. */
static inline void cdt_core96_avx2(int32_t *out, __m256i v0a, __m256i v1a,
                                   __m256i v2a, __m256i v0b, __m256i v1b,
                                   __m256i v2b, const uint32_t (*Zf)[3],
                                   int entries)
{
    __m256i za = _mm256_setzero_si256();
    __m256i zb = _mm256_setzero_si256();
    int i;
    for (i = 0; i < entries; i++) {
        __m256i Z0 = _mm256_set1_epi32((int)Zf[i][0]);
        __m256i Z1 = _mm256_set1_epi32((int)Zf[i][1]);
        __m256i Z2 = _mm256_set1_epi32((int)Zf[i][2]);
        /* b = -borrow (the {0,-1} vpcmpgtd mask); fold by sub on Zf */
        __m256i ba = _mm256_cmpgt_epi32(Z0, v0a); /* -b0 */
        __m256i bb = _mm256_cmpgt_epi32(Z0, v0b);
        ba =
            _mm256_cmpgt_epi32(_mm256_sub_epi32(Z1, ba), v1a); /* Zf1+b0 */
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(Z1, bb), v1b);
        ba =
            _mm256_cmpgt_epi32(_mm256_sub_epi32(Z2, ba), v2a); /* Zf2+b1 */
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(Z2, bb), v2b);
        za = _mm256_sub_epi32(za, ba); /* += b2 */
        zb = _mm256_sub_epi32(zb, bb);
    }
    _mm256_storeu_si256((__m256i *)(out + 0), za);
    _mm256_storeu_si256((__m256i *)(out + 8), zb);
}

static void cdt_scan96_avx2(int32_t *out, const uint8_t *rand,
                            const uint32_t (*Zf)[3], int entries)
{
    const __m256i kflip = _mm256_set1_epi32((int)CDT96_FLIP);
    /* flip v once on load (the SAME grouped bytes the scalar reads) */
    __m256i v0a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 0)), kflip);
    __m256i v1a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 32)), kflip);
    __m256i v2a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 64)), kflip);
    __m256i v0b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 96)), kflip);
    __m256i v1b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 128)), kflip);
    __m256i v2b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(rand + 160)), kflip);
    cdt_core96_avx2(out, v0a, v1a, v2a, v0b, v1b, v2b, Zf, entries);
}

/* Max RCDT table length across the suite (RCDT_Z = 36 rows). */
#    define CDT96_MAX_ENTRIES 36
#endif /* USE_AVX2_SAMPLER && __AVX2__ */

/*
 * cdt_scan96 -- public dispatch.  Under -DUSE_AVX2_SAMPLER the 16-sample
 * aligned bulk runs the AVX2 kernel (with a per-dispatch pre-flipped copy
 * of the public table), and any `batch % 16` remainder finishes on the
 * scalar loop -- byte-exact to the scalar oracle for every byte consumed.
 * Without the macro this is the verbatim scalar reference.
 */
void cdt_scan96(int32_t *out, const uint8_t *rand, const uint32_t Z[][3],
                int entries, int batch)
{
#if defined(USE_AVX2_SAMPLER) && defined(__AVX2__)
    uint32_t Zf[CDT96_MAX_ENTRIES][3];
    int bulk = batch & ~15; /* 16-sample-aligned bulk */
    int blk;
    int i;
    /* Pre-flip the public table once (Zf = Z ^ CDT96_FLIP per limb). */
    for (i = 0; i < entries; i++) {
        Zf[i][0] = Z[i][0] ^ CDT96_FLIP;
        Zf[i][1] = Z[i][1] ^ CDT96_FLIP;
        Zf[i][2] = Z[i][2] ^ CDT96_FLIP;
    }
    for (blk = 0; blk < bulk; blk += 16) {
        /* two 96-byte groups -> 16 samples; rand stride = 2*96 = 192. */
        cdt_scan96_avx2(out + blk, rand + (size_t)(blk >> 4) * 192,
                        (const uint32_t(*)[3])Zf, entries);
    }
    if (bulk < batch) {
        /* scalar tail for the (normally absent) batch % 16 remainder. */
        int s;
        for (s = bulk; s < batch; s++) {
            int group = s >> 3;
            int lane = s & 7;
            int base = group * 96 + lane * 4;
            uint32_t v0 = load_le32(rand + base + 0);
            uint32_t v1 = load_le32(rand + base + 32);
            uint32_t v2 = load_le32(rand + base + 64);
            volatile int32_t z = 0;
            for (i = 0; i < entries; i++) {
                uint32_t b = ct_lt_u32(v0, Z[i][0]);
                b = ct_lt_u32(v1, Z[i][1] + b);
                b = ct_lt_u32(v2, Z[i][2] + b);
                z = z + (int32_t)b;
            }
            out[s] = z;
        }
    }
#else
    cdt_scan96_scalar(out, rand, Z, entries, batch);
#endif
}

/* Keygen secret-noise magnitude scan (RCDT_NOISE_S / RCDT_NOISE_E),
 * NOISE_BATCH samples.  Returns RAW unsigned magnitudes; the caller
 * applies the sign and the 1/2 zero-fold rejection from the tail bytes. */
void noise_magnitude_batch(int32_t *m_out, const uint8_t *rand,
                           const uint32_t Z[][3], int entries)
{
    cdt_scan96(m_out, rand, Z, entries, NOISE_BATCH);
}

/* ===================================================================== *
 *  SampleY pool format (AVX2 prescan/resolve + scalar fallback)          *
 * ===================================================================== */
#if !defined(SHUTTLE_SAMPLER_Y_AVX2)
static int32_t cdt_count96(uint32_t v0, uint32_t v1, uint32_t v2,
                           const uint32_t Z[][3], int entries)
{
    volatile int32_t z = 0;
    int i;
    for (i = 0; i < entries; i++) {
        uint32_t b = ct_lt_u32(v0, Z[i][0]);
        b = ct_lt_u32(v1, Z[i][1] + b);
        b = ct_lt_u32(v2, Z[i][2] + b);
        z = z + (int32_t)b;
    }
    return z;
}
#else
static inline unsigned popcnt32_u32(uint32_t x)
{
#    if defined(__POPCNT__)
    return (unsigned)_mm_popcnt_u32(x);
#    else
    x = x - ((x >> 1) & 0x55555555u);
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    x = (x + (x >> 4)) & 0x0F0F0F0Fu;
    return (x * 0x01010101u) >> 24;
#    endif
}

/* Bit position of the k-th (1-based) set bit of x, 1 <= k <= popcnt(x),
 * computed by a 5-step branchless binary search over half-width popcounts.
 */
static inline unsigned ct_select_nth_bit_u32(uint32_t x, unsigned k)
{
    unsigned pos = 0;
    unsigned w;
    for (w = 16; w > 0; w >>= 1) {
        unsigned c = popcnt32_u32(x & ((1u << w) - 1u));
        unsigned up =
            ct_barrier_u32(0u - ((c - k) >> 31)); /* ct: no branch */
        pos += w & up;                            /* ct: no branch */
        k -= c & up;                              /* ct: no branch */
        x >>= w & up;                             /* ct: no branch */
    }
    return pos;
}

/* Inclusive prefix sum of eight small non-negative dword lanes. */
static inline __m256i prefix8_inclusive_epi32(__m256i a)
{
    __m256i lo_up;
    a = _mm256_add_epi32(a, _mm256_slli_si256(a, 4));
    a = _mm256_add_epi32(a, _mm256_slli_si256(a, 8));
    lo_up = _mm256_permute2x128_si256(a, a, 0x08);
    return _mm256_add_epi32(a, _mm256_shuffle_epi32(lo_up, 0xFF));
}

/* Pool word indices of 8 lanes with ambiguity mask amb (all-ones lanes)
 * over `words` pool entries: advances *cnt by the group's ambiguous count
 * and ORs overflowed ambiguous lanes into *exh. */
static inline __m256i pool_indices8_epi32(__m256i amb, __m256i *cnt,
                                          __m256i *exh, int words)
{
    const __m256i last = _mm256_set1_epi32(words - 1);
    __m256i a = _mm256_srli_epi32(amb, 31);
    __m256i incl = prefix8_inclusive_epi32(a);
    __m256i idx = _mm256_add_epi32(_mm256_sub_epi32(incl, a), *cnt);
    *exh = _mm256_or_si256(
        *exh, _mm256_and_si256(amb, _mm256_cmpgt_epi32(idx, last)));
    *cnt = _mm256_add_epi32(
        *cnt, _mm256_permutevar8x32_epi32(incl, _mm256_set1_epi32(7)));
    return idx;
}

static inline __m256i pool_blend_epi32(__m256i a, __m256i b,
                                       __m256i signmask)
{
    return _mm256_castps_si256(
        _mm256_blendv_ps(_mm256_castsi256_ps(a), _mm256_castsi256_ps(b),
                         _mm256_castsi256_ps(signmask)));
}

static inline __m256i pool_perm16_epi32(const __m256i p[2], __m256i idx)
{
    return pool_blend_epi32(_mm256_permutevar8x32_epi32(p[0], idx),
                            _mm256_permutevar8x32_epi32(p[1], idx),
                            _mm256_slli_epi32(idx, 28));
}

static inline __m256i pool_perm32_epi32(const __m256i p[4], __m256i idx)
{
    return pool_blend_epi32(pool_perm16_epi32(p, idx),
                            pool_perm16_epi32(p + 2, idx),
                            _mm256_slli_epi32(idx, 27));
}

static inline __m256i unpack8_2byte_epi32(const uint8_t *p)
{
    return _mm256_cvtepu16_epi32(_mm_loadu_si128((const __m128i *)p));
}

static inline __m256i unpack8_3byte_epi32(const uint8_t *p)
{
    const __m256i tsh = _mm256_setr_epi8(
        0, 1, 2, -1, 3, 4, 5, -1, 6, 7, 8, -1, 9, 10, 11, -1, 4, 5, 6, -1,
        7, 8, 9, -1, 10, 11, 12, -1, 13, 14, 15, -1);
    __m256i raw = _mm256_inserti128_si256(
        _mm256_castsi128_si256(_mm_loadu_si128((const __m128i *)p)),
        _mm_loadu_si128((const __m128i *)(p + 8)), 1);
    return _mm256_shuffle_epi8(raw, tsh);
}

/* Top 24 bits (Z[i][2] >> 8) of SHUTTLE_RCDT_Z[0..35] laid out in 5-step
 * binary-search order (pad = 32): rows 0..16 hold the 17 strictly
 * decreasing nonzero top24 values, and rows 17..35 all have top24 == 0
 * (asserted in tools/gen_rcdt.py).  Because every 24-bit entry and every
 * fresh word f lie in [0, 2^24), signed vpcmpgtd orders them directly as
 * unsigned without a sign-bit flip. */
#    define RCDT_Z_NONZERO_TOP 17
#    define RCDT_Z_TOP_PAD 32
static const uint32_t RCDT_Z_TOP_SO[48] __attribute__((aligned(32))) = {
    /* k = 0 (s = 16): row 15 repeated across all 8 lanes */
    0x00000014U, 0x00000014U, 0x00000014U, 0x00000014U, 0x00000014U,
    0x00000014U, 0x00000014U, 0x00000014U,
    /* k = 1 (s = 8): rows 7, 23 */
    0x00046EB3U, 0x00000000U, 0x00000000U, 0x00000000U, 0x00000000U,
    0x00000000U, 0x00000000U, 0x00000000U,
    /* k = 2 (s = 4): rows 3, 11, 19, 27 */
    0x003EC320U, 0x000013D3U, 0x00000000U, 0x00000000U, 0x00000000U,
    0x00000000U, 0x00000000U, 0x00000000U,
    /* k = 3 (s = 2): rows 1, 5, 9, 13, 17, 21, 25, 29 */
    0x0091D9D0U, 0x0013BAD6U, 0x0000B391U, 0x00000184U, 0x00000000U,
    0x00000000U, 0x00000000U, 0x00000000U,
    /* k = 4 lo (s = 1): rows 0, 2, 4, 6, 8, 10, 12, 14 */
    0x00C79994U, 0x0063548CU, 0x0024A7FBU, 0x0009C344U, 0x0001D7EDU,
    0x00003E71U, 0x000005BEU, 0x0000005DU,
    /* k = 4 hi (s = 1): rows 16, 18, 20, 22, 24, 26, 28, 30 */
    0x00000004U, 0x00000000U, 0x00000000U, 0x00000000U, 0x00000000U,
    0x00000000U, 0x00000000U, 0x00000000U};

/* Unzip two 4-qword YMM vectors (8 uint64_t values) into low and high
 * 32-bit dword lanes in ascending lane order 0..7. */
static inline void u64x8_unzip32_regs(__m256i va, __m256i vb, __m256i *lo,
                                      __m256i *hi)
{
    __m256 a = _mm256_castsi256_ps(va);
    __m256 b = _mm256_castsi256_ps(vb);
    *lo = _mm256_permute4x64_epi64(
        _mm256_castps_si256(_mm256_shuffle_ps(a, b, 0x88)), 0xD8);
    *hi = _mm256_permute4x64_epi64(
        _mm256_castps_si256(_mm256_shuffle_ps(a, b, 0xDD)), 0xD8);
}

static inline void u64x8_unzip32(const uint64_t *src, __m256i *lo,
                                 __m256i *hi)
{
    u64x8_unzip32_regs(_mm256_loadu_si256((const __m256i *)(src + 0)),
                       _mm256_loadu_si256((const __m256i *)(src + 4)), lo,
                       hi);
}

/* Precompute per-pool-word CDT tie corrections across all 16 pool words in
 * two 8-lane YMM passes (cb[k] over rows 0..16, ctc[k] over rows 17..35),
 * and pre-split the 32 x 48-bit Bernoulli pool words into 32-bit low and
 * 16-bit high dword arrays for vpermd lookup. */
static inline void gauss_pool_prepare_avx2(gauss_pool *p)
{
    const __m256i kflip = _mm256_set1_epi32((int)CDT96_FLIP);
    const __m256i mask16 = _mm256_set1_epi32(0xFFFF);
    const __m256i slo_a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(p->s_lo + 0)), kflip);
    const __m256i slo_b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(p->s_lo + 8)), kflip);
    const __m256i smid_a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(p->s_mid + 0)), kflip);
    const __m256i smid_b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(p->s_mid + 8)), kflip);
    const __m256i shi_a = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(p->s_hi + 0)), kflip);
    const __m256i shi_b = _mm256_xor_si256(
        _mm256_loadu_si256((const __m256i *)(p->s_hi + 8)), kflip);
    __m256i cba = _mm256_setzero_si256(), cbb = _mm256_setzero_si256();
    __m256i ctca = _mm256_setzero_si256(), ctcb = _mm256_setzero_si256();
    int i;

    for (i = 0; i < RCDT_Z_NONZERO_TOP; i++) {
        __m256i z0 =
            _mm256_set1_epi32((int)(SHUTTLE_RCDT_Z[i][0] ^ CDT96_FLIP));
        __m256i z1 =
            _mm256_set1_epi32((int)(SHUTTLE_RCDT_Z[i][1] ^ CDT96_FLIP));
        __m256i z2 = _mm256_set1_epi32(
            (int)((SHUTTLE_RCDT_Z[i][2] & 0xFFu) ^ CDT96_FLIP));
        __m256i bit_i = _mm256_set1_epi32((int)(1u << i));
        __m256i ba = _mm256_cmpgt_epi32(z0, slo_a);
        __m256i bb = _mm256_cmpgt_epi32(z0, slo_b);
        ba = _mm256_cmpgt_epi32(_mm256_sub_epi32(z1, ba), smid_a);
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(z1, bb), smid_b);
        ba = _mm256_cmpgt_epi32(_mm256_sub_epi32(z2, ba), shi_a);
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(z2, bb), shi_b);
        cba = _mm256_or_si256(cba, _mm256_and_si256(ba, bit_i));
        cbb = _mm256_or_si256(cbb, _mm256_and_si256(bb, bit_i));
    }
    for (i = RCDT_Z_NONZERO_TOP; i < RCDT_Z_ENTRIES; i++) {
        __m256i z0 =
            _mm256_set1_epi32((int)(SHUTTLE_RCDT_Z[i][0] ^ CDT96_FLIP));
        __m256i z1 =
            _mm256_set1_epi32((int)(SHUTTLE_RCDT_Z[i][1] ^ CDT96_FLIP));
        __m256i z2 = _mm256_set1_epi32(
            (int)((SHUTTLE_RCDT_Z[i][2] & 0xFFu) ^ CDT96_FLIP));
        __m256i ba = _mm256_cmpgt_epi32(z0, slo_a);
        __m256i bb = _mm256_cmpgt_epi32(z0, slo_b);
        ba = _mm256_cmpgt_epi32(_mm256_sub_epi32(z1, ba), smid_a);
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(z1, bb), smid_b);
        ba = _mm256_cmpgt_epi32(_mm256_sub_epi32(z2, ba), shi_a);
        bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(z2, bb), shi_b);
        ctca = _mm256_sub_epi32(ctca, ba);
        ctcb = _mm256_sub_epi32(ctcb, bb);
    }
    _mm256_storeu_si256((__m256i *)(p->cb + 0), cba);
    _mm256_storeu_si256((__m256i *)(p->cb + 8), cbb);
    _mm256_storeu_si256((__m256i *)(p->ctc + 0), ctca);
    _mm256_storeu_si256((__m256i *)(p->ctc + 8), ctcb);

    for (i = 0; i < SAMPLE_Y_POOL_T_WORDS / 8; i++) {
        __m256i lo, raw_hi;
        u64x8_unzip32(p->t + 8 * i, &lo, &raw_hi);
        _mm256_storeu_si256((__m256i *)(p->t_lo + 8 * i), lo);
        _mm256_storeu_si256((__m256i *)(p->t_hi + 8 * i),
                            _mm256_and_si256(raw_hi, mask16));
    }
}

static inline __m256i cdt_fetch_z(int k, __m256i sel)
{
    const uint32_t *b = RCDT_Z_TOP_SO + 8 * k;
    __m256i r0;
    if (k == 0) {
        return _mm256_load_si256((const __m256i *)b);
    }
    r0 = _mm256_permutevar8x32_epi32(_mm256_load_si256((const __m256i *)b),
                                     sel);
    if (k < 4) {
        return r0;
    }
    return pool_blend_epi32(
        r0,
        _mm256_permutevar8x32_epi32(
            _mm256_load_si256((const __m256i *)(b + 8)), sel),
        _mm256_slli_epi32(sel, 28));
}

static inline __m256i prescan8_z(__m256i f, __m256i *cnt, __m256i *fz)
{
    __m256i c = _mm256_setzero_si256();
    __m256i amb;
    int k;
    *fz = _mm256_cmpeq_epi32(f, _mm256_setzero_si256());
    amb = *fz;
    for (k = 0; k < 5; k++) {
        const __m256i sv = _mm256_set1_epi32(RCDT_Z_TOP_PAD >> (k + 1));
        __m256i zt = cdt_fetch_z(k, _mm256_srli_epi32(c, 5 - k));
        amb = _mm256_or_si256(amb, _mm256_cmpeq_epi32(zt, f));
        c = _mm256_add_epi32(
            c, _mm256_and_si256(_mm256_cmpgt_epi32(zt, f), sv));
    }
    *cnt = c;
    return amb;
}

static inline __m256i resolve8_z(__m256i c, __m256i amb, __m256i fz,
                                 __m256i ex, __m256i idx,
                                 const __m256i cb_vec[2],
                                 const __m256i ctc_vec[2])
{
    const __m256i one = _mm256_set1_epi32(1);
    __m256i cb_sel = pool_blend_epi32(
        pool_perm16_epi32(cb_vec, idx),
        _mm256_set1_epi32((1 << RCDT_Z_NONZERO_TOP) - 1), ex);
    __m256i ctc_sel = pool_blend_epi32(
        pool_perm16_epi32(ctc_vec, idx),
        _mm256_set1_epi32(RCDT_Z_ENTRIES - RCDT_Z_NONZERO_TOP), ex);
    __m256i bit = _mm256_and_si256(_mm256_srlv_epi32(cb_sel, c), one);
    __m256i corr = pool_blend_epi32(bit, ctc_sel, fz);
    return _mm256_add_epi32(c, _mm256_and_si256(amb, corr));
}

static inline void sampler_sigma2_avx2(int32_t *x_out,
                                       const uint8_t *cdt_rand,
                                       gauss_pool *pool)
{
    __m256i cb_vec[2], ctc_vec[2];
    __m256i cnt = _mm256_set1_epi32((int)pool->cnt_s);
    __m256i exh_all = _mm256_setzero_si256();
    int g;

    cb_vec[0] = _mm256_loadu_si256((const __m256i *)(pool->cb + 0));
    cb_vec[1] = _mm256_loadu_si256((const __m256i *)(pool->cb + 8));
    ctc_vec[0] = _mm256_loadu_si256((const __m256i *)(pool->ctc + 0));
    ctc_vec[1] = _mm256_loadu_si256((const __m256i *)(pool->ctc + 8));

    for (g = 0; g < 4; g++) {
        __m256i f = unpack8_3byte_epi32(cdt_rand + 24 * g);
        __m256i c, fz, ex = _mm256_setzero_si256();
        __m256i amb = prescan8_z(f, &c, &fz);
        __m256i idx =
            pool_indices8_epi32(amb, &cnt, &ex, SAMPLE_Y_POOL_S_WORDS);
        exh_all = _mm256_or_si256(exh_all, ex);
        _mm256_storeu_si256(
            (__m256i *)(x_out + 8 * g),
            resolve8_z(c, amb, fz, ex, idx, cb_vec, ctc_vec));
    }

    pool->cnt_s = (uint32_t)_mm_cvtsi128_si32(_mm256_castsi256_si128(cnt));
    pool->exhausted |=
        1u ^ ct_is_zero_u32((uint32_t)_mm256_movemask_ps(
                 _mm256_castsi256_ps(exh_all))); /* ct: no branch */
}
#endif

void gauss_pool_load(gauss_pool *p, const uint8_t *rand)
{
    const uint8_t *tp = rand + SAMPLE_Y_POOL_S_BYTES;
    int k;
    for (k = 0; k < SAMPLE_Y_POOL_S_WORDS; k++) {
        const uint8_t *sp = rand + SAMPLE_Y_POOL_S_WORD_BYTES * k;
        p->s_lo[k] = load_le32(sp);
        p->s_mid[k] = load_le32(sp + 4);
        p->s_hi[k] = (uint32_t)sp[8];
    }
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++) {
        const uint8_t *wp = tp + SAMPLE_Y_POOL_T_WORD_BYTES * k;
        p->t[k] =
            (uint64_t)load_le32(wp) | ((uint64_t)load_le16(wp + 4) << 32);
    }
    p->cnt_s = 0;
    p->cnt_t = 0;
    p->exhausted = 0;
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    gauss_pool_prepare_avx2(p);
#else
    gauss_pool_prepare(p);
#endif
}

void sampler_sigma2(int32_t *x_out, const uint8_t *cdt_rand,
                    gauss_pool *pool)
{
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    sampler_sigma2_avx2(x_out, cdt_rand, pool);
#else
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        uint32_t f = load_le24(cdt_rand + SAMPLE_Y_CDT_FRESH_BYTES * j);
        uint32_t amb =
            cdt_top24_ambiguous(f, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
        uint32_t idx = pool_take(&pool->cnt_s, &pool->exhausted, amb,
                                 SAMPLE_Y_POOL_S_WORDS);
        uint32_t v0 =
            pool_select_u32(pool->s_lo, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v1 =
            pool_select_u32(pool->s_mid, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v2 =
            pool_select_u32(pool->s_hi, SAMPLE_Y_POOL_S_WORDS, idx) |
            (f << 8);
        x_out[j] = cdt_count96(v0, v1, v2, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
    }
#endif
}

#if defined(SHUTTLE_SAMPLER_Y_AVX2)
/* ===================================================================== *
 *  AVX2 Q63 exp63 threshold + 32-wide Bernoulli finalize & left-pack    *
 * ===================================================================== *
 * Bit-identical to shuttle_exp63_thr and the scalar gauss_finalize_batch
 * loop.  Secret-derived indices feed only register permutes (vpermd,
 * vpblendvb) and variable shifts (vpsrlvq); accepted candidates are
 * compacted in YMM registers via byte-prefix sums + vpsadbw + vpermd with
 * no memory lookup tables. */

#    define EXP63_AVX2_NV 4

static inline __m256i exp63_hi32_x4(__m256i v)
{
    return _mm256_shuffle_epi32(v, 0xF5);
}

static inline __m256i exp63_mulh3_x4(__m256i a, __m256i ah, __m256i b,
                                     __m256i bh)
{
    __m256i hh = _mm256_mul_epu32(ah, bh);
    __m256i hl = _mm256_mul_epu32(ah, b);
    __m256i lh = _mm256_mul_epu32(a, bh);
    return _mm256_add_epi64(
        _mm256_add_epi64(hh, _mm256_srli_epi64(hl, 32)),
        _mm256_srli_epi64(lh, 32));
}

#    define EXP63_TAB_LO(i) ((int)(uint32_t)SHUTTLE_EXP63_T[i])
#    define EXP63_TAB_HI(i) ((int)(uint32_t)(SHUTTLE_EXP63_T[i] >> 32))
#    define EXP63_TAB_DLO(i) \
        ((int)(uint32_t)(SHUTTLE_EXP63_T[i] ^ SHUTTLE_EXP63_T[(i) + 8]))
#    define EXP63_TAB_DHI(i)                           \
        ((int)(uint32_t)((SHUTTLE_EXP63_T[i] ^         \
                          SHUTTLE_EXP63_T[(i) + 8]) >> \
                         32))

static inline void exp63_regs16_avx2(__m256i tv_out[EXP63_AVX2_NV],
                                     __m256i xv0_7, __m256i xv8_15,
                                     const uint8_t *y)
{
    const __m256i i_lo =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_I80 & 0xFFFFFFFFu));
    const __m256i i_hi =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_I80 >> 32));
    const __m256i rcp_h =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_RCP >> 32));
    const __m256i lb_l =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_LB & 0xFFFFFFFFu));
    const __m256i lb_h =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_LB >> 32));
    const __m256i ceil53 =
        _mm256_set1_epi64x((long long)((UINT64_C(1) << 53) - 1u));
    const __m256i jmask = _mm256_set1_epi64x(SHUTTLE_EXP63_B - 1);
    const __m256i tab_lo = _mm256_setr_epi32(
        EXP63_TAB_LO(0), EXP63_TAB_LO(1), EXP63_TAB_LO(2), EXP63_TAB_LO(3),
        EXP63_TAB_LO(4), EXP63_TAB_LO(5), EXP63_TAB_LO(6),
        EXP63_TAB_LO(7));
    const __m256i tab_hi = _mm256_setr_epi32(
        EXP63_TAB_HI(0), EXP63_TAB_HI(1), EXP63_TAB_HI(2), EXP63_TAB_HI(3),
        EXP63_TAB_HI(4), EXP63_TAB_HI(5), EXP63_TAB_HI(6),
        EXP63_TAB_HI(7));
    const __m256i tab_dlo = _mm256_setr_epi32(
        EXP63_TAB_DLO(0), EXP63_TAB_DLO(1), EXP63_TAB_DLO(2),
        EXP63_TAB_DLO(3), EXP63_TAB_DLO(4), EXP63_TAB_DLO(5),
        EXP63_TAB_DLO(6), EXP63_TAB_DLO(7));
    const __m256i tab_dhi = _mm256_setr_epi32(
        EXP63_TAB_DHI(0), EXP63_TAB_DHI(1), EXP63_TAB_DHI(2),
        EXP63_TAB_DHI(3), EXP63_TAB_DHI(4), EXP63_TAB_DHI(5),
        EXP63_TAB_DHI(6), EXP63_TAB_DHI(7));
    const __m256i seven = _mm256_set1_epi32(7);
    __m128i xh[EXP63_AVX2_NV];
    __m256i xr[EXP63_AVX2_NV], xrh[EXP63_AVX2_NV], p[EXP63_AVX2_NV];
    __m256i nv[EXP63_AVX2_NV], jv[EXP63_AVX2_NV];
    int s, k;

    xh[0] = _mm256_castsi256_si128(xv0_7);
    xh[1] = _mm256_extracti128_si256(xv0_7, 1);
    xh[2] = _mm256_castsi256_si128(xv8_15);
    xh[3] = _mm256_extracti128_si256(xv8_15, 1);

    for (s = 0; s < EXP63_AVX2_NV; s++) {
        __m256i xv = _mm256_cvtepi32_epi64(xh[s]);
        __m256i yv = _mm256_cvtepu8_epi64(
            _mm_cvtsi32_si128((int)load_le32(y + 4 * s)));
        __m256i num = _mm256_mul_epu32(
            yv, _mm256_add_epi64(yv, _mm256_slli_epi64(xv, 9)));
        __m256i av = _mm256_add_epi64(
            _mm256_slli_epi64(_mm256_mul_epu32(num, i_hi), 12),
            _mm256_srli_epi64(_mm256_mul_epu32(num, i_lo), 20));
        __m256i vv = _mm256_mul_epu32(exp63_hi32_x4(av), rcp_h);
        __m256i mv = _mm256_add_epi64(
            _mm256_srli_epi64(_mm256_add_epi64(vv, ceil53), 53), jmask);
        nv[s] = _mm256_srli_epi64(mv, SHUTTLE_EXP63_BETA);
        jv[s] = _mm256_and_si256(mv, jmask);
        xr[s] = _mm256_add_epi64(
            _mm256_sub_epi64(_mm256_slli_epi64(_mm256_mul_epu32(mv, lb_h),
                                               32 - SHUTTLE_EXP63_BETA),
                             _mm256_slli_epi64(av, 4)),
            _mm256_srli_epi64(_mm256_mul_epu32(mv, lb_l),
                              SHUTTLE_EXP63_BETA));
        xrh[s] = exp63_hi32_x4(xr[s]);
        p[s] = _mm256_set1_epi64x(
            (long long)SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE]);
    }

    for (k = SHUTTLE_EXP63_DEGREE - 1; k >= 0; k--) {
        const __m256i ck =
            _mm256_set1_epi64x((long long)SHUTTLE_EXP63_C[k]);
        for (s = 0; s < EXP63_AVX2_NV; s++) {
            p[s] = _mm256_add_epi64(
                exp63_mulh3_x4(p[s], exp63_hi32_x4(p[s]), xr[s], xrh[s]),
                ck);
        }
    }

    for (s = 0; s < EXP63_AVX2_NV; s++) {
        __m256i j2 = _mm256_shuffle_epi32(jv[s], 0xA0);
        __m256i hi8 = _mm256_cmpgt_epi32(j2, seven);
        __m256i t = _mm256_blend_epi32(
            _mm256_permutevar8x32_epi32(tab_lo, j2),
            _mm256_permutevar8x32_epi32(tab_hi, j2), 0xAA);
        __m256i d = _mm256_blend_epi32(
            _mm256_permutevar8x32_epi32(tab_dlo, j2),
            _mm256_permutevar8x32_epi32(tab_dhi, j2), 0xAA);
        __m256i wv;
        t = _mm256_xor_si256(t, _mm256_and_si256(d, hi8));
        wv =
            exp63_mulh3_x4(p[s], exp63_hi32_x4(p[s]), t, exp63_hi32_x4(t));
        tv_out[s] = _mm256_srlv_epi64(_mm256_add_epi64(wv, wv), nv[s]);
    }
}

static inline void exp63_vec16_avx2(uint64_t *thr, const int32_t *x,
                                    const uint8_t *y)
{
    __m256i tv[EXP63_AVX2_NV];
    int s;
    exp63_regs16_avx2(tv, _mm256_loadu_si256((const __m256i *)(x + 0)),
                      _mm256_loadu_si256((const __m256i *)(x + 8)), y);
    for (s = 0; s < EXP63_AVX2_NV; s++) {
        _mm256_storeu_si256((__m256i *)(thr + 4 * s), tv[s]);
    }
}

#    undef EXP63_TAB_LO
#    undef EXP63_TAB_HI
#    undef EXP63_TAB_DLO
#    undef EXP63_TAB_DHI

static inline __m256i accept_prefix_neg_avx2(uint32_t accept)
{
    const __m256i grp =
        _mm256_setr_epi8(0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 2,
                         2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3);
    const __m256i bit =
        _mm256_set1_epi64x((long long)0x8040201008040201ULL);
    __m256i b = _mm256_shuffle_epi8(_mm256_set1_epi32((int)accept), grp);
    b = _mm256_cmpeq_epi8(_mm256_and_si256(b, bit), bit);
    b = _mm256_add_epi8(b, _mm256_slli_epi64(b, 8));
    b = _mm256_add_epi8(b, _mm256_slli_epi64(b, 16));
    return _mm256_add_epi8(b, _mm256_slli_epi64(b, 32));
}

static inline __m256i pack8_avx2(__m256i cand, __m256i pg)
{
    const __m256i ke =
        _mm256_setr_epi64x(0, (long long)0xFEFEFEFEFEFEFEFEULL,
                           (long long)0xFCFCFCFCFCFCFCFCULL,
                           (long long)0xFAFAFAFAFAFAFAFAULL);
    const __m256i ko = _mm256_setr_epi64x(
        (long long)0xFFFFFFFFFFFFFFFFULL, (long long)0xFDFDFDFDFDFDFDFDULL,
        (long long)0xFBFBFBFBFBFBFBFBULL,
        (long long)0xF9F9F9F9F9F9F9F9ULL);
    __m256i se =
        _mm256_sad_epu8(_mm256_cmpgt_epi8(ke, pg), _mm256_setzero_si256());
    __m256i so =
        _mm256_sad_epu8(_mm256_cmpgt_epi8(ko, pg), _mm256_setzero_si256());
    __m256i idx = _mm256_or_si256(se, _mm256_slli_epi64(so, 32));
    return _mm256_permutevar8x32_epi32(cand, idx);
}

static inline int gauss_pack_emit32_avx2(int32_t *r, size_t *coefcnt,
                                         size_t len, const __m256i cand[4],
                                         uint32_t accept, uint32_t eqb,
                                         uint32_t exb,
                                         const uint8_t *signs,
                                         gauss_pool *pool)
{
    const __m256i iota = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    const __m256i eight = _mm256_set1_epi32(8);
    size_t need = len - *coefcnt;
    unsigned naccept = popcnt32_u32(accept);
    unsigned consumed, nwritten;
    uint32_t cmask, sw;
    __m256i p[4], o[4];
    __m256i pn, c0, c2, a0, a1, b0, b1, n01, q, s, ridx, rb0, rb1, mid;
    __m256i sv, one, sh;
    int32_t *dst;
    int i;

    /* Per-minibatch accept count is independent of accepted magnitudes. */
    SHUTTLE_CT_DECLASSIFY(&naccept, sizeof(naccept));
    consumed = GAUSS_BATCH;
    nwritten = naccept;

    if ((size_t)naccept >= need) {
        consumed = ct_select_nth_bit_u32(accept, (unsigned)need) + 1u;
        nwritten = (unsigned)need;
    }
    cmask = (uint32_t)((UINT64_C(1) << consumed) - 1u);
    pool->cnt_t += popcnt32_u32(eqb & cmask);
    pool->exhausted |= 1u ^ ct_is_zero_u32(exb & cmask);

    pn = accept_prefix_neg_avx2(accept);
    p[0] = pack8_avx2(cand[0], _mm256_permute4x64_epi64(pn, 0x00));
    p[1] = pack8_avx2(cand[1], _mm256_permute4x64_epi64(pn, 0x55));
    p[2] = pack8_avx2(cand[2], _mm256_permute4x64_epi64(pn, 0xAA));
    p[3] = pack8_avx2(cand[3], _mm256_permute4x64_epi64(pn, 0xFF));

    c0 = _mm256_set1_epi32((int)popcnt32_u32(accept & 0xFFu));
    c2 = _mm256_set1_epi32((int)popcnt32_u32((accept >> 16) & 0xFFu));
    a1 = _mm256_permutevar8x32_epi32(p[1], _mm256_sub_epi32(iota, c0));
    a0 = _mm256_blendv_epi8(a1, p[0], _mm256_cmpgt_epi32(c0, iota));
    b1 = _mm256_permutevar8x32_epi32(p[3], _mm256_sub_epi32(iota, c2));
    b0 = _mm256_blendv_epi8(b1, p[2], _mm256_cmpgt_epi32(c2, iota));

    n01 = _mm256_set1_epi32((int)popcnt32_u32(accept & 0xFFFFu));
    q = _mm256_cmpgt_epi32(n01, eight);
    s = _mm256_sub_epi32(n01, _mm256_and_si256(q, eight));
    ridx = _mm256_sub_epi32(iota, s);
    rb0 = _mm256_permutevar8x32_epi32(b0, ridx);
    rb1 = _mm256_permutevar8x32_epi32(b1, ridx);
    mid = _mm256_blendv_epi8(rb1, rb0, _mm256_cmpgt_epi32(s, iota));
    o[0] = _mm256_blendv_epi8(rb0, a0, _mm256_cmpgt_epi32(n01, iota));
    o[1] = _mm256_blendv_epi8(
        _mm256_blendv_epi8(mid, rb0, q), a1,
        _mm256_cmpgt_epi32(n01, _mm256_add_epi32(iota, eight)));
    o[2] = _mm256_blendv_epi8(rb1, mid, q);
    o[3] = rb1;

    sw = (uint32_t)(load_le64(signs + (*coefcnt >> 3)) >> (*coefcnt & 7u));
    sv = _mm256_set1_epi32((int)sw);
    one = _mm256_set1_epi32(1);
    sh = _mm256_setr_epi32(31, 30, 29, 28, 27, 26, 25, 24);
    for (i = 0; i < 4; i++) {
        o[i] = _mm256_sign_epi32(
            o[i], _mm256_or_si256(_mm256_sllv_epi32(sv, sh), one));
        sh = _mm256_sub_epi32(sh, eight);
    }

    dst = r + *coefcnt;
    if (need >= GAUSS_BATCH) {
        for (i = 0; i < 4; i++) {
            _mm256_storeu_si256((__m256i *)(dst + 8 * i), o[i]);
        }
    } else {
        __m256i nw = _mm256_set1_epi32((int)nwritten);
        __m256i idx = iota;
        for (i = 0; i < 4; i++) {
            size_t off = *coefcnt + (size_t)(8 * i);
            int32_t *outp = r + (off <= len ? off : len);
            _mm256_maskstore_epi32(outp, _mm256_cmpgt_epi32(nw, idx),
                                   o[i]);
            idx = _mm256_add_epi32(idx, eight);
        }
    }
    *coefcnt += nwritten;
    return (int)consumed;
}

static inline int gauss_finalize_batch_avx2(
    int32_t *r, size_t *coefcnt, size_t len, const int32_t *x,
    const uint8_t *y, const uint64_t *thr, const uint8_t *rej,
    const uint8_t *signs, gauss_pool *pool)
{
    const __m256i bias = _mm256_set1_epi32((int)CDT96_FLIP);
    const __m256i mask16 = _mm256_set1_epi32(0xFFFF);
    const __m256i mask15 = _mm256_set1_epi32(0x7FFF);
    __m256i cand[4], pt_lo[4], pt_hi[4];
    __m256i cnt = _mm256_set1_epi32((int)pool->cnt_t);
    uint32_t acc = 0, foldb = 0, zero_m = 0, eqb = 0, exb = 0;
    int g, i;

    for (g = 0; g < 4; g++) {
        __m256i xv = _mm256_loadu_si256((const __m256i *)(x + 8 * g));
        __m256i yv = _mm256_cvtepu8_epi32(
            _mm_loadl_epi64((const __m128i *)(y + 8 * g)));
        cand[g] = _mm256_or_si256(_mm256_slli_epi32(xv, 8), yv);
        zero_m |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(
                      _mm256_cmpeq_epi32(cand[g], _mm256_setzero_si256())))
                  << (8 * g);
    }

    for (i = 0; i < SAMPLE_Y_POOL_T_WORDS / 8; i++) {
        pt_lo[i] =
            _mm256_loadu_si256((const __m256i *)(pool->t_lo + 8 * i));
        pt_hi[i] =
            _mm256_loadu_si256((const __m256i *)(pool->t_hi + 8 * i));
    }

    for (g = 0; g < 4; g++) {
        __m256i w = unpack8_2byte_epi32(rej + 16 * g);
        __m256i uh = _mm256_and_si256(_mm256_srli_epi32(w, 1), mask15);
        __m256i t_lo, t_hi_raw, th, tl_hi;
        __m256i eq, ex = _mm256_setzero_si256(), idx;
        __m256i p_lo, p_hi, lt_pool, am;

        u64x8_unzip32(thr + 8 * g, &t_lo, &t_hi_raw);
        th = _mm256_srli_epi32(t_hi_raw, 16);
        tl_hi = _mm256_and_si256(t_hi_raw, mask16);

        eq = _mm256_cmpeq_epi32(uh, th);
        idx = pool_indices8_epi32(eq, &cnt, &ex, SAMPLE_Y_POOL_T_WORDS);
        p_lo = _mm256_andnot_si256(ex, pool_perm32_epi32(pt_lo, idx));
        p_hi = _mm256_andnot_si256(ex, pool_perm32_epi32(pt_hi, idx));
        lt_pool = _mm256_or_si256(
            _mm256_cmpgt_epi32(tl_hi, p_hi),
            _mm256_and_si256(
                _mm256_cmpeq_epi32(p_hi, tl_hi),
                _mm256_cmpgt_epi32(_mm256_xor_si256(t_lo, bias),
                                   _mm256_xor_si256(p_lo, bias))));
        am = _mm256_or_si256(_mm256_cmpgt_epi32(th, uh),
                             _mm256_and_si256(eq, lt_pool));

        acc |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(am))
               << (8 * g);
        foldb |= (uint32_t)_mm256_movemask_ps(
                     _mm256_castsi256_ps(_mm256_slli_epi32(w, 31)))
                 << (8 * g);
        eqb |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(eq))
               << (8 * g);
        exb |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(ex))
               << (8 * g);
    }

    return gauss_pack_emit32_avx2(r, coefcnt, len, cand,
                                  acc & ~(zero_m & foldb), eqb, exb, signs,
                                  pool);
}

/* Fused 32-candidate mini-batch kernel for non-profiling builds: keeps CDT
 * magnitudes xv[0..3], uniform y, and Q63 thresholds tv[0..3] in YMM
 * registers from prescan through pack8/vpsignd store, avoiding stack
 * copies. */
static inline int gauss_minibatch_fused_avx2(int32_t *r, size_t *coefcnt,
                                             size_t len,
                                             const uint8_t *batch,
                                             const uint8_t *signs,
                                             gauss_pool *pool)
{
    const uint8_t *yp = batch + SAMPLE_Y_CDT_RAND_BYTES;
    const uint8_t *rej =
        batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES;
    const __m256i bias = _mm256_set1_epi32((int)CDT96_FLIP);
    const __m256i mask16 = _mm256_set1_epi32(0xFFFF);
    const __m256i mask15 = _mm256_set1_epi32(0x7FFF);
    __m256i cb_vec[2], ctc_vec[2], xv[4], cand[4], pt_lo[4], pt_hi[4];
    __m256i cnt_s = _mm256_set1_epi32((int)pool->cnt_s);
    __m256i exh_s = _mm256_setzero_si256();
    __m256i cnt_t = _mm256_set1_epi32((int)pool->cnt_t);
    uint32_t acc = 0, foldb = 0, zero_m = 0, eqb = 0, exb = 0;
    int g, half, i;

    cb_vec[0] = _mm256_loadu_si256((const __m256i *)(pool->cb + 0));
    cb_vec[1] = _mm256_loadu_si256((const __m256i *)(pool->cb + 8));
    ctc_vec[0] = _mm256_loadu_si256((const __m256i *)(pool->ctc + 0));
    ctc_vec[1] = _mm256_loadu_si256((const __m256i *)(pool->ctc + 8));

    for (g = 0; g < 4; g++) {
        __m256i f = unpack8_3byte_epi32(batch + 24 * g);
        __m256i c, fz, ex = _mm256_setzero_si256();
        __m256i amb = prescan8_z(f, &c, &fz);
        __m256i idx =
            pool_indices8_epi32(amb, &cnt_s, &ex, SAMPLE_Y_POOL_S_WORDS);
        __m256i yv = _mm256_cvtepu8_epi32(
            _mm_loadl_epi64((const __m128i *)(yp + 8 * g)));
        exh_s = _mm256_or_si256(exh_s, ex);
        xv[g] = resolve8_z(c, amb, fz, ex, idx, cb_vec, ctc_vec);
        cand[g] = _mm256_or_si256(_mm256_slli_epi32(xv[g], 8), yv);
        zero_m |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(
                      _mm256_cmpeq_epi32(cand[g], _mm256_setzero_si256())))
                  << (8 * g);
    }
    pool->cnt_s =
        (uint32_t)_mm_cvtsi128_si32(_mm256_castsi256_si128(cnt_s));
    pool->exhausted |=
        1u ^ ct_is_zero_u32((uint32_t)_mm256_movemask_ps(
                 _mm256_castsi256_ps(exh_s))); /* ct: no branch */

    for (i = 0; i < SAMPLE_Y_POOL_T_WORDS / 8; i++) {
        pt_lo[i] =
            _mm256_loadu_si256((const __m256i *)(pool->t_lo + 8 * i));
        pt_hi[i] =
            _mm256_loadu_si256((const __m256i *)(pool->t_hi + 8 * i));
    }

    for (half = 0; half < 2; half++) {
        __m256i tv[EXP63_AVX2_NV];
        int sub;
        exp63_regs16_avx2(tv, xv[2 * half], xv[2 * half + 1],
                          yp + 16 * half);
        for (sub = 0; sub < 2; sub++) {
            int gg = 2 * half + sub;
            __m256i w = unpack8_2byte_epi32(rej + 16 * gg);
            __m256i uh = _mm256_and_si256(_mm256_srli_epi32(w, 1), mask15);
            __m256i t_lo, t_hi_raw, th, tl_hi;
            __m256i eq, ex = _mm256_setzero_si256(), idx;
            __m256i p_lo, p_hi, lt_pool, am;

            u64x8_unzip32_regs(tv[2 * sub], tv[2 * sub + 1], &t_lo,
                               &t_hi_raw);
            th = _mm256_srli_epi32(t_hi_raw, 16);
            tl_hi = _mm256_and_si256(t_hi_raw, mask16);

            eq = _mm256_cmpeq_epi32(uh, th);
            idx = pool_indices8_epi32(eq, &cnt_t, &ex,
                                      SAMPLE_Y_POOL_T_WORDS);
            p_lo = _mm256_andnot_si256(ex, pool_perm32_epi32(pt_lo, idx));
            p_hi = _mm256_andnot_si256(ex, pool_perm32_epi32(pt_hi, idx));
            lt_pool = _mm256_or_si256(
                _mm256_cmpgt_epi32(tl_hi, p_hi),
                _mm256_and_si256(
                    _mm256_cmpeq_epi32(p_hi, tl_hi),
                    _mm256_cmpgt_epi32(_mm256_xor_si256(t_lo, bias),
                                       _mm256_xor_si256(p_lo, bias))));
            am = _mm256_or_si256(_mm256_cmpgt_epi32(th, uh),
                                 _mm256_and_si256(eq, lt_pool));

            acc |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(am))
                   << (8 * gg);
            foldb |= (uint32_t)_mm256_movemask_ps(
                         _mm256_castsi256_ps(_mm256_slli_epi32(w, 31)))
                     << (8 * gg);
            eqb |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(eq))
                   << (8 * gg);
            exb |= (uint32_t)_mm256_movemask_ps(_mm256_castsi256_ps(ex))
                   << (8 * gg);
        }
    }

    return gauss_pack_emit32_avx2(r, coefcnt, len, cand,
                                  acc & ~(zero_m & foldb), eqb, exb, signs,
                                  pool);
}
#endif /* SHUTTLE_SAMPLER_Y_AVX2 */

void sampler_thresh63_batch(uint64_t *thr, const int32_t *x,
                            const uint8_t *y)
{
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    exp63_vec16_avx2(thr + 0, x + 0, y + 0);
    exp63_vec16_avx2(thr + 16, x + 16, y + 16);
#else
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        thr[j] = shuttle_exp63_thr((uint32_t)x[j], (uint32_t)y[j]);
    }
#endif
}

int gauss_finalize(int32_t *out, uint32_t x, uint32_t y, uint64_t thr63,
                   uint32_t w16, uint64_t tail_lo, uint32_t sign_bit)
{
    const uint64_t tmask = (UINT64_C(1) << SAMPLE_Y_TAIL_POOL_BITS) - 1u;
    int32_t cand = (int32_t)((x << 8) | (y & 0xFFu));
    uint32_t fold = w16 & 1u;
    uint64_t u_h = (uint64_t)((w16 >> 1) & 0x7FFFu);
    uint64_t u = (u_h << SAMPLE_Y_TAIL_POOL_BITS) | (tail_lo & tmask);
    uint32_t accept = ct_lt_u64(u, thr63); /* ct: no branch */
    uint32_t z0 = ct_is_zero_u32((uint32_t)cand);
    uint32_t keep = accept & (1u ^ (z0 & fold));      /* ct: no branch */
    *out = ct_select_i32(sign_bit & 1u, -cand, cand); /* ct: no branch */
    return (int)keep;
}

int gauss_finalize_batch(int32_t *r, size_t *coefcnt, size_t len,
                         const int32_t *x, const uint8_t *y,
                         const uint64_t *thr, const uint8_t *rej,
                         const uint8_t *signs, gauss_pool *pool)
{
    if (*coefcnt >= len) {
        return 0;
    }
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    return gauss_finalize_batch_avx2(r, coefcnt, len, x, y, thr, rej,
                                     signs, pool);
#else
    {
        int j;
        for (j = 0; j < GAUSS_BATCH && *coefcnt < len; j++) {
            uint32_t w16 = load_le16(
                rej + (size_t)SAMPLE_Y_TAIL_FRESH_BYTES * (size_t)j);
            uint32_t amb = tail_ambiguous(w16, thr[j]);
            uint32_t idx = pool_take(&pool->cnt_t, &pool->exhausted, amb,
                                     SAMPLE_Y_POOL_T_WORDS);
            uint64_t tail_lo =
                pool_select_u64(pool->t, SAMPLE_Y_POOL_T_WORDS, idx);
            uint32_t sgn =
                (uint32_t)(signs[*coefcnt >> 3] >> (*coefcnt & 7u)) & 1u;
            int32_t val;
            int keep = gauss_finalize(&val, (uint32_t)x[j], (uint32_t)y[j],
                                      thr[j], w16, tail_lo, sgn);
            if (keep) {
                r[(*coefcnt)++] = val;
            }
        }
        return j;
    }
#endif
}

#if defined(USE_AVX2_SAMPLER)
int gauss_minibatch_avx2(int32_t *r, size_t *coefcnt, size_t len,
                         const uint8_t *batch, const uint8_t *signs,
                         gauss_pool *pool)
{
    if (*coefcnt >= len) {
        return 0;
    }
#    if defined(SHUTTLE_SAMPLER_Y_AVX2)
    return gauss_minibatch_fused_avx2(r, coefcnt, len, batch, signs, pool);
#    else
    {
        int32_t x[GAUSS_BATCH];
        uint64_t thr[GAUSS_BATCH];
        int consumed;
        sampler_sigma2(x, batch, pool);
        sampler_thresh63_batch(thr, x, batch + SAMPLE_Y_CDT_RAND_BYTES);
        consumed = gauss_finalize_batch(
            r, coefcnt, len, x, batch + SAMPLE_Y_CDT_RAND_BYTES, thr,
            batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES, signs,
            pool);
        shuttle_zeroize(x, sizeof(x));
        shuttle_zeroize(thr, sizeof(thr));
        return consumed;
    }
#    endif
}
#endif
