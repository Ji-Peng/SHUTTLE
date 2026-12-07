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
 *
 * Portability note: the secret-masked shift count (x >>= w & up) relies on
 * x86-64 AVX2/BMI2 hardware having constant 1-cycle variable-shift latency
 * (shr/shrx); do not copy variable-shift idioms into portable ref/ code
 * targeting cores that may lack a constant-time barrel shifter.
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

/* Exclusive 32-lane byte prefix sum of all-ones mask `m` (0xFF/0x00) plus
 * clamped base counter `base_c` (saturated at 255). */
static inline __m256i prefix_indices32_epi8(__m256i m, uint32_t cnt_raw)
{
    const __m256i zero = _mm256_setzero_si256();
    uint32_t base_m = ct_mask_u32(ct_lt_u32(cnt_raw, 200u));
    uint32_t base_c = (base_m & cnt_raw) | (~base_m & 200u);
    __m256i a = _mm256_sub_epi8(zero, m);
    __m256i s = _mm256_add_epi8(a, _mm256_slli_si256(a, 1));
    __m256i excl, lo_tot;
    s = _mm256_add_epi8(s, _mm256_slli_si256(s, 2));
    s = _mm256_add_epi8(s, _mm256_slli_si256(s, 4));
    s = _mm256_add_epi8(s, _mm256_slli_si256(s, 8));
    excl = _mm256_sub_epi8(s, a);
    lo_tot = _mm256_shuffle_epi8(_mm256_permute2x128_si256(s, s, 0x08),
                                 _mm256_set1_epi8(15));
    return _mm256_adds_epu8(_mm256_add_epi8(excl, lo_tot),
                            _mm256_set1_epi8((char)base_c));
}

#    define RCDT_Z_NONZERO_TOP 14
#    define RCDT_Z_TOP3 0x3EC3U
#    define RCDT_Z_TOP7 0x046EU
#    define RCDT_Z_TOP11 0x0013U

/* Precompute per-pool-word CDT tie corrections across all
 * SAMPLE_Y_POOL_S_WORDS 80-bit pool words into 3 byte planes stored in
 * (uint8_t *)p->cb (3 * 48 = 144 <= sizeof(p->cb) = 192 bytes):
 *   plane 0 [0..47]  : borrow bits [pool_word_k <_u Z_low80[i]] for rows
 * 0..7 plane 1 [48..95] : borrow bits for rows 8..13 plane 2 [96..143]:
 * borrow sum in 0..22 over zero-top16 rows 14..35 Slots
 * SAMPLE_Y_POOL_S_WORDS..47 are padded with (0xFF, 0x3F, 22). */
static inline void gauss_pool_prepare_avx2(gauss_pool *p)
{
    const __m256i kflip = _mm256_set1_epi32((int)CDT96_FLIP);
    const __m256i zero = _mm256_setzero_si256();
    const __m256i m_ff = _mm256_set1_epi16(0x00FF);
    uint8_t *cbp = (uint8_t *)p->cb;
    int blk, i, k;

    for (blk = 0; blk < SAMPLE_Y_POOL_S_STRIDE; blk += 16) {
        const __m256i slo_a = _mm256_xor_si256(
            _mm256_loadu_si256((const __m256i *)(p->s_lo + blk + 0)),
            kflip);
        const __m256i slo_b = _mm256_xor_si256(
            _mm256_loadu_si256((const __m256i *)(p->s_lo + blk + 8)),
            kflip);
        const __m256i smid_a = _mm256_xor_si256(
            _mm256_loadu_si256((const __m256i *)(p->s_mid + blk + 0)),
            kflip);
        const __m256i smid_b = _mm256_xor_si256(
            _mm256_loadu_si256((const __m256i *)(p->s_mid + blk + 8)),
            kflip);
        const __m256i shi_a = _mm256_xor_si256(
            _mm256_loadu_si256((const __m256i *)(p->s_hi + blk + 0)),
            kflip);
        const __m256i shi_b = _mm256_xor_si256(
            _mm256_loadu_si256((const __m256i *)(p->s_hi + blk + 8)),
            kflip);
        __m256i cba = zero, cbb = zero;
        __m256i ctca = zero, ctcb = zero;
        __m256i cb16, ctc16;

        for (i = 0; i < RCDT_Z_NONZERO_TOP; i++) {
            __m256i z0 = _mm256_set1_epi32(
                (int)(SHUTTLE_RCDT_Z[i][0] ^ CDT96_FLIP));
            __m256i z1 = _mm256_set1_epi32(
                (int)(SHUTTLE_RCDT_Z[i][1] ^ CDT96_FLIP));
            __m256i z2 = _mm256_set1_epi32(
                (int)((SHUTTLE_RCDT_Z[i][2] & 0xFFFFu) ^ CDT96_FLIP));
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
            __m256i z0 = _mm256_set1_epi32(
                (int)(SHUTTLE_RCDT_Z[i][0] ^ CDT96_FLIP));
            __m256i z1 = _mm256_set1_epi32(
                (int)(SHUTTLE_RCDT_Z[i][1] ^ CDT96_FLIP));
            __m256i z2 = _mm256_set1_epi32(
                (int)((SHUTTLE_RCDT_Z[i][2] & 0xFFFFu) ^ CDT96_FLIP));
            __m256i ba = _mm256_cmpgt_epi32(z0, slo_a);
            __m256i bb = _mm256_cmpgt_epi32(z0, slo_b);
            ba = _mm256_cmpgt_epi32(_mm256_sub_epi32(z1, ba), smid_a);
            bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(z1, bb), smid_b);
            ba = _mm256_cmpgt_epi32(_mm256_sub_epi32(z2, ba), shi_a);
            bb = _mm256_cmpgt_epi32(_mm256_sub_epi32(z2, bb), shi_b);
            ctca = _mm256_sub_epi32(ctca, ba);
            ctcb = _mm256_sub_epi32(ctcb, bb);
        }
        cb16 =
            _mm256_permute4x64_epi64(_mm256_packs_epi32(cba, cbb), 0xD8);
        ctc16 =
            _mm256_permute4x64_epi64(_mm256_packs_epi32(ctca, ctcb), 0xD8);
        _mm_storeu_si128(
            (__m128i *)(cbp + 0 + blk),
            _mm256_castsi256_si128(_mm256_permute4x64_epi64(
                _mm256_packus_epi16(_mm256_and_si256(cb16, m_ff), zero),
                0xD8)));
        _mm_storeu_si128(
            (__m128i *)(cbp + SAMPLE_Y_POOL_S_STRIDE + blk),
            _mm256_castsi256_si128(_mm256_permute4x64_epi64(
                _mm256_packus_epi16(_mm256_srli_epi16(cb16, 8), zero),
                0xD8)));
        _mm_storeu_si128(
            (__m128i *)(cbp + 2 * SAMPLE_Y_POOL_S_STRIDE + blk),
            _mm256_castsi256_si128(_mm256_permute4x64_epi64(
                _mm256_packus_epi16(ctc16, zero), 0xD8)));
    }
    for (k = SAMPLE_Y_POOL_S_WORDS; k < SAMPLE_Y_POOL_S_STRIDE; k++) {
        cbp[k] = 0xFFu;
        cbp[SAMPLE_Y_POOL_S_STRIDE + k] = 0x3Fu;
        cbp[2 * SAMPLE_Y_POOL_S_STRIDE + k] =
            (uint8_t)(RCDT_Z_ENTRIES - RCDT_Z_NONZERO_TOP);
    }
}

/* 16-lane epi16 binary search over the 14 strictly decreasing nonzero
 * top16 values Z[0..13][2] >> 16 plus trailing 0 using two 16-byte vpshufb
 * table lookups (zero vpermd; tab3[7] == 0 captures f == 0 in amb
 * automatically). */
static inline __m256i prescan16_z_avx2(__m256i f16, __m256i *c16_out)
{
    const __m256i x8000 = _mm256_set1_epi16((short)0x8000u);
    const __m256i t7s = _mm256_set1_epi16((short)(RCDT_Z_TOP7 ^ 0x8000u));
    const __m256i t3s = _mm256_set1_epi16((short)(RCDT_Z_TOP3 ^ 0x8000u));
    const __m256i t3_xor_t11 =
        _mm256_set1_epi16((short)(RCDT_Z_TOP3 ^ RCDT_Z_TOP11));
    const __m256i tab2s = _mm256_setr_epi16(
        (short)(0x91D9u ^ 0x8000u), (short)(0x13BAu ^ 0x8000u),
        (short)(0x00B3u ^ 0x8000u), (short)(0x0001u ^ 0x8000u),
        (short)(0x91D9u ^ 0x8000u), (short)(0x13BAu ^ 0x8000u),
        (short)(0x00B3u ^ 0x8000u), (short)(0x0001u ^ 0x8000u),
        (short)(0x91D9u ^ 0x8000u), (short)(0x13BAu ^ 0x8000u),
        (short)(0x00B3u ^ 0x8000u), (short)(0x0001u ^ 0x8000u),
        (short)(0x91D9u ^ 0x8000u), (short)(0x13BAu ^ 0x8000u),
        (short)(0x00B3u ^ 0x8000u), (short)(0x0001u ^ 0x8000u));
    const __m256i tab3s = _mm256_setr_epi16(
        (short)(0xC799u ^ 0x8000u), (short)(0x6354u ^ 0x8000u),
        (short)(0x24A7u ^ 0x8000u), (short)(0x09C3u ^ 0x8000u),
        (short)(0x01D7u ^ 0x8000u), (short)(0x003Eu ^ 0x8000u),
        (short)(0x0005u ^ 0x8000u), (short)(0x0000u ^ 0x8000u),
        (short)(0xC799u ^ 0x8000u), (short)(0x6354u ^ 0x8000u),
        (short)(0x24A7u ^ 0x8000u), (short)(0x09C3u ^ 0x8000u),
        (short)(0x01D7u ^ 0x8000u), (short)(0x003Eu ^ 0x8000u),
        (short)(0x0005u ^ 0x8000u), (short)(0x0000u ^ 0x8000u));
    const __m256i step2 = _mm256_set1_epi8(2);
    const __m256i hi1 = _mm256_set1_epi16(0x0100);
    __m256i fs = _mm256_xor_si256(f16, x8000);
    __m256i m0 = _mm256_cmpgt_epi16(t7s, fs);
    __m256i amb = _mm256_cmpeq_epi16(fs, t7s);
    __m256i idxb = _mm256_and_si256(m0, _mm256_set1_epi8(4));
    __m256i zt1s = _mm256_xor_si256(t3s, _mm256_and_si256(m0, t3_xor_t11));
    __m256i m1 = _mm256_cmpgt_epi16(zt1s, fs);
    __m256i zt2s, m2, zt3s, m3;

    amb = _mm256_or_si256(amb, _mm256_cmpeq_epi16(fs, zt1s));
    idxb = _mm256_add_epi8(idxb, _mm256_and_si256(m1, step2));

    zt2s = _mm256_shuffle_epi8(tab2s, _mm256_or_si256(idxb, hi1));
    m2 = _mm256_cmpgt_epi16(zt2s, fs);
    amb = _mm256_or_si256(amb, _mm256_cmpeq_epi16(fs, zt2s));
    idxb = _mm256_add_epi8(_mm256_add_epi8(idxb, idxb),
                           _mm256_and_si256(m2, step2));

    zt3s = _mm256_shuffle_epi8(tab3s, _mm256_or_si256(idxb, hi1));
    m3 = _mm256_cmpgt_epi16(zt3s, fs);
    amb = _mm256_or_si256(amb, _mm256_cmpeq_epi16(fs, zt3s));
    *c16_out = _mm256_sub_epi16(_mm256_srli_epi16(idxb, 8), m3);
    return amb;
}

/* Sample 32 BaseSampler (sigma_s) magnitudes as unsigned bytes in [0, 36]
 * using two 16-lane epi16 prescans and one 32-lane 3-plane vpshufb tie
 * resolution pass over (const uint8_t *)pool->cb. */
static inline __m256i sampler_sigma2_32_epi8_avx2(const uint8_t *cdt_rand,
                                                  gauss_pool *pool)
{
    const __m256i bit_lo_lut = _mm256_setr_epi8(
        1, 2, 4, 8, 16, 32, 64, (char)0x80u, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2,
        4, 8, 16, 32, 64, (char)0x80u, 0, 0, 0, 0, 0, 0, 0, 0);
    const __m256i bit_hi_lut =
        _mm256_setr_epi8(0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 8, 16, 32, 0, 0,
                         0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 8, 16, 32, 0, 0);
    const __m256i x70 = _mm256_set1_epi8(0x70);
    const __m256i x10 = _mm256_set1_epi8(0x10);
    const uint8_t *cbp = (const uint8_t *)pool->cb;
    uint32_t old_s = pool->cnt_s, new_s;
    __m256i c_lo, c_hi, amb_lo, amb_hi, c32, amb32, d;
    __m256i ctrl0, ctrl1, ctrl2, b0, b1, ctc, hit, corr;

    amb_lo = prescan16_z_avx2(
        _mm256_loadu_si256((const __m256i *)(cdt_rand + 0)), &c_lo);
    amb_hi = prescan16_z_avx2(
        _mm256_loadu_si256((const __m256i *)(cdt_rand + 32)), &c_hi);
    c32 = _mm256_permute4x64_epi64(_mm256_packs_epi16(c_lo, c_hi), 0xD8);
    amb32 =
        _mm256_permute4x64_epi64(_mm256_packs_epi16(amb_lo, amb_hi), 0xD8);

    new_s = old_s + popcnt32_u32((uint32_t)_mm256_movemask_epi8(amb32));
    pool->cnt_s = new_s;
    pool->exhausted |=
        ct_lt_u32(old_s, new_s) &
        ct_lt_u32(SAMPLE_Y_POOL_S_WORDS, new_s); /* ct: no branch */

    d = _mm256_min_epu8(prefix_indices32_epi8(amb32, old_s),
                        _mm256_set1_epi8(SAMPLE_Y_POOL_S_STRIDE - 1));
    ctrl0 = _mm256_adds_epu8(d, x70);
    d = _mm256_sub_epi8(d, x10);
    ctrl1 = _mm256_adds_epu8(d, x70);
    ctrl2 = _mm256_adds_epu8(_mm256_sub_epi8(d, x10), x70);

#    define CB_PLANE_SELECT(off)                                 \
        _mm256_or_si256(                                         \
            _mm256_or_si256(                                     \
                _mm256_shuffle_epi8(                             \
                    _mm256_broadcastsi128_si256(_mm_loadu_si128( \
                        (const __m128i *)(cbp + (off) + 0))),    \
                    ctrl0),                                      \
                _mm256_shuffle_epi8(                             \
                    _mm256_broadcastsi128_si256(_mm_loadu_si128( \
                        (const __m128i *)(cbp + (off) + 16))),   \
                    ctrl1)),                                     \
            _mm256_shuffle_epi8(                                 \
                _mm256_broadcastsi128_si256(_mm_loadu_si128(     \
                    (const __m128i *)(cbp + (off) + 32))),       \
                ctrl2))

    b0 = CB_PLANE_SELECT(0);
    b1 = CB_PLANE_SELECT(SAMPLE_Y_POOL_S_STRIDE);
    ctc = CB_PLANE_SELECT(2 * SAMPLE_Y_POOL_S_STRIDE);
#    undef CB_PLANE_SELECT

    hit = _mm256_min_epu8(
        _mm256_or_si256(
            _mm256_and_si256(b0, _mm256_shuffle_epi8(bit_lo_lut, c32)),
            _mm256_and_si256(b1, _mm256_shuffle_epi8(bit_hi_lut, c32))),
        _mm256_set1_epi8(1));
    corr = _mm256_or_si256(
        hit, _mm256_and_si256(
                 ctc, _mm256_cmpeq_epi8(
                          c32, _mm256_set1_epi8(RCDT_Z_NONZERO_TOP))));
    return _mm256_add_epi8(c32, _mm256_and_si256(amb32, corr));
}

static inline void sampler_sigma2_avx2(int32_t *x_out,
                                       const uint8_t *cdt_rand,
                                       gauss_pool *pool)
{
    __m256i x32 = sampler_sigma2_32_epi8_avx2(cdt_rand, pool);
    __m128i x_lo = _mm256_castsi256_si128(x32);
    __m128i x_hi = _mm256_extracti128_si256(x32, 1);

    _mm256_storeu_si256((__m256i *)(x_out + 0),
                        _mm256_cvtepu8_epi32(x_lo));
    _mm256_storeu_si256((__m256i *)(x_out + 8),
                        _mm256_cvtepu8_epi32(_mm_srli_si128(x_lo, 8)));
    _mm256_storeu_si256((__m256i *)(x_out + 16),
                        _mm256_cvtepu8_epi32(x_hi));
    _mm256_storeu_si256((__m256i *)(x_out + 24),
                        _mm256_cvtepu8_epi32(_mm_srli_si128(x_hi, 8)));
}
#endif

void gauss_pool_load(gauss_pool *p, const uint8_t *rand)
{
    const uint8_t *tp = rand + SAMPLE_Y_POOL_S_BYTES;
    const uint8_t *fp = tp + SAMPLE_Y_POOL_T_BYTES;
    int b, k;
    for (k = 0; k < SAMPLE_Y_POOL_S_WORDS; k++) {
        const uint8_t *sp = rand + SAMPLE_Y_POOL_S_WORD_BYTES * k;
        p->s_lo[k] = load_le32(sp);
        p->s_mid[k] = load_le32(sp + 4);
        p->s_hi[k] = load_le16(sp + 8);
    }
    for (; k < SAMPLE_Y_POOL_S_STRIDE; k++) {
        p->s_lo[k] = 0;
        p->s_mid[k] = 0;
        p->s_hi[k] = 0;
    }
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++) {
        const uint8_t *wp = tp + SAMPLE_Y_POOL_T_WORD_BYTES * k;
        uint32_t lo = load_le32(wp);
        uint32_t hi = load_le24(wp + 4) & 0x7FFFFFu;
        p->t[k] = (uint64_t)lo | ((uint64_t)hi << 32);
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
        for (b = 0; b < 6; b++) {
            p->t_plane[b][k] = wp[b];
        }
        p->t_plane[6][k] = (uint8_t)(wp[6] & 0x7Fu);
#endif
    }
    for (; k < SAMPLE_Y_POOL_T_ALLOC; k++) {
        p->t[k] = 0;
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
        for (b = 0; b < 7; b++) {
            p->t_plane[b][k] = 0;
        }
#endif
    }
    for (k = 0; k < SAMPLE_Y_POOL_F_WORDS; k++) {
        p->f[k] = load_le64(fp + SAMPLE_Y_POOL_F_WORD_BYTES * k);
    }
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    for (k = 0; k < 2 * SAMPLE_Y_POOL_F_WORDS; k++) {
        p->fw32[k] = load_le32(fp + 4 * k);
    }
    for (; k < 8; k++) {
        p->fw32[k] = 0;
    }
#endif
    p->cnt_s = 0;
    p->cnt_t = 0;
    p->cnt_f = 0;
    p->exhausted = 0;
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    gauss_pool_prepare_avx2(p);
#else
    gauss_pool_prepare(p);
#endif
}

void gauss_pool_prepare(gauss_pool *p)
{
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    int b, k;
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++) {
        uint64_t tw = p->t[k] & ((UINT64_C(1) << 55) - 1u);
        for (b = 0; b < 7; b++)
            p->t_plane[b][k] = (uint8_t)(tw >> (8 * b));
    }
    for (; k < SAMPLE_Y_POOL_T_ALLOC; k++) {
        for (b = 0; b < 7; b++)
            p->t_plane[b][k] = 0;
    }
    for (k = 0; k < SAMPLE_Y_POOL_F_WORDS; k++) {
        p->fw32[2 * k] = (uint32_t)p->f[k];
        p->fw32[2 * k + 1] = (uint32_t)(p->f[k] >> 32);
    }
    for (k = 2 * SAMPLE_Y_POOL_F_WORDS; k < 8; k++)
        p->fw32[k] = 0;
    gauss_pool_prepare_avx2(p);
#else
    (void)p;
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
        uint32_t f = load_le16(cdt_rand + SAMPLE_Y_CDT_FRESH_BYTES * j);
        uint32_t amb =
            cdt_top16_ambiguous(f, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
        uint32_t idx = pool_take(&pool->cnt_s, &pool->exhausted, amb,
                                 SAMPLE_Y_POOL_S_WORDS);
        uint32_t v0 =
            pool_select_u32(pool->s_lo, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v1 =
            pool_select_u32(pool->s_mid, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v2 =
            pool_select_u32(pool->s_hi, SAMPLE_Y_POOL_S_WORDS, idx) |
            (f << 16);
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

#    if defined(__GNUC__) || defined(__clang__)
#        define SAMPLER_INLINE static inline __attribute__((always_inline))
#    else
#        define SAMPLER_INLINE static inline
#    endif

/* Direct cell-index multiplier: over all 37 x 256 = 9472 reachable (x, y)
 * pairs (0 <= x <= 36, 0 <= y <= 255, num = y*(y + 512*x) < 2^23),
 * (num * EXP63_M_MUL + EXP63_M_BIAS15) >> 40 equals the reference
 * (((a60 >> 32) * (RCP >> 32) + 2^53 - 1) >> 53) + 15 with 0 mismatches
 * (folding +15 into the bias as (2^40 - 1) + 15 * 2^40 = 2^44 - 1),
 * decoupling m from a60 on the critical path. */
#    define EXP63_M_MUL UINT64_C(0x11C7ECD)
#    define EXP63_M_BIAS15 ((UINT64_C(1) << 44) - 1u)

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
        _mm256_add_epi64(hh, _mm256_srli_epi64(lh, 32)),
        _mm256_srli_epi64(hl, 32));
}

static inline __m256i exp63_header_x4(__m256i yq, __m256i sumq,
                                      __m256i *m_out)
{
    const __m256i i_lo =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_I80 & 0xFFFFFFFFu));
    const __m256i i_hi =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_I80 >> 32));
    const __m256i m_mul = _mm256_set1_epi64x((long long)EXP63_M_MUL);
    const __m256i m_bias = _mm256_set1_epi64x((long long)EXP63_M_BIAS15);
    const __m256i lb_l =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_LB & 0xFFFFFFFFu));
    const __m256i lb_h =
        _mm256_set1_epi64x((long long)(SHUTTLE_EXP63_LB >> 32));
    const __m256i not15 = _mm256_set1_epi64x(-16LL);
    __m256i num = _mm256_mul_epu32(yq, sumq);
    __m256i av4 = _mm256_add_epi64(
        _mm256_slli_epi64(_mm256_mul_epu32(num, i_hi), 16),
        _mm256_and_si256(
            _mm256_srli_epi64(_mm256_mul_epu32(num, i_lo), 16), not15));
    __m256i mv = _mm256_srli_epi64(
        _mm256_add_epi64(_mm256_mul_epu32(num, m_mul), m_bias), 40);
    __m256i xr = _mm256_add_epi64(
        _mm256_sub_epi64(_mm256_slli_epi64(_mm256_mul_epu32(mv, lb_h),
                                           32 - SHUTTLE_EXP63_BETA),
                         av4),
        _mm256_srli_epi64(_mm256_mul_epu32(mv, lb_l), SHUTTLE_EXP63_BETA));
    *m_out = mv;
    __asm__("" : "+x"(xr), "+x"(*m_out));
    return xr;
}

static inline __m256i exp63_init_p_x4(__m256i xr, __m256i xrh)
{
    const __m256i c6_lo = _mm256_set1_epi64x(
        (long long)(SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE] & 0xFFFFFFFFu));
    const __m256i c6_hi = _mm256_set1_epi64x(
        (long long)(SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE] >> 32));
    const __m256i c5 = _mm256_set1_epi64x(
        (long long)SHUTTLE_EXP63_C[SHUTTLE_EXP63_DEGREE - 1]);
    __m256i hh = _mm256_mul_epu32(xrh, c6_hi);
    __m256i hl = _mm256_mul_epu32(xr, c6_hi);
    __m256i lh = _mm256_mul_epu32(xrh, c6_lo);
    __m256i p =
        _mm256_add_epi64(_mm256_add_epi64(hh, _mm256_srli_epi64(lh, 32)),
                         _mm256_add_epi64(_mm256_srli_epi64(hl, 32), c5));
    __asm__("" : "+x"(p));
    return p;
}

static inline __m256i exp63_horner_step_x4(__m256i p, __m256i xr,
                                           __m256i xrh, __m256i ck)
{
    __m256i ph = exp63_hi32_x4(p);
    __m256i lh = _mm256_mul_epu32(p, xrh);
    __m256i hh = _mm256_mul_epu32(ph, xrh);
    __m256i hl = _mm256_mul_epu32(ph, xr);
    __m256i s0 = _mm256_add_epi64(hh, _mm256_srli_epi64(lh, 32));
    __m256i s1 = _mm256_add_epi64(_mm256_srli_epi64(hl, 32), ck);
    p = _mm256_add_epi64(s0, s1);
    __asm__("" : "+x"(p));
    return p;
}

#    define EXP63_TAB_LO(i) ((int)(uint32_t)SHUTTLE_EXP63_T[i])
#    define EXP63_TAB_HI(i) ((int)(uint32_t)(SHUTTLE_EXP63_T[i] >> 32))

static inline void exp63_final_pair_avx2(__m256i *tv_ev, __m256i *tv_od,
                                         __m256i p_ev, __m256i p_od,
                                         __m256i m_ev_od, __m256i tab_lo0,
                                         __m256i tab_lo1, __m256i tab_hi0,
                                         __m256i tab_hi1)
{
    const __m256i mask4_64 = _mm256_set1_epi64x(0xF);
    __m256i sel = _mm256_slli_epi32(m_ev_od, 28);
    __m256i tlo = pool_blend_epi32(
        _mm256_permutevar8x32_epi32(tab_lo0, m_ev_od),
        _mm256_permutevar8x32_epi32(tab_lo1, m_ev_od), sel);
    __m256i thi = pool_blend_epi32(
        _mm256_permutevar8x32_epi32(tab_hi0, m_ev_od),
        _mm256_permutevar8x32_epi32(tab_hi1, m_ev_od), sel);
    __m256i n_raw = _mm256_srli_epi32(m_ev_od, 4);
    __m256i w_ev = exp63_mulh3_x4(p_ev, exp63_hi32_x4(p_ev), tlo, thi);
    __m256i w_od = exp63_mulh3_x4(p_od, exp63_hi32_x4(p_od),
                                  exp63_hi32_x4(tlo), exp63_hi32_x4(thi));
    *tv_ev = _mm256_srlv_epi64(_mm256_add_epi64(w_ev, w_ev),
                               _mm256_and_si256(n_raw, mask4_64));
    *tv_od = _mm256_srlv_epi64(
        _mm256_add_epi64(w_od, w_od),
        _mm256_and_si256(_mm256_srli_epi64(n_raw, 32), mask4_64));
}

/* Evaluate 16 Q63 thresholds in even/odd qword lane order:
 *   *tv0 = [thr0, thr2, thr4, thr6],
 *   *tv1 = [thr1, thr3, thr5, thr7],
 *   *tv2 = [thr8, thr10, thr12, thr14],
 *   *tv3 = [thr9, thr11, thr13, thr15].
 * Pairs (m0, m1) and (m2, m3) inside one YMM `mpk` so each pair shares one
 * 8-lane SHUTTLE_EXP63_T lookup, while keeping the 5-step Horner loop free
 * of `mpk` and table constants (13 live YMMs, zero loop spills). */
SAMPLER_INLINE void exp63_eo16_avx2(__m256i *tv0, __m256i *tv1,
                                    __m256i *tv2, __m256i *tv3,
                                    __m256i xv0_7, __m256i yv0_7,
                                    __m256i xv8_15, __m256i yv8_15)
{
    __m256i xr0, xr1, xr2, xr3, xrh0, xrh1, xrh2, xrh3;
    __m256i p0, p1, p2, p3, mpk;
    int k;

    {
        __m256i sum0 =
            _mm256_add_epi32(yv0_7, _mm256_slli_epi32(xv0_7, 9));
        __m256i sum1 =
            _mm256_add_epi32(yv8_15, _mm256_slli_epi32(xv8_15, 9));
        __m256i m0, m1, m2, m3, m01, m23;
        xr0 = exp63_header_x4(yv0_7, sum0, &m0);
        xr1 = exp63_header_x4(_mm256_srli_epi64(yv0_7, 32),
                              _mm256_srli_epi64(sum0, 32), &m1);
        m01 = _mm256_or_si256(m0, _mm256_slli_epi64(m1, 32));
        __asm__("" : "+x"(m01));
        xr2 = exp63_header_x4(yv8_15, sum1, &m2);
        xr3 = exp63_header_x4(_mm256_srli_epi64(yv8_15, 32),
                              _mm256_srli_epi64(sum1, 32), &m3);
        m23 = _mm256_or_si256(_mm256_slli_epi64(m2, 16),
                              _mm256_slli_epi64(m3, 48));
        mpk = _mm256_or_si256(m01, m23);
        __asm__("" : "+x"(mpk));
    }

    xrh0 = exp63_hi32_x4(xr0);
    xrh1 = exp63_hi32_x4(xr1);
    xrh2 = exp63_hi32_x4(xr2);
    xrh3 = exp63_hi32_x4(xr3);

    p0 = exp63_init_p_x4(xr0, xrh0);
    p1 = exp63_init_p_x4(xr1, xrh1);
    p2 = exp63_init_p_x4(xr2, xrh2);
    p3 = exp63_init_p_x4(xr3, xrh3);

#    if defined(__GNUC__) && !defined(__clang__)
#        pragma GCC unroll 1
#    endif
    for (k = SHUTTLE_EXP63_DEGREE - 2; k >= 0; k--) {
        const __m256i ck =
            _mm256_set1_epi64x((long long)SHUTTLE_EXP63_C[k]);
        p0 = exp63_horner_step_x4(p0, xr0, xrh0, ck);
        p1 = exp63_horner_step_x4(p1, xr1, xrh1, ck);
        p2 = exp63_horner_step_x4(p2, xr2, xrh2, ck);
        p3 = exp63_horner_step_x4(p3, xr3, xrh3, ck);
    }

    {
        __m256i tab_lo0 = _mm256_setr_epi32(
            EXP63_TAB_LO(0), EXP63_TAB_LO(1), EXP63_TAB_LO(2),
            EXP63_TAB_LO(3), EXP63_TAB_LO(4), EXP63_TAB_LO(5),
            EXP63_TAB_LO(6), EXP63_TAB_LO(7));
        __m256i tab_lo1 = _mm256_setr_epi32(
            EXP63_TAB_LO(8), EXP63_TAB_LO(9), EXP63_TAB_LO(10),
            EXP63_TAB_LO(11), EXP63_TAB_LO(12), EXP63_TAB_LO(13),
            EXP63_TAB_LO(14), EXP63_TAB_LO(15));
        __m256i tab_hi0 = _mm256_setr_epi32(
            EXP63_TAB_HI(0), EXP63_TAB_HI(1), EXP63_TAB_HI(2),
            EXP63_TAB_HI(3), EXP63_TAB_HI(4), EXP63_TAB_HI(5),
            EXP63_TAB_HI(6), EXP63_TAB_HI(7));
        __m256i tab_hi1 = _mm256_setr_epi32(
            EXP63_TAB_HI(8), EXP63_TAB_HI(9), EXP63_TAB_HI(10),
            EXP63_TAB_HI(11), EXP63_TAB_HI(12), EXP63_TAB_HI(13),
            EXP63_TAB_HI(14), EXP63_TAB_HI(15));
        __asm__(""
                : "+x"(tab_lo0), "+x"(tab_lo1), "+x"(tab_hi0),
                  "+x"(tab_hi1));

        exp63_final_pair_avx2(tv0, tv1, p0, p1, mpk, tab_lo0, tab_lo1,
                              tab_hi0, tab_hi1);
        exp63_final_pair_avx2(tv2, tv3, p2, p3, _mm256_srli_epi32(mpk, 16),
                              tab_lo0, tab_lo1, tab_hi0, tab_hi1);
    }
}

SAMPLER_INLINE void exp63_vec16_avx2(uint64_t *thr, const int32_t *x,
                                     const uint8_t *y)
{
    __m256i tv0, tv1, tv2, tv3;
    __m256i yv0 =
        _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)y));
    __m256i yv1 =
        _mm256_cvtepu8_epi32(_mm_loadl_epi64((const __m128i *)(y + 8)));
    __m256i u0, u1, u2, u3;
    exp63_eo16_avx2(&tv0, &tv1, &tv2, &tv3,
                    _mm256_loadu_si256((const __m256i *)(x + 0)), yv0,
                    _mm256_loadu_si256((const __m256i *)(x + 8)), yv1);
    u0 = _mm256_unpacklo_epi64(tv0, tv1);
    u1 = _mm256_unpackhi_epi64(tv0, tv1);
    u2 = _mm256_unpacklo_epi64(tv2, tv3);
    u3 = _mm256_unpackhi_epi64(tv2, tv3);
    _mm256_storeu_si256((__m256i *)(thr + 0),
                        _mm256_permute2x128_si256(u0, u1, 0x20));
    _mm256_storeu_si256((__m256i *)(thr + 4),
                        _mm256_permute2x128_si256(u0, u1, 0x31));
    _mm256_storeu_si256((__m256i *)(thr + 8),
                        _mm256_permute2x128_si256(u2, u3, 0x20));
    _mm256_storeu_si256((__m256i *)(thr + 12),
                        _mm256_permute2x128_si256(u2, u3, 0x31));
}

#    undef EXP63_TAB_LO
#    undef EXP63_TAB_HI

/* Pack 16 candidate magnitudes (x << 8) | y into signed int16_t lanes
 * (0 <= x <= 36, 0 <= y <= 255 => 0 <= cand <= 9471 < 32768). */
static inline __m256i pack16_cand_avx2(__m256i xv0, __m256i xv1,
                                       const uint8_t *yp)
{
    __m256i x16 =
        _mm256_permute4x64_epi64(_mm256_packs_epi32(xv0, xv1), 0xD8);
    __m256i y16 =
        _mm256_cvtepu8_epi16(_mm_loadu_si128((const __m128i *)yp));
    return _mm256_or_si256(_mm256_slli_epi16(x16, 8), y16);
}

/* Stage-1 8-lane int16_t compaction inside each 128-bit half of c01 and
 * c23 using only register permutes: each 4-bit nibble of `accept` selects
 * its 4-byte base-offset word from a 2-YMM register LUT via vpermd,
 * vpshufb compacts every 4-element half-lane and zeroes unused slots, and
 * vpaddusb(d, 0x78) + vpshufb merges adjacent 4-element half-lanes. */
static inline void pack32_lanes8_avx2(__m256i *p01, __m256i *p23,
                                      __m256i c01, __m256i c23,
                                      uint32_t accept, __m256i iota32)
{
    const __m256i lut4[2] = {
        _mm256_setr_epi32((int)0x80808080u, (int)0x80808000u,
                          (int)0x80808002u, (int)0x80800200u,
                          (int)0x80808004u, (int)0x80800400u,
                          (int)0x80800402u, (int)0x80040200u),
        _mm256_setr_epi32((int)0x80808006u, (int)0x80800600u,
                          (int)0x80800602u, (int)0x80060200u,
                          (int)0x80800604u, (int)0x80060400u,
                          (int)0x80060402u, (int)0x06040200u)};
    const __m256i pop_lut =
        _mm256_setr_epi8(0, 2, 2, 4, 2, 4, 4, 6, 2, 4, 4, 6, 4, 6, 6, 8, 0,
                         2, 2, 4, 2, 4, 4, 6, 2, 4, 4, 6, 4, 6, 6, 8);
    const __m256i sh4 = _mm256_setr_epi32(0, 4, 8, 12, 16, 20, 24, 28);
    const __m256i odd8 = _mm256_setr_epi32(0, 0x08080808, 0, 0x08080808, 0,
                                           0x08080808, 0, 0x08080808);
    const __m256i hi_byte = _mm256_set1_epi16(0x0100);
    const __m256i mask_lo64 = _mm256_setr_epi64x(-1, 0, -1, 0);
    const __m256i x78 = _mm256_set1_epi8(0x78);
    const __m256i zero = _mm256_setzero_si256();
    __m256i iota16 = _mm256_permute4x64_epi64(iota32, 0x44);
    __m256i nib8 = _mm256_and_si256(
        _mm256_srlv_epi32(_mm256_set1_epi32((int)accept), sh4),
        _mm256_set1_epi32(0xF));
    __m256i ev_all = _mm256_add_epi8(pool_perm16_epi32(lut4, nib8), odd8);
    __m256i u01 = _mm256_cvtepu8_epi16(_mm256_castsi256_si128(ev_all));
    __m256i u23 =
        _mm256_cvtepu8_epi16(_mm256_extracti128_si256(ev_all, 1));
    __m256i q01 = _mm256_shuffle_epi8(
        c01,
        _mm256_or_si256(_mm256_or_si256(u01, _mm256_slli_epi16(u01, 8)),
                        hi_byte));
    __m256i q23 = _mm256_shuffle_epi8(
        c23,
        _mm256_or_si256(_mm256_or_si256(u23, _mm256_slli_epi16(u23, 8)),
                        hi_byte));
    __m256i pop4 = _mm256_shuffle_epi8(pop_lut, nib8);
    __m256i ce01 =
        _mm256_shuffle_epi8(_mm256_permute4x64_epi64(pop4, 0x50), zero);
    __m256i ce23 =
        _mm256_shuffle_epi8(_mm256_permute4x64_epi64(pop4, 0xFA), zero);

    *p01 = _mm256_or_si256(
        _mm256_and_si256(q01, mask_lo64),
        _mm256_shuffle_epi8(
            q01, _mm256_adds_epu8(_mm256_sub_epi8(iota16, ce01), x78)));
    *p23 = _mm256_or_si256(
        _mm256_and_si256(q23, mask_lo64),
        _mm256_shuffle_epi8(
            q23, _mm256_adds_epu8(_mm256_sub_epi8(iota16, ce23), x78)));
}

/* Finish a 4-group byte-plane transpose: each qg holds
 * [B0(8g..8g+3), B1(..), B2(..), B3(..) | B0(8g+4..8g+7), B1(..), B2(..),
 * B3(..)] and outputs b0..b3 hold bytes 0..3 across all 32 lanes in order
 * 0..31. */
static inline void finish_planes4_avx2(__m256i q0, __m256i q1, __m256i q2,
                                       __m256i q3, __m256i *b0,
                                       __m256i *b1, __m256i *b2,
                                       __m256i *b3)
{
    __m256i p0 = _mm256_permute2x128_si256(q0, q2, 0x20);
    __m256i p1 = _mm256_permute2x128_si256(q0, q2, 0x31);
    __m256i p2 = _mm256_permute2x128_si256(q1, q3, 0x20);
    __m256i p3 = _mm256_permute2x128_si256(q1, q3, 0x31);
    __m256i r0 = _mm256_unpacklo_epi32(p0, p1);
    __m256i r1 = _mm256_unpackhi_epi32(p0, p1);
    __m256i r2 = _mm256_unpacklo_epi32(p2, p3);
    __m256i r3 = _mm256_unpackhi_epi32(p2, p3);
    *b0 = _mm256_unpacklo_epi64(r0, r2);
    *b1 = _mm256_unpackhi_epi64(r0, r2);
    *b2 = _mm256_unpacklo_epi64(r1, r3);
    *b3 = _mm256_unpackhi_epi64(r1, r3);
}

/* Pair even/odd 4-qword threshold vectors tv_ev = [t0, t2 | t4, t6] and
 * tv_od = [t1, t3 | t5, t7] into grouped low-dword (ql) and high-dword
 * (qh) byte vectors ready for finish_planes4_avx2. */
static inline void split_eo_qwords_avx2(__m256i tv_ev, __m256i tv_od,
                                        __m256i *ql, __m256i *qh)
{
    __m256i u_lo = _mm256_unpacklo_epi8(tv_ev, tv_od);
    __m256i u_hi = _mm256_unpackhi_epi8(tv_ev, tv_od);
    *ql = _mm256_unpacklo_epi16(u_lo, u_hi);
    *qh = _mm256_unpackhi_epi16(u_lo, u_hi);
}

/* Split 8 contiguous uint64_t thresholds thr[0..7] into grouped low-dword
 * (ql) and high-dword (qh) byte vectors ready for finish_planes4_avx2. */
static inline void split_contig_qwords_avx2(const uint64_t *src,
                                            __m256i *ql, __m256i *qh)
{
    const __m256i sh8 = _mm256_setr_epi8(
        0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15, 0, 8, 1, 9,
        2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15);
    __m256i va = _mm256_loadu_si256((const __m256i *)(src + 0));
    __m256i vb = _mm256_loadu_si256((const __m256i *)(src + 4));
    __m256i u_lo =
        _mm256_shuffle_epi8(_mm256_permute2x128_si256(va, vb, 0x20), sh8);
    __m256i u_hi =
        _mm256_shuffle_epi8(_mm256_permute2x128_si256(va, vb, 0x31), sh8);
    *ql = _mm256_unpacklo_epi16(u_lo, u_hi);
    *qh = _mm256_unpackhi_epi16(u_lo, u_hi);
}

/* Resolve 32 zero-fold pool draws across zbyte (0xFF where z_j == 0, 0x00
 * otherwise) in a single 32-byte pass using one 16-byte vpshufb lookup
 * over pool->fw32; returns 32-bit mask (z_j == 0 && fold_j == 1). */
static inline uint32_t fold32_eval_avx2(__m256i zbyte,
                                        const gauss_pool *pool,
                                        uint32_t *z0_out,
                                        uint32_t *exf_out)
{
    const __m256i bit_lut =
        _mm256_setr_epi8(1, 2, 4, 8, 16, 32, 64, (char)0x80u, 1, 2, 4, 8,
                         16, 32, 64, (char)0x80u, 1, 2, 4, 8, 16, 32, 64,
                         (char)0x80u, 1, 2, 4, 8, 16, 32, 64, (char)0x80u);
    const __m256i f_tbl = _mm256_broadcastsi128_si256(
        _mm_loadu_si128((const __m128i *)pool->fw32));
    __m256i idx32 = prefix_indices32_epi8(zbyte, pool->cnt_f);
    __m256i ge_lim = _mm256_cmpeq_epi8(
        _mm256_max_epu8(idx32,
                        _mm256_set1_epi8((char)SAMPLE_Y_POOL_F_BITS)),
        idx32);
    __m256i ex = _mm256_and_si256(zbyte, ge_lim);
    __m256i bidx = _mm256_and_si256(_mm256_srli_epi16(idx32, 3),
                                    _mm256_set1_epi8(15));
    __m256i fbyte = _mm256_shuffle_epi8(f_tbl, bidx);
    __m256i bmask = _mm256_shuffle_epi8(bit_lut, idx32);
    __m256i hit = _mm256_cmpeq_epi8(_mm256_and_si256(fbyte, bmask), bmask);
    __m256i zf = _mm256_andnot_si256(ex, _mm256_and_si256(zbyte, hit));

    *z0_out = (uint32_t)_mm256_movemask_epi8(zbyte);
    *exf_out = (uint32_t)_mm256_movemask_epi8(ex);
    return (uint32_t)_mm256_movemask_epi8(zf);
}

/* 32-lane Q63 Bernoulli evaluation U = (u_h << 55) | w_t <_u thr63 using
 * two block-outer vpshufb passes (planes 0..3 then planes 4..6) with
 * vpaddusb window controls and unsigned vpmaxub/vpcmpeqb borrow folding,
 * keeping peak YMM live count <= 13 (zero stack spills, zero gathers). */
#    if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#    endif
static uint32_t
bernoulli32_avx2(const __m256i ql[4], __m256i qh0, __m256i qh1,
                 __m256i qh2, __m256i qh3, __m256i uh32,
                 const gauss_pool *pool, uint32_t *eq_out,
                 uint32_t *ex_out)
{
    const int nblk = SAMPLE_Y_POOL_T_STRIDE / 16;
    const __m256i zero = _mm256_setzero_si256();
    const __m256i x70 = _mm256_set1_epi8(0x70);
    const __m256i x10 = _mm256_set1_epi8(0x10);
    __m256i tb0, tb1, tb2, tb3, tb4, tb5, tb6, tb7;
    __m256i wb0, wb1, wb2, wb3, wb4, wb5, wb6;
    __m256i d, ge;
    uint32_t eq_bits, lt_hi_bits, ge_low_bits;
    int blk;

    finish_planes4_avx2(qh0, qh1, qh2, qh3, &tb4, &tb5, &tb6, &tb7);
    {
        __m256i y0_mask = _mm256_cmpgt_epi8(zero, tb7);
        __m256i thi8 =
            _mm256_or_si256(_mm256_add_epi8(tb7, tb7),
                            _mm256_and_si256(_mm256_srli_epi16(tb6, 7),
                                             _mm256_set1_epi8(1)));
        __m256i eq32 =
            _mm256_andnot_si256(y0_mask, _mm256_cmpeq_epi8(uh32, thi8));
        __m256i ge_hi =
            _mm256_cmpeq_epi8(_mm256_max_epu8(uh32, thi8), uh32);
        __m256i idx32 = prefix_indices32_epi8(eq32, pool->cnt_t);
        __m256i ex32 = _mm256_and_si256(
            eq32,
            _mm256_cmpeq_epi8(
                _mm256_max_epu8(
                    idx32, _mm256_set1_epi8((char)SAMPLE_Y_POOL_T_WORDS)),
                idx32));
        tb6 = _mm256_and_si256(tb6, _mm256_set1_epi8(0x7F));
        eq_bits = (uint32_t)_mm256_movemask_epi8(eq32);
        lt_hi_bits = (uint32_t)_mm256_movemask_epi8(y0_mask) |
                     ~(uint32_t)_mm256_movemask_epi8(ge_hi);
        *eq_out = eq_bits;
        *ex_out = (uint32_t)_mm256_movemask_epi8(ex32);
        d = _mm256_or_si256(idx32, ex32);
    }

    {
        __m256i ctrl = _mm256_adds_epu8(d, x70);
        d = _mm256_sub_epi8(d, x10);
        wb0 = _mm256_shuffle_epi8(
            _mm256_broadcastsi128_si256(
                _mm_loadu_si128((const __m128i *)(pool->t_plane[0]))),
            ctrl);
        wb1 = _mm256_shuffle_epi8(
            _mm256_broadcastsi128_si256(
                _mm_loadu_si128((const __m128i *)(pool->t_plane[1]))),
            ctrl);
        wb2 = _mm256_shuffle_epi8(
            _mm256_broadcastsi128_si256(
                _mm_loadu_si128((const __m128i *)(pool->t_plane[2]))),
            ctrl);
        wb3 = _mm256_shuffle_epi8(
            _mm256_broadcastsi128_si256(
                _mm_loadu_si128((const __m128i *)(pool->t_plane[3]))),
            ctrl);
        for (blk = 1; blk < nblk; blk++) {
            ctrl = _mm256_adds_epu8(d, x70);
            d = _mm256_sub_epi8(d, x10);
            wb0 = _mm256_or_si256(
                wb0,
                _mm256_shuffle_epi8(
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(
                        (const __m128i *)(pool->t_plane[0] + 16 * blk))),
                    ctrl));
            wb1 = _mm256_or_si256(
                wb1,
                _mm256_shuffle_epi8(
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(
                        (const __m128i *)(pool->t_plane[1] + 16 * blk))),
                    ctrl));
            wb2 = _mm256_or_si256(
                wb2,
                _mm256_shuffle_epi8(
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(
                        (const __m128i *)(pool->t_plane[2] + 16 * blk))),
                    ctrl));
            wb3 = _mm256_or_si256(
                wb3,
                _mm256_shuffle_epi8(
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(
                        (const __m128i *)(pool->t_plane[3] + 16 * blk))),
                    ctrl));
            __asm__("" : "+x"(wb0), "+x"(wb1), "+x"(wb2), "+x"(wb3));
        }
    }

    finish_planes4_avx2(ql[0], ql[1], ql[2], ql[3], &tb0, &tb1, &tb2,
                        &tb3);
    ge = _mm256_cmpeq_epi8(_mm256_max_epu8(wb0, tb0), wb0);
#    define BERN_FOLD_GE(wb_reg, tb_reg)                             \
        do {                                                         \
            __m256i ge_b_ = _mm256_cmpeq_epi8(                       \
                _mm256_max_epu8((wb_reg), (tb_reg)), (wb_reg));      \
            __m256i eq_b_ = _mm256_cmpeq_epi8((wb_reg), (tb_reg));   \
            ge = _mm256_andnot_si256(_mm256_andnot_si256(ge, eq_b_), \
                                     ge_b_);                         \
        } while (0)
    BERN_FOLD_GE(wb1, tb1);
    BERN_FOLD_GE(wb2, tb2);
    BERN_FOLD_GE(wb3, tb3);
    __asm__("" : "+x"(ge));

    d = _mm256_add_epi8(d, _mm256_set1_epi8((char)(16 * nblk)));
    {
        __m256i ctrl = _mm256_adds_epu8(d, x70);
        d = _mm256_sub_epi8(d, x10);
        wb4 = _mm256_shuffle_epi8(
            _mm256_broadcastsi128_si256(
                _mm_loadu_si128((const __m128i *)(pool->t_plane[4]))),
            ctrl);
        wb5 = _mm256_shuffle_epi8(
            _mm256_broadcastsi128_si256(
                _mm_loadu_si128((const __m128i *)(pool->t_plane[5]))),
            ctrl);
        wb6 = _mm256_shuffle_epi8(
            _mm256_broadcastsi128_si256(
                _mm_loadu_si128((const __m128i *)(pool->t_plane[6]))),
            ctrl);
        for (blk = 1; blk < nblk; blk++) {
            ctrl = _mm256_adds_epu8(d, x70);
            d = _mm256_sub_epi8(d, x10);
            wb4 = _mm256_or_si256(
                wb4,
                _mm256_shuffle_epi8(
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(
                        (const __m128i *)(pool->t_plane[4] + 16 * blk))),
                    ctrl));
            wb5 = _mm256_or_si256(
                wb5,
                _mm256_shuffle_epi8(
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(
                        (const __m128i *)(pool->t_plane[5] + 16 * blk))),
                    ctrl));
            wb6 = _mm256_or_si256(
                wb6,
                _mm256_shuffle_epi8(
                    _mm256_broadcastsi128_si256(_mm_loadu_si128(
                        (const __m128i *)(pool->t_plane[6] + 16 * blk))),
                    ctrl));
            __asm__("" : "+x"(wb4), "+x"(wb5), "+x"(wb6));
        }
    }
    BERN_FOLD_GE(wb4, tb4);
    BERN_FOLD_GE(wb5, tb5);
    BERN_FOLD_GE(wb6, tb6);
#    undef BERN_FOLD_GE

    ge_low_bits = (uint32_t)_mm256_movemask_epi8(ge);
    return lt_hi_bits | (eq_bits & ~ge_low_bits);
}

/* Compact up to 32 accepted int16_t magnitudes across two YMM registers
 * using vpshufb window selection: for any byte offset d in [-32, 63],
 * vpaddusb(d, 0x70) maps d in [0, 15] to 0x70|d (bit 7 == 0, low 4 bits
 * == d) and saturates/shifts all d outside [0, 15] to >= 0x80 (bit 7 == 1,
 * zeroed by vpshufb). */
SAMPLER_INLINE int gauss_pack_emit16_avx2(
    int32_t *r, size_t *coefcnt, size_t len, __m256i c01, __m256i c23,
    uint32_t accept, uint32_t z0b, uint32_t exfb, uint32_t eqb,
    uint32_t exb, const uint8_t *signs, gauss_pool *pool)
{
    const __m256i iota32 = _mm256_setr_epi8(
        0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18,
        19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31);
    const __m256i x70 = _mm256_set1_epi8(0x70);
    const __m256i x10 = _mm256_set1_epi8(0x10);
    const __m256i x20 = _mm256_set1_epi8(0x20);
    const __m256i bit16 =
        _mm256_setr_epi16(1 << 0, 1 << 1, 1 << 2, 1 << 3, 1 << 4, 1 << 5,
                          1 << 6, 1 << 7, 1 << 8, 1 << 9, 1 << 10, 1 << 11,
                          1 << 12, 1 << 13, 1 << 14, (short)(1u << 15));
    const __m256i one16 = _mm256_set1_epi16(1);
    size_t need = len - *coefcnt;
    unsigned naccept = popcnt32_u32(accept);
    unsigned consumed, nwritten;
    uint32_t cmask, sw;
    unsigned n0_2, n2_2, n01_2;
    __m256i p01, p23, a01, b23, b_lo, b_hi, d_lo, out_lo, out_hi;
    __m256i sgn_lo, sgn_hi, o0, o1, o2, o3;
    int32_t *dst;

    /* Per-minibatch accept count is independent of accepted magnitudes. */
    SHUTTLE_CT_DECLASSIFY(&naccept, sizeof(naccept));
    consumed = GAUSS_BATCH;
    nwritten = naccept;

    if ((size_t)naccept >= need) {
        consumed = ct_select_nth_bit_u32(accept, (unsigned)need) + 1u;
        nwritten = (unsigned)need;
    }
    cmask = (uint32_t)((UINT64_C(1) << consumed) - 1u);
    pool->cnt_f += popcnt32_u32(z0b & cmask);
    pool->cnt_t += popcnt32_u32(eqb & cmask);
    pool->exhausted |= 1u ^ ct_is_zero_u32((exfb | exb) & cmask);

    pack32_lanes8_avx2(&p01, &p23, c01, c23, accept, iota32);

    n0_2 = 2u * popcnt32_u32(accept & 0xFFu);
    n2_2 = 2u * popcnt32_u32((accept >> 16) & 0xFFu);
    a01 = _mm256_or_si256(
        _mm256_zextsi128_si256(_mm256_castsi256_si128(p01)),
        _mm256_shuffle_epi8(
            _mm256_permute4x64_epi64(p01, 0xEE),
            _mm256_adds_epu8(
                _mm256_sub_epi8(iota32, _mm256_set1_epi8((char)n0_2)),
                x70)));
    b23 = _mm256_or_si256(
        _mm256_zextsi128_si256(_mm256_castsi256_si128(p23)),
        _mm256_shuffle_epi8(
            _mm256_permute4x64_epi64(p23, 0xEE),
            _mm256_adds_epu8(
                _mm256_sub_epi8(iota32, _mm256_set1_epi8((char)n2_2)),
                x70)));

    n01_2 = 2u * popcnt32_u32(accept & 0xFFFFu);
    d_lo = _mm256_sub_epi8(iota32, _mm256_set1_epi8((char)n01_2));
    b_lo = _mm256_permute4x64_epi64(b23, 0x44);
    b_hi = _mm256_permute4x64_epi64(b23, 0xEE);
    out_lo = _mm256_or_si256(
        a01,
        _mm256_or_si256(
            _mm256_shuffle_epi8(b_lo, _mm256_adds_epu8(d_lo, x70)),
            _mm256_shuffle_epi8(
                b_hi, _mm256_adds_epu8(_mm256_sub_epi8(d_lo, x10), x70))));
    out_hi = _mm256_or_si256(
        _mm256_shuffle_epi8(
            b_lo, _mm256_adds_epu8(_mm256_add_epi8(d_lo, x20), x70)),
        _mm256_shuffle_epi8(
            b_hi, _mm256_adds_epu8(_mm256_add_epi8(d_lo, x10), x70)));

    sw = (uint32_t)(load_le64(signs + (*coefcnt >> 3)) >> (*coefcnt & 7u));
    sgn_lo = _mm256_or_si256(
        _mm256_cmpeq_epi16(
            _mm256_and_si256(_mm256_set1_epi16((short)sw), bit16), bit16),
        one16);
    sgn_hi = _mm256_or_si256(
        _mm256_cmpeq_epi16(
            _mm256_and_si256(_mm256_set1_epi16((short)(sw >> 16)), bit16),
            bit16),
        one16);
    out_lo = _mm256_sign_epi16(out_lo, sgn_lo);
    out_hi = _mm256_sign_epi16(out_hi, sgn_hi);

    o0 = _mm256_cvtepi16_epi32(_mm256_castsi256_si128(out_lo));
    o1 = _mm256_cvtepi16_epi32(_mm256_extracti128_si256(out_lo, 1));
    o2 = _mm256_cvtepi16_epi32(_mm256_castsi256_si128(out_hi));
    o3 = _mm256_cvtepi16_epi32(_mm256_extracti128_si256(out_hi, 1));

    dst = r + *coefcnt;
    if (need >= GAUSS_BATCH) {
        _mm256_storeu_si256((__m256i *)(dst + 0), o0);
        _mm256_storeu_si256((__m256i *)(dst + 8), o1);
        _mm256_storeu_si256((__m256i *)(dst + 16), o2);
        _mm256_storeu_si256((__m256i *)(dst + 24), o3);
    } else {
        __m256i nw = _mm256_set1_epi32((int)nwritten);
        __m256i idx = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        const __m256i eight = _mm256_set1_epi32(8);
        size_t off;
        off = *coefcnt + 0;
        _mm256_maskstore_epi32(r + (off <= len ? off : len),
                               _mm256_cmpgt_epi32(nw, idx), o0);
        idx = _mm256_add_epi32(idx, eight);
        off = *coefcnt + 8;
        _mm256_maskstore_epi32(r + (off <= len ? off : len),
                               _mm256_cmpgt_epi32(nw, idx), o1);
        idx = _mm256_add_epi32(idx, eight);
        off = *coefcnt + 16;
        _mm256_maskstore_epi32(r + (off <= len ? off : len),
                               _mm256_cmpgt_epi32(nw, idx), o2);
        idx = _mm256_add_epi32(idx, eight);
        off = *coefcnt + 24;
        _mm256_maskstore_epi32(r + (off <= len ? off : len),
                               _mm256_cmpgt_epi32(nw, idx), o3);
    }
    *coefcnt += nwritten;
    return (int)consumed;
}

static inline int gauss_finalize_batch_avx2(
    int32_t *r, size_t *coefcnt, size_t len, const int32_t *x,
    const uint8_t *y, const uint64_t *thr, const uint8_t *rej,
    const uint8_t *signs, gauss_pool *pool)
{
    const __m256i zero = _mm256_setzero_si256();
    __m256i ql[4], qh0, qh1, qh2, qh3, c01, c23, zbyte;
    uint32_t z0b, exfb, zfold, eqb, exb, acc;

    split_contig_qwords_avx2(thr + 0, &ql[0], &qh0);
    split_contig_qwords_avx2(thr + 8, &ql[1], &qh1);
    split_contig_qwords_avx2(thr + 16, &ql[2], &qh2);
    split_contig_qwords_avx2(thr + 24, &ql[3], &qh3);
    acc = bernoulli32_avx2(ql, qh0, qh1, qh2, qh3,
                           _mm256_loadu_si256((const __m256i *)rej), pool,
                           &eqb, &exb);

    c01 = pack16_cand_avx2(_mm256_loadu_si256((const __m256i *)(x + 0)),
                           _mm256_loadu_si256((const __m256i *)(x + 8)),
                           y + 0);
    c23 = pack16_cand_avx2(_mm256_loadu_si256((const __m256i *)(x + 16)),
                           _mm256_loadu_si256((const __m256i *)(x + 24)),
                           y + 16);
    zbyte = _mm256_permute4x64_epi64(
        _mm256_packs_epi16(_mm256_cmpeq_epi16(c01, zero),
                           _mm256_cmpeq_epi16(c23, zero)),
        0xD8);
    zfold = fold32_eval_avx2(zbyte, pool, &z0b, &exfb);

    return gauss_pack_emit16_avx2(r, coefcnt, len, c01, c23, acc & ~zfold,
                                  z0b, exfb, eqb, exb, signs, pool);
}

/* Fused 32-candidate mini-batch kernel for non-profiling builds: keeps CDT
 * magnitudes, packed int16_t candidates, and Q63 thresholds in YMM
 * registers from prescan through 32-lane vpshufb Bernoulli evaluation and
 * 16-bit compaction, avoiding stack copies. */
static inline int gauss_minibatch_fused_avx2(int32_t *r, size_t *coefcnt,
                                             size_t len,
                                             const uint8_t *batch,
                                             const uint8_t *signs,
                                             gauss_pool *pool)
{
    const __m256i zero = _mm256_setzero_si256();
    const uint8_t *yp = batch + SAMPLE_Y_CDT_RAND_BYTES;
    const uint8_t *rej =
        batch + SAMPLE_Y_CDT_RAND_BYTES + SAMPLE_Y_Y_RAND_BYTES;
    __m256i x32 = sampler_sigma2_32_epi8_avx2(batch, pool);
    __m256i y32 = _mm256_loadu_si256((const __m256i *)yp);
    __m256i xp_d8 = _mm256_permute4x64_epi64(x32, 0xD8);
    __m256i yp_d8 = _mm256_permute4x64_epi64(y32, 0xD8);
    __m256i c01 = _mm256_unpacklo_epi8(yp_d8, xp_d8);
    __m256i c23 = _mm256_unpackhi_epi8(yp_d8, xp_d8);
    __m256i zbyte = _mm256_cmpeq_epi8(_mm256_or_si256(x32, y32), zero);
    uint8_t x_buf[32];
    __m256i ql[4], qh[4];
    uint32_t z0b, exfb, zfold, eqb, exb, acc;
    int half;

    _mm256_storeu_si256((__m256i *)x_buf, x32);
    zfold = fold32_eval_avx2(zbyte, pool, &z0b, &exfb);

#    if defined(__GNUC__) && !defined(__clang__)
#        pragma GCC unroll 1
#    endif
    for (half = 0; half < 2; half++) {
        __m128i xh = _mm_loadu_si128((const __m128i *)(x_buf + 16 * half));
        __m256i xv0 = _mm256_cvtepu8_epi32(xh);
        __m256i xv1 = _mm256_cvtepu8_epi32(_mm_srli_si128(xh, 8));
        __m256i yv0 = _mm256_cvtepu8_epi32(
            _mm_loadl_epi64((const __m128i *)(yp + 16 * half + 0)));
        __m256i yv1 = _mm256_cvtepu8_epi32(
            _mm_loadl_epi64((const __m128i *)(yp + 16 * half + 8)));
        __m256i tv0, tv1, tv2, tv3;
        exp63_eo16_avx2(&tv0, &tv1, &tv2, &tv3, xv0, yv0, xv1, yv1);
        split_eo_qwords_avx2(tv0, tv1, &ql[2 * half + 0],
                             &qh[2 * half + 0]);
        split_eo_qwords_avx2(tv2, tv3, &ql[2 * half + 1],
                             &qh[2 * half + 1]);
    }
    _mm256_storeu_si256((__m256i *)x_buf, zero);
    __asm__ volatile("" : : "r"(x_buf) : "memory");

    acc = bernoulli32_avx2(ql, qh[0], qh[1], qh[2], qh[3],
                           _mm256_loadu_si256((const __m256i *)rej), pool,
                           &eqb, &exb);

    return gauss_pack_emit16_avx2(r, coefcnt, len, c01, c23, acc & ~zfold,
                                  z0b, exfb, eqb, exb, signs, pool);
}
#endif /* SHUTTLE_SAMPLER_Y_AVX2 */

void sampler_thresh63_batch(uint64_t *thr, const int32_t *x,
                            const uint8_t *y)
{
#if defined(SHUTTLE_SAMPLER_Y_AVX2)
    {
        int half;
#    if defined(__GNUC__) && !defined(__clang__)
#        pragma GCC unroll 1
#    endif
        for (half = 0; half < 2; half++) {
            exp63_vec16_avx2(thr + 16 * half, x + 16 * half,
                             y + 16 * half);
        }
    }
#else
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        thr[j] = shuttle_exp63_thr((uint32_t)x[j], (uint32_t)y[j]);
    }
#endif
}

int gauss_finalize(int32_t *out, uint32_t x, uint32_t y, uint64_t thr63,
                   uint32_t u_h, uint64_t tail_lo, uint32_t fold_bit,
                   uint32_t sign_bit)
{
    const uint64_t tmask = (UINT64_C(1) << SAMPLE_Y_TAIL_POOL_BITS) - 1u;
    int32_t cand = (int32_t)((x << 8) | (y & 0xFFu));
    uint64_t u = ((uint64_t)(u_h & 0xFFu) << SAMPLE_Y_TAIL_POOL_BITS) |
                 (tail_lo & tmask);
    uint32_t accept = ct_lt_u64(u, thr63); /* ct: no branch */
    uint32_t z0 = ct_is_zero_u32((uint32_t)cand);
    uint32_t keep =
        accept & (1u ^ (z0 & (fold_bit & 1u)));       /* ct: no branch */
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
            uint32_t uh = (uint32_t)rej[j];
            uint32_t z0 = ct_is_zero_u32((uint32_t)x[j] | (uint32_t)y[j]);
            uint32_t fidx = pool_take(&pool->cnt_f, &pool->exhausted, z0,
                                      SAMPLE_Y_POOL_F_BITS);
            uint32_t fold =
                pool_select_bit(pool->f, SAMPLE_Y_POOL_F_WORDS, fidx);
            uint32_t amb = tail_ambiguous(uh, thr[j]);
            uint32_t idx = pool_take(&pool->cnt_t, &pool->exhausted, amb,
                                     SAMPLE_Y_POOL_T_WORDS);
            uint64_t tail_lo =
                pool_select_u64(pool->t, SAMPLE_Y_POOL_T_WORDS, idx);
            uint32_t sgn =
                (uint32_t)(signs[*coefcnt >> 3] >> (*coefcnt & 7u)) & 1u;
            int32_t val;
            int keep = gauss_finalize(&val, (uint32_t)x[j], (uint32_t)y[j],
                                      thr[j], uh, tail_lo, fold, sgn);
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
