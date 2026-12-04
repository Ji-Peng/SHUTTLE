/*
 * sampler.c -- 96-bit reverse-CDT (RCDT) discrete-Gaussian base sampler
 *              (AVX-512 FORK).
 *
 * =========================================================================
 *  What this is
 * =========================================================================
 * This is the AVX-512 fork of ref/sampler.c.  It is BYTE-EXACT to the
 * scalar reference: the public `cdt_scan96` writes the IDENTICAL `batch`
 * int32 magnitudes the scalar oracle writes for the same grouped PRNG
 * buffer, so `make check-kat` reproduces the EXACT ref NGCC/SHA3 hashes.
 * Only the INSTRUCTION SELECTION inside the RCDT scan changes (a 16-way
 * SIMD borrow chain instead of a per-sample scalar loop); the consumed
 * bytes, the table, the borrow-fold arithmetic and the output values are
 * all unchanged.
 *
 * The scalar body below (`cdt_scan96_scalar`, `sampler_sigma2`,
 * `noise_magnitude_batch`, `gauss_finalize`) is copied VERBATIM from
 * ref/sampler.c (the KAT oracle).  Under -DUSE_AVX512_SAMPLER the public
 * entry point `cdt_scan96` dispatches the 16-sample-aligned bulk through
 * the AVX-512 kernel `cdt_scan96_avx512` and finishes any `batch % 16`
 * remainder with the scalar loop (in practice GAUSS_BATCH == NOISE_BATCH
 * == 32, an exact 2x 16-sample tiling, so the scalar tail never runs for
 * the production mini-batches -- it exists only for
 * completeness/robustness).  When USE_AVX512_SAMPLER is NOT defined the
 * file is bit-for-bit the scalar ref.
 *
 * =========================================================================
 *  The AVX-512 SIMD scan (cdt_scan96_avx512) -- why it is byte-exact
 * =========================================================================
 * The scan replaced is the per-sample scalar loop in cdt_scan96_scalar.
 * For each sample s the scalar code reads three 32-bit limbs at the
 * grouped byte offsets group*96 + lane*4 + {0,32,64} (group = s>>3, lane =
 * s&7) and counts z = #{ i : v <_u Z[i] } via the borrow-FOLD chain
 * b0=[v0<Z0], b1=[v1<Z1+b0], b2=[v2<Z2+b1].
 *
 * In the grouped layout the 8 lanes of one group hold their v0 limbs in
 * the contiguous 32 bytes at group*96+0, their v1 limbs at group*96+32 and
 * their v2 limbs at group*96+64.  TWO consecutive groups (192 bytes) thus
 * hold their 16 v0 limbs at bytes {0..31, 96..127}, etc.  The AVX-512
 * kernel processes those 16 lanes per call by loading the two 32-byte v0
 * halves into one 64-byte __m512i (the SIMD lane l = scalar sample
 * 2*group*8 + l for l<8, and (2*group+1)*8 + (l-8) for l>=8), running ONE
 * 16-lane borrow chain.  This is exactly the validated kernel
 * `avx512_count16` exercised by the basesampler demo (5e5-case
 * fuzz with eq/0xFFFFFFFF corners: 0 mismatches vs the scalar eq|lt
 * reference; the mask31-drop variant).
 *
 * Unlike AVX2 (which has no unsigned 32-bit compare and must flip to the
 * signed domain), AVX-512 has a NATIVE unsigned compare `vpcmpltud`
 * (_mm512_cmplt_epu32_mask).  So NO flip is needed: the table Z is loaded
 * UNFLIPPED, v is loaded UNFLIPPED, and the borrow is folded into the
 * threshold limb as a MASKED +1 via _mm512_mask_add_epi32(Zi, m, Zi, 1).
 * Under INV-NOMAX (mid/high limbs Z1,Z2 != 0xFFFFFFFF) the masked +1 never
 * wraps, so b1=[v1<_u Z1+b0], b2=[v2<_u Z2+b1] are bit-exact to the
 * textbook 96-bit unsigned compare and hence to the scalar oracle (the
 * table invariant).
 * The accumulate is _mm512_mask_add_epi32(z, m, z, 1) (+= the {0,1}
 * borrow), identical to the scalar `z += b`.
 *
 * =========================================================================
 *  Constant-time
 * =========================================================================
 * The SIMD scan is data-oblivious by construction, exactly like the
 * scalar:
 *   - The outer loop count is batch/16 (public) and the inner loop count
 * is the PUBLIC table length `entries`; no early-out on v or z.
 *   - The body is pure SIMD arithmetic (vpcmpltud / vpaddd under a mask)
 * on whole registers -- no branch, no v-indexed memory access (the only
 * loads are the contiguous grouped rand buffer at a PUBLIC sequential
 * offset and the broadcast of the PUBLIC table limb), no v-dependent shift
 * count, no gather/scatter, no division/modulo, no float.  The {0,1} mask
 * is the compare result, not a secret index. The AVX-512 path therefore
 * has the SAME (data-independent) timing profile as the scalar oracle; the
 * only data-dependent timing that escapes is the caller's BLISS/zero-fold
 * accept COUNT (a public masking-sampler property, whitelisted by the
 * constant-time policy), which lives in polyvec.c, not here.
 *
 * NB the scalar fallback path keeps the `volatile z` gather-barrier from
 * the reference (see the long comment below) so that even the `batch % 16`
 * tail (when present) is not auto-vectorized into a secret-index gather.
 */
#include "sampler.h"

#include "rcdt_tables.h" /* SHUTTLE_RCDT_Z, SHUTTLE_RCDT_NOISE_* (static const) */
#include "zeroize.h"

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
#    include <immintrin.h>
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
 * result is bit-exact (KAT-neutral).  On the AVX-512 path the explicit
 * intrinsics below already pin the instruction selection, so the volatile
 * barrier matters only for the (normally unused) scalar tail.
 */

/*
 * cdt_scan96_scalar -- scalar borrow-FOLD RCDT scan over a public table.
 * Reads the grouped 12-byte-per-sample layout (group*96 + lane*4 +
 * {0,32,64}; group = s>>3, lane = s&7) and writes `batch` int32 magnitudes
 * to `out` in sample order.  This is the BYTE-EXACT oracle the AVX-512
 * kernel reproduces. Only used on the non-AVX-512 fallback build (the
 * AVX-512 dispatch inlines its own scalar tail for the normally-absent
 * batch % 16 remainder).
 */
#if !(defined(USE_AVX512_SAMPLER) && defined(__AVX512F__))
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
#endif /* !(USE_AVX512_SAMPLER && __AVX512F__) */

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
/*
 * cdt_scan96_avx512 -- the 16-sample (two grouped 8-lane half-blocks)
 * AVX-512 borrow-fold scan over the UNFLIPPED public table Z (no flip;
 * AVX-512 has a native unsigned compare).
 *
 * `rand` points at the start of two consecutive 96-byte groups (192
 * bytes): group g   limbs: rand+{0,32,64}        8 lanes -> out[0..7]
 *   group g+1 limbs: rand+{96,128,160}     8 lanes -> out[8..15]
 * The two 32-byte v-limb halves of a given limb index are gathered into
 * one 64-byte __m512i with a 256-bit insert, so SIMD lane l (0..15) is
 * exactly scalar sample (group g, lane l) for l<8 and (group g+1, lane
 * l-8) for l>=8 -- byte-identical to two scalar groups.  Bit-identical to
 * the scalar borrow chain under INV-NOMAX (see the file header and
 * demo_basesampler.c
 * ::avx512_count16).
 */
/* The borrow-fold core on 16 lanes of limbs v0/v1/v2; writes 16 counts. */
static inline void cdt_core96_avx512(int32_t *out, __m512i v0, __m512i v1,
                                     __m512i v2, const uint32_t (*Z)[3],
                                     int entries)
{
    __m512i z = _mm512_setzero_si512();
    const __m512i one = _mm512_set1_epi32(1);
    int i;
    for (i = 0; i < entries; i++) {
        __m512i Z0 = _mm512_set1_epi32((int)Z[i][0]);
        __m512i Z1 = _mm512_set1_epi32((int)Z[i][1]);
        __m512i Z2 = _mm512_set1_epi32((int)Z[i][2]);
        /* native unsigned compare; fold borrow as a masked +1 on Z (exact
         * while mid/high limbs <= 0xFFFFFFFE, the INV-NOMAX table
         * invariant) */
        __mmask16 m =
            _mm512_cmplt_epu32_mask(v0, Z0); /* b0 = [v0 <_u Z0]   */
        m = _mm512_cmplt_epu32_mask(
            v1,
            _mm512_mask_add_epi32(Z1, m, Z1, one)); /* b1=[v1<_u Z1+b0]  */
        m = _mm512_cmplt_epu32_mask(
            v2,
            _mm512_mask_add_epi32(Z2, m, Z2, one)); /* b2=[v2<_u Z2+b1]  */
        z = _mm512_mask_add_epi32(z, m, z, one);    /* += b2             */
    }
    _mm512_storeu_si512((__m512i *)out, z);
}

static void cdt_scan96_avx512(int32_t *out, const uint8_t *rand,
                              const uint32_t (*Z)[3], int entries)
{
    /* Load the 16 lanes of each limb: low half from group g (32 bytes),
     * high half from group g+1 (32 bytes).  The two halves are the SAME
     * grouped bytes the scalar reads, just packed into one ZMM. */
    __m512i v0 = _mm512_inserti64x4(
        _mm512_castsi256_si512(
            _mm256_loadu_si256((const __m256i *)(rand + 0))),
        _mm256_loadu_si256((const __m256i *)(rand + 96)), 1);
    __m512i v1 = _mm512_inserti64x4(
        _mm512_castsi256_si512(
            _mm256_loadu_si256((const __m256i *)(rand + 32))),
        _mm256_loadu_si256((const __m256i *)(rand + 128)), 1);
    __m512i v2 = _mm512_inserti64x4(
        _mm512_castsi256_si512(
            _mm256_loadu_si256((const __m256i *)(rand + 64))),
        _mm256_loadu_si256((const __m256i *)(rand + 160)), 1);
    /* lanes 0..7 -> out[0..7] (group g), lanes 8..15 -> out[8..15] (g+1)
     */
    cdt_core96_avx512(out, v0, v1, v2, Z, entries);
}

/* Max RCDT table length across the suite (RCDT_Z = 36 rows). */
#    define CDT96_MAX_ENTRIES 36
#endif /* USE_AVX512_SAMPLER && __AVX512F__ */

/*
 * cdt_scan96 -- public dispatch.  Under -DUSE_AVX512_SAMPLER the 16-sample
 * aligned bulk runs the AVX-512 kernel, and any `batch % 16` remainder
 * finishes on the scalar loop -- byte-exact to the scalar oracle for every
 * byte consumed.  Without the macro this is the verbatim scalar reference.
 */
void cdt_scan96(int32_t *out, const uint8_t *rand, const uint32_t Z[][3],
                int entries, int batch)
{
#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
    int bulk = batch & ~15; /* 16-sample-aligned bulk */
    int blk;
    int i;
    for (blk = 0; blk < bulk; blk += 16) {
        /* two 96-byte groups -> 16 samples; rand stride = 2*96 = 192. */
        cdt_scan96_avx512(out + blk, rand + (size_t)(blk >> 4) * 192,
                          (const uint32_t(*)[3])Z, entries);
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

/* ===================================================================== *
 *  SampleY pool format (sampler.h): pool load, CDT and Bernoulli words   *
 * ===================================================================== *
 * Byte-exact to ref/sampler.c.  The AVX-512 path extracts the fresh high
 * limbs of 16 candidate words per register (vpermt2d), tests them against
 * the distinct high limbs of RCDT_Z (vpcmpeqd into a mask), turns the
 * ambiguity bits into pool indices with the scalar pool_take recurrence
 * (no branch), selects the CDT pool limbs with a zero-masked vpermd (0 for
 * an index past the pool, as the scalar select does) and runs the
 * borrow-fold core on the assembled limbs.  The Bernoulli words are
 * resolved on 8 64-bit lanes per register with a zero-masked vpermt2q
 * over the 10 pool words.  The secret pool indices only feed register
 * permutes and compares, never an address or a branch. */
void gauss_pool_load(gauss_pool *p, const uint8_t *rand)
{
    const uint8_t *tp = rand + SAMPLE_Y_POOL_S_BYTES;
    const uint64_t tmask = ((uint64_t)1 << SAMPLE_Y_EXP_POOL_BITS) - 1u;
    int k;
    for (k = 0; k < SAMPLE_Y_POOL_S_WORDS; k++) {
        p->s_lo[k] = load_le32(rand + SAMPLE_Y_POOL_S_WORD_BYTES * k);
        p->s_hi[k] = load_le32(rand + SAMPLE_Y_POOL_S_WORD_BYTES * k + 4);
    }
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++) {
        const uint8_t *w = tp + SAMPLE_Y_POOL_T_WORD_BYTES * k;
        p->t[k] = ((uint64_t)load_le32(w) | ((uint64_t)w[4] << 32) |
                   ((uint64_t)w[5] << 40)) &
                  tmask;
    }
    p->cnt_s = p->cnt_t = p->exhausted = 0;
}

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
/* Pool indices of one mini-batch from its ambiguity bit mask (bit j =
 * candidate j): the scalar pool_take recurrence, in candidate order. */
static void pool_take_mask(uint32_t *idx, uint32_t mask, uint32_t *cnt,
                           uint32_t *exhausted, uint32_t words)
{
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        uint32_t amb = (mask >> j) & 1u; /* ct: no branch */
        idx[j] = pool_take(cnt, exhausted, amb, words);
    }
}

void sampler_sigma2(int32_t *x_out, const uint8_t *batch, gauss_pool *pool)
{
    const __m512i odd = _mm512_setr_epi32(1, 3, 5, 7, 9, 11, 13, 15, 17,
                                          19, 21, 23, 25, 27, 29, 31);
    const __m512i words = _mm512_set1_epi32(SAMPLE_Y_POOL_S_WORDS);
    const __m512i slo = _mm512_castsi256_si512(
        _mm256_loadu_si256((const __m256i *)pool->s_lo));
    const __m512i shi = _mm512_castsi256_si512(
        _mm256_loadu_si256((const __m256i *)pool->s_hi));
    uint32_t idx[GAUSS_BATCH];
    __m512i f[GAUSS_BATCH / 16];
    uint32_t mask = 0;
    int g, i;
    _Static_assert(SAMPLE_Y_POOL_S_WORDS == 8, "low half of one vpermd");
    for (g = 0; g < GAUSS_BATCH / 16; g++) {
        /* high dwords of candidate words 16g..16g+15, in candidate order
         */
        __m512i qa =
            _mm512_loadu_si512((const __m512i *)(batch + 128 * g));
        __m512i qb =
            _mm512_loadu_si512((const __m512i *)(batch + 128 * g + 64));
        __mmask16 e = 0;
        f[g] = _mm512_permutex2var_epi32(qa, odd, qb);
        /* ambiguity: f equals a row's high limb (rows are sorted, so
         * equal high limbs are adjacent; the skip reads the public table
         * only) */
        for (i = 0; i < RCDT_Z_ENTRIES; i++) {
            if (i > 0 && SHUTTLE_RCDT_Z[i][2] == SHUTTLE_RCDT_Z[i - 1][2])
                continue;
            e |= _mm512_cmpeq_epi32_mask(
                f[g], _mm512_set1_epi32((int)SHUTTLE_RCDT_Z[i][2]));
        }
        mask |= (uint32_t)e << (16 * g);
    }
    pool_take_mask(idx, mask, &pool->cnt_s, &pool->exhausted,
                   SAMPLE_Y_POOL_S_WORDS);
    for (g = 0; g < GAUSS_BATCH / 16; g++) {
        __m512i iv = _mm512_loadu_si512((const __m512i *)(idx + 16 * g));
        __mmask16 ok = _mm512_cmplt_epu32_mask(iv, words);
        __m512i v0 = _mm512_maskz_permutexvar_epi32(ok, iv, slo);
        __m512i v1 = _mm512_maskz_permutexvar_epi32(ok, iv, shi);
        cdt_core96_avx512(x_out + 16 * g, v0, v1, f[g],
                          (const uint32_t(*)[3])SHUTTLE_RCDT_Z,
                          RCDT_Z_ENTRIES);
    }
    /* The fresh high limbs and the pool indices are secret: do not leave
     * them in this frame. */
    shuttle_zeroize(idx, sizeof(idx));
    shuttle_zeroize(f, sizeof(f));
}

void gauss_resolve_u(uint64_t *u_out, const uint8_t *batch,
                     const uint64_t *p_hat, gauss_pool *pool)
{
    const __m512i m23 =
        _mm512_set1_epi64((1LL << SAMPLE_Y_EXP_FRESH_BITS) - 1);
    const __m512i words = _mm512_set1_epi64(SAMPLE_Y_POOL_T_WORDS);
    uint64_t tpad[16] = {0};
    __m512i tlo, thi;
    uint32_t idx[GAUSS_BATCH];
    uint32_t mask = 0;
    int g, k;
    _Static_assert(SAMPLE_Y_POOL_T_WORDS <= 16, "two-table vpermt2q");
    for (g = 0; g < GAUSS_BATCH / 8; g++) {
        __m512i q = _mm512_loadu_si512((const __m512i *)(batch + 64 * g));
        __m512i uh = _mm512_and_si512(_mm512_srli_epi64(q, 1), m23);
        __m512i pt = _mm512_srli_epi64(
            _mm512_loadu_si512((const __m512i *)(p_hat + 8 * g)),
            SAMPLE_Y_EXP_POOL_BITS);
        mask |= (uint32_t)_mm512_cmpeq_epi64_mask(uh, pt) << (8 * g);
    }
    pool_take_mask(idx, mask, &pool->cnt_t, &pool->exhausted,
                   SAMPLE_Y_POOL_T_WORDS);
    for (k = 0; k < SAMPLE_Y_POOL_T_WORDS; k++)
        tpad[k] = pool->t[k];
    tlo = _mm512_loadu_si512((const __m512i *)tpad);
    thi = _mm512_loadu_si512((const __m512i *)(tpad + 8));
    for (g = 0; g < GAUSS_BATCH / 8; g++) {
        __m512i q = _mm512_loadu_si512((const __m512i *)(batch + 64 * g));
        __m512i uh = _mm512_and_si512(_mm512_srli_epi64(q, 1), m23);
        __m512i iv = _mm512_cvtepu32_epi64(
            _mm256_loadu_si256((const __m256i *)(idx + 8 * g)));
        __mmask8 ok = _mm512_cmplt_epu64_mask(iv, words);
        __m512i sel = _mm512_maskz_permutex2var_epi64(ok, tlo, iv, thi);
        _mm512_storeu_si512(
            (__m512i *)(u_out + 8 * g),
            _mm512_or_si512(_mm512_slli_epi64(uh, SAMPLE_Y_EXP_POOL_BITS),
                            sel));
    }
    shuttle_zeroize(tpad, sizeof(tpad));
    shuttle_zeroize(idx, sizeof(idx));
}
#else
/* #{i : v <_u Z[i]} for one 96-bit word (the scalar oracle). */
static int32_t cdt_count96(uint32_t v0, uint32_t v1, uint32_t v2,
                           const uint32_t Z[][3], int entries)
{
    volatile int32_t z = 0; /* gather barrier */
    int i;
    for (i = 0; i < entries; i++) {
        uint32_t b = ct_lt_u32(v0, Z[i][0]);
        b = ct_lt_u32(v1, Z[i][1] + b);
        b = ct_lt_u32(v2, Z[i][2] + b);
        z = z + (int32_t)b;
    }
    return z;
}

void sampler_sigma2(int32_t *x_out, const uint8_t *batch, gauss_pool *pool)
{
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        uint32_t f = load_le32(batch + SAMPLE_Y_CAND_BYTES * j + 4);
        uint32_t amb =
            cdt_top_ambiguous(f, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
        uint32_t idx = pool_take(&pool->cnt_s, &pool->exhausted, amb,
                                 SAMPLE_Y_POOL_S_WORDS);
        uint32_t v0 =
            pool_select_u32(pool->s_lo, SAMPLE_Y_POOL_S_WORDS, idx);
        uint32_t v1 =
            pool_select_u32(pool->s_hi, SAMPLE_Y_POOL_S_WORDS, idx);
        x_out[j] = cdt_count96(v0, v1, f, SHUTTLE_RCDT_Z, RCDT_Z_ENTRIES);
    }
}

void gauss_resolve_u(uint64_t *u_out, const uint8_t *batch,
                     const uint64_t *p_hat, gauss_pool *pool)
{
    const uint32_t hmask = ((uint32_t)1 << SAMPLE_Y_EXP_FRESH_BITS) - 1u;
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        uint32_t uh =
            (load_le32(batch + SAMPLE_Y_CAND_BYTES * j) >> 1) & hmask;
        uint32_t amb = ct_is_zero_u32(
            uh ^ (uint32_t)(p_hat[j] >> SAMPLE_Y_EXP_POOL_BITS));
        uint32_t idx = pool_take(&pool->cnt_t, &pool->exhausted, amb,
                                 SAMPLE_Y_POOL_T_WORDS);
        u_out[j] = ((uint64_t)uh << SAMPLE_Y_EXP_POOL_BITS) |
                   pool_select_u64(pool->t, SAMPLE_Y_POOL_T_WORDS, idx);
    }
}
#endif /* USE_AVX512_SAMPLER && __AVX512F__ */

/* Keygen secret-noise magnitude scan (RCDT_NOISE_S / RCDT_NOISE_E),
 * NOISE_BATCH samples.  Returns RAW unsigned magnitudes; the caller
 * applies the sign and the 1/2 zero-fold rejection from the tail bytes.
 * See the contract in sampler.h / ref/sampler.c. */
void noise_magnitude_batch(int32_t *m_out, const uint8_t *rand,
                           const uint32_t Z[][3], int entries)
{
    cdt_scan96(m_out, rand, Z, entries, NOISE_BATCH);
}

/* ===================================================================== *
 *  Wide-Gaussian per-candidate finalize (SampleDGauss step 5-8)        *
 * ===================================================================== *
 * Verbatim from ref/sampler.c.  Per-candidate, cheap (one Q64 compare + a
 * couple of branchless selects); kept scalar.  Constant-time apart from
 * the (public) accept count.  See the contract in sampler.h. */
static uint64_t ct_lt_u64(uint64_t a, uint64_t b)
{
    uint64_t t = a ^ ((a ^ b) | ((a - b) ^ b));
    return (t >> 63) & 1u;
}

int gauss_finalize(int32_t *out, int32_t x, int32_t y, uint64_t p_hat,
                   uint64_t u, uint32_t sign_bit, uint32_t fold_bit)
{
    int32_t cand = WIDE_K * x + y;                   /* 256x + y */
    uint32_t accept = (uint32_t)ct_lt_u64(u, p_hat); /* u < p_hat */
    uint32_t z0 = ct_is_zero_u32((uint32_t)cand);    /* cand == 0 */
    uint32_t keep = accept & (1u ^ (z0 & (fold_bit & 1u)));
    *out = ct_sel_i32(sign_bit & 1u, -cand, cand);
    return (int)keep;
}

#if defined(USE_AVX512_SAMPLER) && defined(__AVX512F__)
/*
 * ===================================================================== *
 *  gauss_finalize_batch -- AVX-512 vectorized SIGN-INDEPENDENT precompute*
 *  (PT_G_FINAL).  BYTE-EXACT to GAUSS_BATCH scalar gauss_finalize.     *
 * ===================================================================== *
 *
 *  RIGOROUS PRECISION + SECURITY ANALYSIS (the three points; see also    *
 *  the BaseSampler design notes on the gauss finalize).                 *
 *
 *  ----------------------------------------------------------------------
 *  (1) EXACTNESS -- every SIMD op is an EXACT integer op, no float, no
 *      rounding.  Per 8-wide block we compute:
 *
 *      cand = WIDE_K*x + y : 256x+y via vpslld $8 (256*x) + vpaddd (+y) on
 *          8x int32 lanes.  x in [0,36], y in [0,255] => cand in [0,9471],
 *          no overflow; exact integer 256x+y == scalar `WIDE_K*x+y`.
 *      negcand = -cand : vpsubd from zero, exact two's-complement negate.
 *      z0 = (cand==0) : vpcmpeqd-mask to {0,1} via a masked set, identical
 *          to scalar ct_is_zero_u32((uint32_t)cand).
 *      u : the 8 resolved 64-bit Bernoulli words (gauss_resolve_u), one
 *          512-bit load.
 *      accept = (u <_u p_hat) : the PRECISION-CRITICAL op.  AVX-512 has a
 *          NATIVE unsigned 64-bit compare _mm512_cmplt_epu64_mask, which
 *          is the EXACT 64-bit unsigned less-than (no flip, no rounding),
 *          bit-identical to the scalar ct_lt_u64(u, p_hat) for every
 *          (u, p_hat).  The {0,1} flag is materialized by a masked set.
 *
 *      Hence accept[j]/z0[j]/cand[j]/negcand[j] are BIT-IDENTICAL to the
 *      scalar gauss_finalize; the caller's keep = accept & ~(z0 & sign)
 *      and out = sign?negcand:cand are then identical, so the emitted
 *      coefficient stream and the KAT hash are UNCHANGED.
 *
 *  ----------------------------------------------------------------------
 *  (2) DISTRIBUTION / PRECISION PRESERVATION -- identical accept events
 *      => identical emitted discrete Gaussian.  p_hat comes from the
 *      UNTOUCHED ApproxExp kernel; we only consume it.  The scalar
 *      precision budget carries over UNCHANGED: ApproxExp rel-err 2^-54.49
 *      vs gates 2^-51.25/2^-51.98/2^-52.97; BaseSampler R_1045 =
 *      1+2^-95.40; the z==0 zero-fold mass-halving.  ZERO added error.
 *
 *  ----------------------------------------------------------------------
 *  (3) SECURITY / CONSTANT-TIME -- pure data-oblivious register arithmetic
 *      (vpslld/vpaddd/vpsubd/vpcmpeqd/vpcmpuq) at PUBLIC mini-batch
 *      offsets; NO branch, NO data-dependent index, NO gather/scatter, NO
 *      v-dependent shift, NO division, NO float.  Data-independent timing;
 *      the only data-dependent control flow (accept-count -> coefcnt) is
 *      the caller's scalar tail, identical to the scalar reference (the
 *      whitelisted masking-sampler rejection-timing channel).  No new
 *      timing/cache/branch leak; ct_scan stays CLEAN.
 *
 *  Writes accept[j], z0[j] as int32 {0,1} flags and cand[j], negcand[j]
 *  as the signed magnitudes.  `batch` is a whole number of 8 (GAUSS_BATCH
 *  == 32); any batch % 8 remainder finishes on a byte-exact scalar tail.
 */
void gauss_finalize_batch(int32_t *cand, int32_t *negcand, int32_t *accept,
                          int32_t *z0, const int32_t *x, const int32_t *y,
                          const uint64_t *p_hat, const uint64_t *u_in,
                          int batch)
{
    const __m256i one32 = _mm256_set1_epi32(1);
    int j;
    int bulk = batch & ~7; /* 8-candidate-aligned bulk */
    for (j = 0; j < bulk; j += 8) {
        /* cand = 256*x + y (exact int32). */
        __m256i xv = _mm256_loadu_si256((const __m256i *)(x + j));
        __m256i yv = _mm256_loadu_si256((const __m256i *)(y + j));
        __m256i cv =
            _mm256_add_epi32(_mm256_slli_epi32(xv, 8), yv); /* 256x+y */
        __m256i ncv =
            _mm256_sub_epi32(_mm256_setzero_si256(), cv); /* -cand  */
        /* z0 = (cand == 0) -> {0,1} (masked select 1 where equal). */
        __mmask8 zm = _mm256_cmpeq_epi32_mask(cv, _mm256_setzero_si256());
        __m256i z0v = _mm256_maskz_mov_epi32(zm, one32);
        _mm256_storeu_si256((__m256i *)(cand + j), cv);
        _mm256_storeu_si256((__m256i *)(negcand + j), ncv);
        _mm256_storeu_si256((__m256i *)(z0 + j), z0v);
        /* u = the 8 resolved 64-bit Bernoulli words. */
        __m512i u = _mm512_loadu_si512((const __m512i *)(u_in + j));
        __m512i ph = _mm512_loadu_si512((const __m512i *)(p_hat + j));
        /* accept = (u <_u ph): NATIVE unsigned 64-bit compare. */
        __mmask8 am = _mm512_cmplt_epu64_mask(u, ph);
        /* materialize the 8x {0,1} int32 accept flags. */
        __m256i accv = _mm256_maskz_mov_epi32(am, one32);
        _mm256_storeu_si256((__m256i *)(accept + j), accv);
    }
    /* byte-exact scalar tail for any batch % 8 (absent for
     * GAUSS_BATCH=32). */
    for (; j < batch; j++) {
        int32_t c = WIDE_K * x[j] + y[j];
        uint64_t u = u_in[j];
        cand[j] = c;
        negcand[j] = -c;
        accept[j] = (int32_t)ct_lt_u64(u, p_hat[j]);
        z0[j] = (int32_t)ct_is_zero_u32((uint32_t)c);
    }
}
#endif /* USE_AVX512_SAMPLER && __AVX512F__ */
