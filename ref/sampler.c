/*
 * sampler.c -- 96-bit reverse-CDT discrete-Gaussian base sampler and
 * SampleY pool-format kernels (scalar reference).
 *
 * Implements:
 *   - `cdt_scan96` and `noise_magnitude_batch` for ExpandS keygen noise
 *     (grouped 12-byte full-width 96-bit borrow-fold scan).
 *   - `gauss_pool_load`, `sampler_sigma2`, `sampler_thresh63_batch`,
 *     `gauss_finalize`, and `gauss_finalize_batch` for SampleY's 16-bit
 * CDT + 8-bit Q63 Bernoulli + zero-fold pool format.
 *
 * Constant-time guarantees:
 *   - All RCDT scans iterate over the public table row count `entries`
 * with a volatile accumulator barrier preventing compiler SLP gather
 * emission, and borrow-fold into the public threshold limb (protected by
 * INV-NOMAX).
 *   - Pool words are selected via full-array masked OR scans guarded by
 *     `ct_barrier_u32` / `ct_barrier_u64` value barriers (no
 * secret-indexed memory load or conditional branch).
 *   - Only the isochronous Gaussian rejection progress (`keep` advancing
 *     `*coefcnt`) steers output placement; candidate magnitudes and
 * output- indexed signs are combined branchlessly.
 */
#include "sampler.h"

#include "approx_exp.h"
#include "rcdt_tables.h"

_Static_assert(sizeof(RCDT_NOISE_S) / sizeof(RCDT_NOISE_S[0]) ==
                   RCDT_NOISE_S_ENTRIES,
               "RCDT_NOISE_S_ENTRIES must match the sigma_1 table");
_Static_assert(sizeof(RCDT_NOISE_E) / sizeof(RCDT_NOISE_E[0]) ==
                   RCDT_NOISE_E_ENTRIES,
               "RCDT_NOISE_E_ENTRIES must match the sigma_2 table");

/* #{i < entries : v <_u Z[i]} for the 96-bit word v = v0 + 2^32 v1 + 2^64
 * v2 (borrow-fold compare, exact under INV-NOMAX).  The volatile
 * accumulator prevents auto-vectorization into SIMD gathers on sequential
 * byte loads. */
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

void cdt_scan96(int32_t *out, const uint8_t *rand, const uint32_t Z[][3],
                int entries, int batch)
{
    int s;
    for (s = 0; s < batch; s++) {
        int group = s >> 3;
        int lane = s & 7;
        int base = group * 96 + lane * 4;
        out[s] = cdt_count96(load_le32(rand + base + 0),
                             load_le32(rand + base + 32),
                             load_le32(rand + base + 64), Z, entries);
    }
}

void noise_magnitude_batch(int32_t *m_out, const uint8_t *rand,
                           const uint32_t Z[][3], int entries)
{
    cdt_scan96(m_out, rand, Z, entries, NOISE_BATCH);
}

/* ===================================================================== *
 *  SampleY pool format: pool load, 16+80-bit CDT, Q63 threshold & tail  *
 * ===================================================================== */

void gauss_pool_load(gauss_pool *p, const uint8_t *rand)
{
    const uint8_t *tp = rand + SAMPLE_Y_POOL_S_BYTES;
    const uint8_t *fp = tp + SAMPLE_Y_POOL_T_BYTES;
    int k;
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
        p->t[k] = (uint64_t)load_le32(wp) |
                  ((uint64_t)(load_le24(wp + 4) & 0x7FFFFFu) << 32);
    }
    for (; k < SAMPLE_Y_POOL_T_ALLOC; k++) {
        p->t[k] = 0;
    }
    for (k = 0; k < SAMPLE_Y_POOL_F_WORDS; k++) {
        p->f[k] = load_le64(fp + SAMPLE_Y_POOL_F_WORD_BYTES * k);
    }
    p->cnt_s = 0;
    p->cnt_t = 0;
    p->cnt_f = 0;
    p->exhausted = 0;
    gauss_pool_prepare(p);
}

void gauss_pool_prepare(gauss_pool *p)
{
    (void)p;
}

void sampler_sigma2(int32_t *x_out, const uint8_t *cdt_rand,
                    gauss_pool *pool)
{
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
}

void sampler_thresh63_batch(uint64_t *thr, const int32_t *x,
                            const uint8_t *y)
{
    int j;
    for (j = 0; j < GAUSS_BATCH; j++) {
        thr[j] = shuttle_exp63_thr((uint32_t)x[j], (uint32_t)y[j]);
    }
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
    int j;
    if (*coefcnt >= len) {
        return 0;
    }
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
