#ifndef SHUTTLE_CT_H
#define SHUTTLE_CT_H

/*
 * Value barriers for constant-time selects.
 *
 * A select written as mask arithmetic, m = 0 - bit; r = (m & a) | (~m &
 * b), is branch-free only as long as the compiler cannot prove that m is
 * either 0 or all-ones.  Once it knows that, it may turn the expression
 * back into `bit ? a : b` and then lower it to a conditional jump (gcc
 * does this at -O2/-O3/-Os for some selects, clang for some masked table
 * scans).  The barrier returns its argument unchanged but hides its value
 * from the optimizer, so the masked arithmetic is emitted as written.
 *
 * With GCC-compatible compilers the barrier is an empty asm statement that
 * claims to modify its register operand: zero instructions, and accepted
 * under -std=c99 -Wpedantic because `__asm__` is a reserved identifier.
 * Other compilers get a volatile round trip, which is ISO C.
 */

#include <stdint.h>

/*
 * Explicit declassification hook for dynamic Memcheck taint testing.
 * Expands to a no-op outside SHUTTLE_CT_TAINT builds.
 */
#ifdef SHUTTLE_CT_TAINT
#    include <valgrind/memcheck.h>
#    define SHUTTLE_CT_DECLASSIFY(ptr, len)                \
        do {                                               \
            (void)VALGRIND_MAKE_MEM_DEFINED((ptr), (len)); \
        } while (0)
#else
#    define SHUTTLE_CT_DECLASSIFY(ptr, len) ((void)0)
#endif

#if defined(__GNUC__) || defined(__clang__)
static inline uint32_t ct_barrier_u32(uint32_t x)
{
    __asm__("" : "+r"(x));
    return x;
}
static inline uint64_t ct_barrier_u64(uint64_t x)
{
    __asm__("" : "+r"(x));
    return x;
}
#else
static inline uint32_t ct_barrier_u32(uint32_t x)
{
    volatile uint32_t v = x;
    return v;
}
static inline uint64_t ct_barrier_u64(uint64_t x)
{
    volatile uint64_t v = x;
    return v;
}
#endif

/* All-ones iff bit (0 or 1) is set, hidden from the optimizer. */
static inline uint32_t ct_mask_u32(uint32_t bit)
{
    return ct_barrier_u32((uint32_t)0u - (bit & 1u));
}

static inline uint64_t ct_mask_u64(uint64_t bit)
{
    return ct_barrier_u64((uint64_t)0u - (bit & 1u));
}

/* 1u iff a < b (unsigned 64-bit), branch-free across all uint64_t inputs.
 */
static inline uint32_t ct_lt_u64(uint64_t a, uint64_t b)
{
    uint64_t borrow = (a ^ ((a ^ b) | ((a - b) ^ b))) >> 63;
    return (uint32_t)ct_barrier_u64(borrow);
}

/* bit ? a : b without a branch (bit must be 0 or 1). */
static inline int32_t ct_select_i32(uint32_t bit, int32_t a, int32_t b)
{
    uint32_t m = ct_mask_u32(bit);
    return (int32_t)((m & (uint32_t)a) | (~m & (uint32_t)b));
}

/* x - q if x >= q, else x, for 0 <= x < 2^31 and 0 < q < 2^31. */
static inline uint32_t ct_csub_u32(uint32_t x, uint32_t q)
{
    uint32_t d = x - q;
    uint32_t m = ct_barrier_u32((uint32_t)0u - (d >> 31)); /* x < q */
    return d + (m & q);
}

/* All-ones iff a < b (signed 32-bit), hidden behind a value barrier. */
static inline uint32_t ct_lt_i32_mask(int32_t a, int32_t b)
{
    uint32_t lt = (uint32_t)((uint64_t)((int64_t)a - (int64_t)b) >> 63);
    return ct_barrier_u32((uint32_t)0u - lt);
}

/* All-ones iff a >= b (signed 32-bit), hidden behind a value barrier. */
static inline uint32_t ct_ge_i32_mask(int32_t a, int32_t b)
{
    uint32_t lt = (uint32_t)((uint64_t)((int64_t)a - (int64_t)b) >> 63);
    return ct_barrier_u32(lt - 1u);
}

/* Constant-time logical right shift of v by n in [0, 63] without using a
 * secret shift count register. */
static inline uint64_t ct_shr_u64(uint64_t v, uint32_t n)
{
    uint64_t m;

    m = ct_mask_u64(n & 1u);
    v = (v & ~m) | ((v >> 1) & m);
    m = ct_mask_u64((n >> 1) & 1u);
    v = (v & ~m) | ((v >> 2) & m);
    m = ct_mask_u64((n >> 2) & 1u);
    v = (v & ~m) | ((v >> 4) & m);
    m = ct_mask_u64((n >> 3) & 1u);
    v = (v & ~m) | ((v >> 8) & m);
    m = ct_mask_u64((n >> 4) & 1u);
    v = (v & ~m) | ((v >> 16) & m);
    m = ct_mask_u64((n >> 5) & 1u);
    v = (v & ~m) | ((v >> 32) & m);
    return v;
}

/* Constant-time leading-zero count over 32 bits (returns 32 when x == 0).
 */
static inline uint32_t ct_clz32(uint32_t x)
{
    uint32_t n = 0;
    uint32_t c, m;

    c = ((x >> 16) | (0u - (x >> 16))) >> 31;
    m = ct_barrier_u32(c - 1u);
    n += m & 16u;
    x = (x & ~m) | ((x << 16) & m);

    c = ((x >> 24) | (0u - (x >> 24))) >> 31;
    m = ct_barrier_u32(c - 1u);
    n += m & 8u;
    x = (x & ~m) | ((x << 8) & m);

    c = ((x >> 28) | (0u - (x >> 28))) >> 31;
    m = ct_barrier_u32(c - 1u);
    n += m & 4u;
    x = (x & ~m) | ((x << 4) & m);

    c = ((x >> 30) | (0u - (x >> 30))) >> 31;
    m = ct_barrier_u32(c - 1u);
    n += m & 2u;
    x = (x & ~m) | ((x << 2) & m);

    c = (x >> 31) & 1u;
    m = ct_barrier_u32(c - 1u);
    n += m & 1u;
    x = (x & ~m) | ((x << 1) & m);

    n += 1u ^ ((x >> 31) & 1u);
    return n;
}

/* Constant-time MSB-first leading-zero count over an 80-bit byte string
 * (returns 0..80). */
static inline unsigned int ct_clz80_msb_first(const uint8_t rho_a[10])
{
    uint32_t w0 = ((uint32_t)rho_a[0] << 24) | ((uint32_t)rho_a[1] << 16) |
                  ((uint32_t)rho_a[2] << 8) | (uint32_t)rho_a[3];
    uint32_t w1 = ((uint32_t)rho_a[4] << 24) | ((uint32_t)rho_a[5] << 16) |
                  ((uint32_t)rho_a[6] << 8) | (uint32_t)rho_a[7];
    uint32_t lo = ((uint32_t)rho_a[8] << 8) | (uint32_t)rho_a[9];
    /* Sentinel bit at position 15 gives 16 leading zeros when lo == 0. */
    uint32_t w2 = (lo << 16) | 0x8000u;
    uint32_t m0 = ct_barrier_u32(0u - (((w0 | (0u - w0)) >> 31) & 1u));
    uint32_t m1 = ct_barrier_u32(0u - (((w1 | (0u - w1)) >> 31) & 1u));
    uint32_t use1 = ~m0 & m1;
    uint32_t use2 = ~m0 & ~m1;
    uint32_t word = (w0 & m0) | (w1 & use1) | (w2 & use2);
    uint32_t base = (32u & use1) | (64u & use2);
    return (unsigned int)(base + ct_clz32(word));
}

/* 1u iff x != 0, else 0u, hidden behind a value barrier. */
static inline uint32_t ct_is_nonzero_u32(uint32_t x)
{
    uint32_t b = ((x | (0u - x)) >> 31) & 1u;
    return ct_barrier_u32(b);
}

#endif /* SHUTTLE_CT_H */
