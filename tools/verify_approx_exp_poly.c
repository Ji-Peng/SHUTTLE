#include <math.h>
#include <quadmath.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

/* Exercise the in-tree wrapper (ref/approx_exp.h), which includes the
 * generated tools/approx_exp_poly.h.  Build from ref/ with:
 *   $(CC) -O2 -I. -I../tools ../tools/verify_approx_exp_poly.c -lquadmath
 * -lm
 */
#include "approx_exp.h"

#define BLISS_R 825
#define BLISS_K 256
#define TARGET_BITS 56.0Q

static __float128 reference_exp(uint32_t x, uint32_t y)
{
    uint64_t n =
        (uint64_t)y * ((uint64_t)y + 2ULL * BLISS_K * (uint64_t)x);
    return expq(-((__float128)n) /
                ((__float128)(2ULL * BLISS_R * BLISS_R)));
}

static __float128 thr63_scaled(uint32_t x, uint32_t y)
{
    uint64_t thr = shuttle_exp63_thr(x, y);
    return ((__float128)thr) / ldexpq(1.0Q, 63);
}

int main(void)
{
    __float128 max_rel = 0.0Q;
    uint32_t worst_x = 0;
    uint32_t worst_y = 0;
    int y0_ok = 1;

    for (uint32_t x = 0; x <= SHUTTLE_EXP63_X_MAX; x++) {
        uint64_t t0 = shuttle_exp63_thr(x, 0);
        if (t0 < (UINT64_C(1) << 63)) {
            y0_ok = 0;
        }
        for (uint32_t y = 0; y <= SHUTTLE_EXP63_Y_MAX; y++) {
            __float128 ref = reference_exp(x, y);
            __float128 got = thr63_scaled(x, y);
            __float128 rel = fabsq(got - ref) / ref;
            if (rel > max_rel) {
                max_rel = rel;
                worst_x = x;
                worst_y = y;
            }
        }
    }

    __float128 bits = -logq(max_rel) / logq(2.0Q);
    char err_s[128];
    char bits_s[128];
    quadmath_snprintf(err_s, sizeof(err_s), "%.40Qe", max_rel);
    quadmath_snprintf(bits_s, sizeof(bits_s), "%.20Qf", bits);
    printf("max exp63 relative error  = %s\n", err_s);
    printf("exp63 precision           = %s bits\n", bits_s);
    printf("worst point               = x=%u y=%u\n", worst_x, worst_y);
    printf("y=0 accept-one invariant  = %s\n", y0_ok ? "PASS" : "FAIL");
    return (bits >= TARGET_BITS && y0_ok) ? EXIT_SUCCESS : EXIT_FAILURE;
}
