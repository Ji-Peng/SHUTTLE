/*
 * approx_exp.c -- translation-unit anchor for approx_exp.h.
 *
 * The SampleY Q63 threshold kernel (shuttle_exp63_thr and its
 * static-inline helpers) lives in ref/approx_exp.h over the generated
 * constants in tools/approx_exp_poly.h.  This TU keeps the build layout
 * symmetric with approx_log.c and verifies that approx_exp.h compiles
 * warning-clean on its own under -std=c99 -Wall -Wextra -Wpedantic
 * -Werror.
 */
#include "approx_exp.h"
