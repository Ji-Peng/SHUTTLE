/*
 * probe.h -- per-thread Sign restart counters for the parameter probe.
 *
 * Compiled in only under -DSHUTTLE_PROBE (sign.c defines the instance,
 * test/probe_sign.c reads it).  Every counter is cumulative.
 */
#ifndef SHUTTLE_PROBE_H
#define SHUTTLE_PROBE_H

#include <stdint.h>

typedef struct {
    uint64_t attempts; /* Sign attempts started (SampleY called) */
    uint64_t
        y_exhausted;    /* attempts restarted by SampleY pool exhaustion */
    uint64_t gated;     /* attempts that reached the B_v gate */
    uint64_t bv_fail;   /* attempts rejected by the B_v gate */
    uint64_t encoded;   /* attempts that reached sigEncode */
    uint64_t rans_fail; /* attempts rejected by rANS overflow */
    double nsq_sum;     /* sum of ||(z1, z2')||^2 over gated attempts */
    double nsq_sumsq;   /* sum of its square */
    int64_t nsq_max;    /* largest ||(z1, z2')||^2 seen */
} shuttle_probe_t;

#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic push
#    pragma GCC diagnostic ignored "-Wpedantic"
#endif
#define shuttle_probe SHUTTLE_NAMESPACE(shuttle_probe)
extern _Thread_local shuttle_probe_t shuttle_probe;
#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic pop
#endif

#endif /* SHUTTLE_PROBE_H */
