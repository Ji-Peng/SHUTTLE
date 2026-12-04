/*
 * sm3_lanes.h -- lane-parallel SM3 hook of the SM3 XOF (scalar reference).
 *
 * The SIMD backends provide an 8-lane SM3 compression here (see
 * avx2/sm3_lanes.h, avx512/sm3_lanes.h); sm3xof.c then runs the two
 * Hash_df counter chains and the blocks of a multi-block squeeze as
 * lanes. The reference has no lane kernel and computes every SM3 chain
 * with the scalar compression; the output is the same either way.
 */
#ifndef SHUTTLE_SM3_LANES_H
#define SHUTTLE_SM3_LANES_H

#define SM3L_LANES 0

#endif /* SHUTTLE_SM3_LANES_H */
