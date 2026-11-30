#ifndef EAGER_ORACLE_H
#define EAGER_ORACLE_H

#include "dag.h"

/* Independent Eager DAG Wheel Oracle:
 * Expands full periods stage-by-stage (2, 6, 30, 210, 2310, 30030, 510510, 9699690)
 * and crosses off every multiple of each prime. */
DagStatus eager_oracle_extend_wheel(
    DagArena *arena,
    NodeId    prev_wheel,
    uint64_t  prime,
    bool      naive_point_by_point,
    NodeId   *out_wheel
);

DagStatus eager_oracle_build_wheel_primes(
    DagArena       *arena,
    const uint64_t *primes,
    size_t          prime_count,
    bool            naive_point_by_point,
    NodeId         *out_wheel
);

/* Independent Eager Sieve Prefix Oracle over [0 .. limit]:
 * Builds a binary tree of `limit + 1` leaves, marks 0 and 1 as composite (1),
 * and eagerly crosses off p^2, p^2 + p, ... <= limit for each prime p. */
DagStatus eager_oracle_build_sieve_prefix(
    DagArena *arena,
    uint64_t  limit,
    NodeId   *out_prefix_root
);

/* Independent Trial Division & Segmented Reference Verification (Test 5 only) */
uint64_t oracle_fnv1a_init(void);
uint64_t oracle_fnv1a_step(uint64_t hash, uint64_t prime);

void oracle_trial_division_stream(
    uint64_t  limit,
    uint64_t *out_count,
    uint64_t *out_fnv1a_hash
);

DagStatus oracle_segmented_reference_stream(
    uint64_t  limit,
    uint64_t *out_count,
    uint64_t *out_fnv1a_hash
);

#endif /* EAGER_ORACLE_H */
