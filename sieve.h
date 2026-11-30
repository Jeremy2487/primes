#ifndef SIEVE_H
#define SIEVE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * poc5: Clean-Sheet Theta(n / log log n) Persistent Wheel-DAG + Bengelloun Sieve
 *
 * Preserves the exact `bench_sieve.c` streaming API (`sieve_create` / `sieve_next`
 * / `sieve_destroy`) alongside zero-copy slab enumeration and exact Word-RAM
 * elementary operation telemetry (`SieveStats`).
 */

typedef struct sieve sieve;

typedef enum sieve_status {
    SIEVE_OK    = 0,
    SIEVE_END   = 1,
    SIEVE_ERROR = -1
} sieve_status;

typedef struct SieveStats {
    uint64_t limit;
    uint32_t wheel_B;
    uint32_t wheel_phi;
    uint32_t wheel_p_b;
    uint64_t repeat_copies;        /* C = floor(n / B) + 1                     */
    uint32_t macro_blocks;         /* M_1 = power-of-2 >= ceil(sqrt(C))        */
    uint32_t peak_active_pages;    /* Peak materialized micro-pages (<= M_1)   */
    uint32_t active_pages_end;     /* Live micro-pages at current cursor       */
    uint64_t primes_emitted;       /* Total primes <= n emitted                */
    uint64_t open_leaves_checked;  /* Shared W_{p_b} Open spokes visited (> 1) */
    uint64_t composite_strikes;    /* Unique-SPF composite hits                */
    uint64_t wasted_hits;          /* Duplicate strikes on same target (== 0!) */
    uint64_t prime_walks_spawned;  /* PrimeWalks spawned (only p <= sqrt(n))   */
    uint64_t comp_walks_spawned;   /* CompositeWalks spawned (m <= n / P[0])   */
    uint64_t mult_walks_advanced;  /* Total P[k] -> P[k + 1] transitions       */
    uint64_t mult_walks_retired;   /* Total walk retirements to free-list      */
    uint64_t peak_active_walks;    /* Peak simultaneously active walks         */
    uint64_t active_walks_end;     /* Live walks at current cursor             */

    /* Honest Word-RAM elementary operation breakdown (zero hidden loops) */
    uint64_t wheel_build_ops;      /* WheelDag build + flatten + stamp[] init  */
    uint64_t dir_manage_ops;       /* 2-level Repeat directory init & page ops */
    uint64_t bucket_drain_ops;     /* Copy-entry bucket -> stamp[] ops         */
    uint64_t open_sweep_ops;       /* Spoke sweep + stamp[s] generation checks */
    uint64_t prime_emit_ops;       /* Prime emission + dense P[] append ops    */
    uint64_t mult_transition_ops;  /* Walk alloc/park/advance/retire ops       */
    uint64_t elem_ops;             /* Exact sum of all 6 Word-RAM op counters  */
} SieveStats;

/* Standard streaming API (100% compatible with untouched bench_sieve.c) */
sieve_status sieve_create(uint64_t limit, sieve **out);
sieve_status sieve_next(sieve *it, uint64_t *prime_out);
void         sieve_destroy(sieve *it);

/* Extended poc5 configuration, zero-copy slab pull, and telemetry */
sieve_status sieve_create_with_max_wheel(uint64_t limit, uint64_t max_wheel_B, sieve **out);
size_t       sieve_next_slab(sieve *it, const uint64_t **primes_out);
SieveStats   sieve_get_stats(const sieve *it);

#ifdef __cplusplus
}
#endif

#endif /* SIEVE_H */
