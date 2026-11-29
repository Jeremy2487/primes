#ifndef ZIPPER_WHEEL_SIEVE_H
#define ZIPPER_WHEEL_SIEVE_H

#include "sieve_hooks.h"
#include "wheel_dag.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* =========================================================================
   1. Pure Persistent Zipper Wheel Sieve (ZipperSieve)
      - 16-byte L1-resident WalkHot intrusive LCA-climbing routing records
      - 32-byte ZipFrame Huet Zipper stack with inline right_extent cache
      - 512-byte WalkCold Multiplier-Zipper over persistent W_{<p} chunks
        (Square-Root Chunk Freeze Lemma: 0 wasted hits, 100% streaming)
      - Palindromic half-wheel (H_p + EDGE_MIRROR) lazy epoch promotion
      - Zero coordinate arrays, zero heaps, zero mul/madd/div/rem opcodes
   ========================================================================= */

#define WALK_NONE UINT32_MAX

/* 16-byte hot routing node (4 per 64-byte cache line, indexed via id << 4) */
typedef struct {
    uint64_t ordinary;
    uint32_t next_walk;
    uint32_t cold_id;
} WalkHot;

_Static_assert(sizeof(WalkHot) == 16, "WalkHot must be 16 bytes (power of 2)");

/* 8-byte Multiplier-Zipper stack frame (indexed via depth << 3) */
typedef struct {
    uint32_t right_ref;
    uint32_t pad;
} MZipFrame;

_Static_assert(sizeof(MZipFrame) == 8, "MZipFrame must be 8 bytes (power of 2)");

/* 512-byte cold Multiplier-Zipper state (touched ONLY at leaf strike) */
typedef struct {
    uint64_t prime;
    uint64_t two_prime;
    uint64_t *step_ext;
    uint32_t mdepth;
    uint32_t chunk_idx;
    uint32_t ver_idx;
    uint32_t step_ext_cap;
    MZipFrame mstack[40];
    uint64_t step_inline[19]; /* step_inline[k] = 2 * k * prime for k = 0..18 */
} WalkCold;

_Static_assert(sizeof(WalkCold) == 512, "WalkCold must be 512 bytes (power of 2)");

/* 32-byte foreground Huet Zipper stack frame (indexed via depth << 5) */
typedef struct {
    uint64_t right_extent;
    uint64_t start_pos;
    uint32_t built_left;
    uint32_t right_ref;
    uint32_t right_waiters;
    uint32_t in_right;
} ZipFrame;

_Static_assert(sizeof(ZipFrame) == 32, "ZipFrame must be 32 bytes (power of 2)");

/* 16-byte dormant prime entry (for unbounded/streaming activation at p^2) */
typedef struct {
    uint64_t prime;
    uint64_t square;
} DormantPrime;

_Static_assert(sizeof(DormantPrime) == 16, "DormantPrime must be 16 bytes (power of 2)");

typedef struct {
    uint64_t splits;
    uint64_t wasted_hits;
    uint64_t lca_climb_steps;
    uint64_t deferred_strikes;
    uint64_t gap_subtree_skips;
    uint64_t palindromic_strikes;
    uint64_t dag_nodes_created;
    uint64_t dag_hash_dedups;
    size_t peak_memory_bytes;
} ZipperTelemetry;

typedef struct ZipperChunkBank ZipperChunkBank;

typedef struct {
    WheelDag dag;
    ZipperChunkBank *chunks;

    /* Completed primorial wheel & half-wheel for palindromic promotion */
    uint32_t base_wheel_ref;
    uint32_t base_half_ref;
    uint64_t base_period;
    uint32_t base_prime;
    uint32_t epoch_stage;

    /* Foreground Huet Zipper state */
    ZipFrame stack[64];
    uint32_t depth;
    uint32_t focus_ref;
    uint32_t due_here;
    uint32_t overflow_waiters;
    uint64_t cursor_pos;
    uint64_t window_end;
    uint64_t max_limit_hint;
    uint64_t sqrt_limit_hint;
    bool reported_two;
    bool focus_active;

    /* Active GraphWalk arenas (16B hot + 512B cold) */
    WalkHot *hot;
    WalkCold *cold;
    uint32_t walk_count;
    uint32_t walk_cap;

    /* Dormant prime FIFO (for primes >17 whose p^2 hasn't entered window yet) */
    DormantPrime *dormant;
    uint32_t dormant_count;
    uint32_t dormant_head;
    uint32_t dormant_cap;

    /* Telemetry */
    uint64_t splits;
    uint64_t wasted_hits;
    uint64_t lca_climb_steps;
    uint64_t deferred_strikes;
    uint64_t gap_subtree_skips;
    uint64_t palindromic_strikes;

    SIEVE_HOOK_FIELD
} ZipperSieve;

ZipperSieve *zipper_sieve_open(uint64_t max_limit_hint, const SieveHooks *hooks);
int zipper_sieve_next(ZipperSieve *s, uint64_t limit, uint64_t *prime_out);
void zipper_sieve_telemetry(const ZipperSieve *s, ZipperTelemetry *out);
void zipper_sieve_close(ZipperSieve *s);

/* Build full W_p (and H_p) via 50%-strike Dihedral Palindromic Involution */
uint32_t zipper_build_palindromic_wheel(WheelDag *dag, uint32_t max_prime,
                                        uint64_t *strikes_out);

/* =========================================================================
   2. Single-Cursor Stage-Capped Lazy Wheel Builder (ZipperWheelBuilder)
      Used for exact canonical Root-ID isomorphism against eager_wheel(p),
      step-by-step prefix-to-cursor verification, and fault-injection hooks.
   ========================================================================= */

typedef struct {
    WheelDag *dag;
    bool owns_dag;
    uint32_t max_stage_prime;
    uint32_t active_prime;
    uint32_t current_period_root;
    uint32_t completed_wheel_ref;
    uint64_t period_extent;
    uint64_t cursor_pos;     /* Next unconsumed integer index (0, 1, 2, ...) */
    uint64_t focus_consumed; /* Consumed cells inside current GAP focus */

    ZipFrame stack[64];
    uint32_t depth;
    uint32_t focus_ref;
    uint32_t due_here;

    WalkHot *hot;
    WalkCold *cold;
    uint32_t walk_count;
    uint32_t walk_cap;

    /* Persistent completed stage wheels W_2, W_3, ..., W_{<p} */
    uint32_t stage_primes[64];
    uint32_t stage_wheels[64];
    uint32_t stage_count;

    /* Negative-control fault injection switches (all false in normal operation) */
    bool bug_off_by_one_wrap;
    bool bug_wrong_source_wheel;

    uint64_t deferred_strikes;
    uint64_t wasted_hits;

    SIEVE_HOOK_FIELD
} ZipperWheelBuilder;

bool zipper_wheel_builder_init(ZipperWheelBuilder *wb, WheelDag *shared_dag,
                               uint32_t max_stage_prime, const SieveHooks *hooks);
/* Advances the single foreground Zipper cursor so indices [0 .. inclusive_pos]
   have all been visited and updated lazily up to inclusive_pos. */
bool zipper_wheel_step_to(ZipperWheelBuilder *wb, uint64_t inclusive_pos);
uint32_t zipper_wheel_finish_period(ZipperWheelBuilder *wb);
void zipper_wheel_builder_destroy(ZipperWheelBuilder *wb);

#endif /* ZIPPER_WHEEL_SIEVE_H */
