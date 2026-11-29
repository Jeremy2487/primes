#ifndef ZIPPER_WHEEL_SIEVE_H
#define ZIPPER_WHEEL_SIEVE_H

#include "sieve_hooks.h"
#include "wheel_dag.h"
#include "wide_dag.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* =========================================================================
   POC2: Wide 16-ary Parallel-Comparator + Exponential-Finger-LCA +
         Dynamic Growing Palindromic-Wheel Zipper Sieve
   - 16-byte L1-resident WalkHot intrusive slot-parked routing records
   - 128-byte ZipFrame16 Huet Zipper stack with monotone sub_end spans
     for O(log log p) Exponential Finger LCA search + 16 slot_waiters[]
   - Branchless 16-lane ARM NEON parallel child-slot resolution (0 sibling
     re-scans, 0 integer-coordinate arrays, 0 heaps, 0 mul/madd/div/rem)
   - Dynamic palindromic wheel promotion through W_19 (9,699,690) and beyond
   - O(1) strike-free subtree skipping in zipper_sieve_count() via node_opens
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
    uint64_t step_inline[19];
} WalkCold;

_Static_assert(sizeof(WalkCold) == 512, "WalkCold must be 512 bytes (power of 2)");

/* 32-byte binary Huet Zipper frame (used by canonical ZipperWheelBuilder) */
typedef struct {
    uint64_t right_extent;
    uint64_t start_pos;
    uint32_t built_left;
    uint32_t right_ref;
    uint32_t right_waiters;
    uint32_t in_right;
} ZipFrame;

_Static_assert(sizeof(ZipFrame) == 32, "ZipFrame must be 32 bytes (power of 2)");

/* 128-byte Wide 16-ary Huet Zipper frame (indexed via depth << 7) */
typedef struct {
    uint64_t sub_start;
    uint64_t sub_end;
    uint32_t node_id;
    uint32_t cur_slot;
    uint32_t arity;
    uint32_t waiter_mask;
    uint32_t slot_waiters[16];
    uint8_t pad[32];
} ZipFrame16;

_Static_assert(sizeof(ZipFrame16) == 128, "ZipFrame16 must be 128 bytes (power of 2)");

/* 16-byte dormant prime entry */
typedef struct {
    uint64_t prime;
    uint64_t square;
} DormantPrime;

_Static_assert(sizeof(DormantPrime) == 16, "DormantPrime must be 16 bytes (power of 2)");

typedef struct {
    uint64_t wide_cmps;         /* 16-way parallel comparator evaluations */
    uint64_t wasted_hits;       /* Duplicate or closed-leaf hits (always 0) */
    uint64_t lca_probes;        /* Exponential finger search probes */
    uint64_t deferred_strikes;  /* Unique-SPF composite strikes */
    uint64_t subtree_skips;     /* Strike-free GAP / WideNode16 skips */
    uint64_t palindromic_strikes;
    uint64_t dag_nodes_created;
    uint64_t wide_nodes_created;
    uint32_t max_base_prime;
    size_t peak_memory_bytes;
} ZipperTelemetry;

typedef struct ZipperChunkBank ZipperChunkBank;

typedef struct {
    WheelDag dag;
    WideDag wdag;
    ZipperChunkBank *chunks;

    /* Completed primorial wheel & half-wheel for dynamic palindromic promotion */
    uint32_t base_wheel_ref;
    uint32_t base_half_ref;
    uint32_t wide_base_ref;
    uint64_t base_period;
    uint32_t base_prime;
    uint32_t epoch_stage;

    /* Foreground Wide 16-ary Huet Zipper state */
    ZipFrame16 wstack[16];
    uint32_t wdepth;
    uint32_t focus_ref;      /* Current leaf WideRef (OPEN or GAP) */
    uint32_t due_here;       /* WalkHot due at current leaf */
    uint32_t overflow_waiters;
    uint64_t win_start;      /* Integer start of current window */
    uint64_t win_rel;        /* Relative offset inside current window */
    uint64_t win_ext;        /* Total span of current window */
    uint64_t max_limit_hint;
    uint64_t sqrt_limit_hint;
    bool reported_two;
    bool focus_active;

    /* Active GraphWalk arenas (16B hot + 512B cold) */
    WalkHot *hot;
    WalkCold *cold;
    uint32_t walk_count;
    uint32_t walk_cap;

    /* Dormant prime FIFO */
    DormantPrime *dormant;
    uint32_t dormant_count;
    uint32_t dormant_head;
    uint32_t dormant_cap;

    /* Telemetry */
    uint64_t wide_cmps;
    uint64_t wasted_hits;
    uint64_t lca_probes;
    uint64_t deferred_strikes;
    uint64_t subtree_skips;
    uint64_t palindromic_strikes;

    SIEVE_HOOK_FIELD
} ZipperSieve;

ZipperSieve *zipper_sieve_open(uint64_t max_limit_hint, const SieveHooks *hooks);
int zipper_sieve_next(ZipperSieve *s, uint64_t limit, uint64_t *prime_out);
/* Pure sublinear subtree-skipping prime counter: skips entire strike-free
   WideNode16 subtrees in O(1) via node_opens once past sqrt(limit)! */
uint64_t zipper_sieve_count(uint64_t limit, ZipperTelemetry *tel_out);
void zipper_sieve_telemetry(const ZipperSieve *s, ZipperTelemetry *out);
void zipper_sieve_close(ZipperSieve *s);

uint32_t zipper_build_palindromic_wheel(WheelDag *dag, uint32_t max_prime,
                                        uint64_t *strikes_out);

/* =========================================================================
   Canonical Stage-Capped Binary Lazy Wheel Builder (for Eager Oracle Suite)
   ========================================================================= */

typedef struct {
    WheelDag *dag;
    bool owns_dag;
    uint32_t max_stage_prime;
    uint32_t active_prime;
    uint32_t current_period_root;
    uint32_t completed_wheel_ref;
    uint64_t period_extent;
    uint64_t cursor_pos;
    uint64_t focus_consumed;

    ZipFrame stack[64];
    uint32_t depth;
    uint32_t focus_ref;
    uint32_t due_here;

    WalkHot *hot;
    WalkCold *cold;
    uint32_t walk_count;
    uint32_t walk_cap;

    uint32_t stage_primes[64];
    uint32_t stage_wheels[64];
    uint32_t stage_count;

    bool bug_off_by_one_wrap;
    bool bug_wrong_source_wheel;

    uint64_t deferred_strikes;
    uint64_t wasted_hits;

    SIEVE_HOOK_FIELD
} ZipperWheelBuilder;

bool zipper_wheel_builder_init(ZipperWheelBuilder *wb, WheelDag *shared_dag,
                               uint32_t max_stage_prime, const SieveHooks *hooks);
bool zipper_wheel_step_to(ZipperWheelBuilder *wb, uint64_t inclusive_pos);
uint32_t zipper_wheel_finish_period(ZipperWheelBuilder *wb);
void zipper_wheel_builder_destroy(ZipperWheelBuilder *wb);

#endif /* ZIPPER_WHEEL_SIEVE_H */
