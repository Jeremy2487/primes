#ifndef ZIPPER_WHEEL_SIEVE_H
#define ZIPPER_WHEEL_SIEVE_H

#include "sieve_hooks.h"
#include "wheel_dag.h"
#include "wide_dag.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* =========================================================================
   POC4: Uncapped Dynamic K(n) = 16^D(n) Super-Node + Finger-LCA +
         SpokeChunkBank + Lock-Free Multi-Core Subtree Zipper Sieve
   - Dynamic K(n) = 16^D(n) = 2^{Theta((log log n)^2)} coalesced-spoke
     super-nodes with zero-memset 64-ary hierarchical bitmask pyramid
     (O(1) entry + O(1) __builtin_ctzll multi-spoke jumps up to 16.7M spokes)
   - Ties the Theta(n / log log n) Big-O record in wide-comparator ops
     with no 256-spoke ceiling
   - Intra-SuperDyn O(1) fast-path + O(log log p) Exponential Finger LCA
   - SpokeChunkBank 16-ary persistent COW multiplier DAG (256B WalkCold,
     P_max(c) reader-horizon pruning, 0 wasted hits)
   - Lock-free parallel subtree evaluation across Apple Silicon / POSIX cores
   - 0 coordinate bit-arrays, 0 radix buckets, 0 heaps, 0 mul/madd/div/rem
   ========================================================================= */

#define WALK_NONE UINT32_MAX

/* 16-byte hot routing node (4 per 64B cache line, indexed via id << 4) */
typedef struct {
    uint64_t ordinary;
    uint32_t next_walk;
    uint32_t cold_id;
} WalkHot;

_Static_assert(sizeof(WalkHot) == 16, "WalkHot must be 16 bytes (power of 2)");

/* 256-byte cold Multiplier-Zipper state for SpokeChunkBank / Periodic wheels
   (indexed via id << 8, L1/L2 cache resident!) */
typedef struct {
    const uint16_t *cur_offs;    /*  8 B: active MLeaf16 id handle */
    const uint8_t *per_hgaps;    /*  8 B: periodic spoke half-gaps (for p <= 13) */
    uint64_t prime;              /*  8 B */
    uint64_t two_prime;          /*  8 B */
    uint64_t *step_ext;          /*  8 B: overflow table if hgap >= 21 */
    uint32_t ver_idx;            /*  4 B: SpokeChunkBank version index */
    uint32_t chunk_idx;          /*  4 B: SpokeChunkBank chunk index */
    int32_t prev_off;            /*  4 B: previous chunk-relative survivor offset */
    uint32_t step_ext_cap;       /*  4 B */
    uint32_t per_idx;            /*  4 B */
    uint32_t per_len;            /*  4 B */
    uint32_t m_node[4];          /* 16 B: 16-ary COW multiplier DAG spine */
    uint8_t m_slot[4];           /*  4 B: slot index along m_node[0..3] */
    uint8_t mdepth;              /*  1 B */
    uint8_t cur_idx;             /*  1 B */
    uint8_t cur_len;             /*  1 B */
    uint8_t is_periodic;         /*  1 B */
    uint64_t step_even[21];      /* 168 B: 2*p * k for k = 0..20 -> TOTAL = 256 B */
} WalkCold;

_Static_assert(sizeof(WalkCold) == 256, "WalkCold must be 256 bytes (power of 2)");

/* 8-byte binary Multiplier-Zipper frame (used by canonical ZipperWheelBuilder) */
typedef struct {
    uint32_t right_ref;
    uint32_t pad;
} MZipFrame;

_Static_assert(sizeof(MZipFrame) == 8, "MZipFrame must be 8 bytes (power of 2)");

/* 512-byte binary WalkCold (used by canonical ZipperWheelBuilder oracle tests) */
typedef struct {
    uint64_t prime;
    uint64_t two_prime;
    uint64_t *step_ext;
    uint32_t mdepth;
    uint32_t ver_idx;
    uint32_t step_ext_cap;
    uint32_t pad0;
    MZipFrame mstack[40];
    uint64_t step_inline[19];
} WalkColdBin;

_Static_assert(sizeof(WalkColdBin) == 512, "WalkColdBin must be 512 bytes (power of 2)");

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

/* 128-byte Upper 16-ary Huet Zipper spine frame (indexed via depth << 7) */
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

/* Dynamic K(n)-Spoke Huet Zipper Leaf-Parent Frame with zero-memset 64-ary
   4-level bitmask pyramid (supports K up to 64^4 = 16,777,216 spokes in O(1)). */
typedef struct {
    uint64_t sub_start;
    uint64_t sub_end;
    uint64_t root_mask;          /* Summary bitmask over l2_mask[0..63] */
    uint64_t *l0_mask;           /* [cap_arity / 64] */
    uint64_t *l1_mask;           /* [cap_arity / 4096] */
    uint64_t *l2_mask;           /* [cap_arity / 262144] */
    uint32_t *slot_waiters;      /* [cap_arity] */
    uint32_t super_id;
    uint32_t cur_slot;
    uint32_t arity;
    uint32_t cap_arity;
    uint32_t active;
} ZipFrameDyn;

/* 16-byte dormant prime entry */
typedef struct {
    uint64_t prime;
    uint64_t square;
} DormantPrime;

_Static_assert(sizeof(DormantPrime) == 16, "DormantPrime must be 16 bytes (power of 2)");

typedef struct {
    uint64_t wide_cmps;         /* K(n)-wide super-node / 16-way upper-node resolutions */
    uint64_t simd_stages;       /* Individual 16-lane NEON stage compares executed */
    uint64_t wasted_hits;       /* Duplicate or closed-leaf hits (always 0) */
    uint64_t lca_probes;        /* Intra-SuperDyn + Exponential Finger LCA probes */
    uint64_t deferred_strikes;  /* Unique-SPF composite strikes */
    uint64_t subtree_skips;     /* O(1) strike-free spoke-run & subtree skips */
    uint64_t palindromic_strikes;
    uint64_t dag_nodes_created;
    uint64_t wide_nodes_created;
    uint32_t max_base_prime;
    uint32_t threads_used;
    uint32_t super_arity;       /* Active dynamic branching width K(n) = 16^D(n) */
    uint32_t super_depth;       /* Active dynamic super-node stage depth D(n) */
    size_t peak_memory_bytes;
} ZipperTelemetry;

typedef struct SpokeChunkBank SpokeChunkBank;

typedef struct {
    WideDag wdag;
    const WideDag *dag_view;     /* Points to &wdag (1T) or shared WideDag (worker) */
    SpokeChunkBank *chunks;
    bool owns_chunks;

    /* Periodic spoke half-gap tables for small primes (p <= 13) */
    uint8_t *w7_hgaps;
    uint8_t *w11_hgaps;
    uint8_t *base_hgaps;
    uint64_t base_phi;
    uint64_t base_period;
    uint32_t wide_base_ref;
    uint32_t base_prime;
    uint32_t epoch_stage;
    uint32_t small_idx;          /* Emits {2, 3, ..., base_prime} before spokes */

    /* Foreground Upper 16-ary Spine + Dynamic K(n)-Spoke Leaf Frame */
    ZipFrame16 ustack[16];
    uint32_t udepth;
    ZipFrameDyn lframe;
    uint32_t due_here;
    uint32_t overflow_waiters;
    uint64_t win_start;
    uint64_t win_rel;
    uint64_t win_ext;
    uint64_t max_limit_hint;
    uint64_t sqrt_limit_hint;
    bool focus_active;
    bool has_pending_leaf;

    /* Active GraphWalk arenas (16B hot + 256B cold) */
    WalkHot *hot;
    WalkCold *cold;
    uint32_t walk_count;
    uint32_t walk_cap;

    /* Dormant prime FIFO (used in dynamic unbounded window mode) */
    DormantPrime *dormant;
    uint32_t dormant_count;
    uint32_t dormant_head;
    uint32_t dormant_cap;

    /* Telemetry */
    uint64_t wide_cmps;
    uint64_t simd_stages;
    uint64_t wasted_hits;
    uint64_t lca_probes;
    uint64_t deferred_strikes;
    uint64_t subtree_skips;
    uint64_t palindromic_strikes;

    SIEVE_HOOK_FIELD
} ZipperSieve;

ZipperSieve *zipper_sieve_open(uint64_t max_limit_hint, const SieveHooks *hooks);
int zipper_sieve_next(ZipperSieve *s, uint64_t limit, uint64_t *prime_out);
uint64_t zipper_sieve_count(uint64_t limit, ZipperTelemetry *tel_out);
uint64_t zipper_sieve_count_parallel(uint64_t limit, uint32_t threads,
                                     ZipperTelemetry *tel_out);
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
    WalkColdBin *cold;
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
