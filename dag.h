#ifndef DAG_H
#define DAG_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

__extension__ typedef unsigned __int128 u128;

typedef uint32_t NodeId;

enum {
    DAG_EMPTY_ID   = 0u,
    DAG_ZERO_ID    = 1u,
    DAG_ONE1_ID    = 2u,
    DAG_MAX_FANOUT = 64u
};

typedef enum {
    DAG_NODE_UNUSED = 0,
    DAG_NODE_ZERO   = 1,
    DAG_NODE_ONE    = 2,
    DAG_NODE_BRANCH = 3
} DagNodeKind;

typedef struct {
    u128     span;
    NodeId   left;
    NodeId   right;
    NodeId   next_hash;
    uint32_t jump_idx;
    uint8_t  kind;
    uint8_t  starts_one;
    uint8_t  ends_one;
    uint8_t  jump_built_depth;
} DagNode;

/* Multi-level compressed upper-DAG jump descriptor (fanout <= 64 = word scale) */
typedef struct {
    NodeId  orig_branch;
    NodeId  orig_left;
    NodeId  orig_right;
    uint8_t left_ref;   /* < DAG_MAX_FANOUT: children[ref]; >= DAG_MAX_FANOUT: temp[ref - 64] */
    uint8_t right_ref;
} DagJumpInternal;

typedef struct {
    NodeId          root_branch;
    uint8_t         fanout;
    uint8_t         internal_count;
    bool            equal_spans;
    u128            uniform_child_span;
    NodeId          children[DAG_MAX_FANOUT];
    u128            cum_end[DAG_MAX_FANOUT];
    DagJumpInternal internals[DAG_MAX_FANOUT];
} DagJumpDesc;

typedef struct {
    bool     fault_phase_wrap_off_by_one;
    bool     fault_disable_seam_merge;
    bool     fault_leak_early_squares;
    bool     alloc_limit_enabled;
    uint64_t fail_alloc_after;
    uint64_t alloc_calls;
} DagFaultConfig;

typedef struct {
    uint64_t nodes_allocated;
    uint64_t hash_cons_hits;
    uint64_t branch_clones;
    uint64_t zero_to_one_flips;
    uint64_t one_merges;
    uint64_t unmodified_branch_exits;
    uint64_t promise_branch_skips;
    uint64_t promise_marked_hits;
    uint64_t memo_hits;
    uint64_t memo_stores;
    uint64_t children_visited_on_discover_or_extend;
    uint64_t zipper_steps_down;
    uint64_t zipper_steps_up;
    uint64_t zipper_steps_sideways;
    uint64_t promise_frame_ops;
    uint64_t mul_zipper_ops;
    uint64_t hash_probes;
    uint64_t seam_spine_steps;
    uint64_t jump_descs_built;
    uint64_t jump_build_steps;
} DagStats;

typedef enum {
    DAG_OK  = 0,
    DAG_ERR_OOM = -1,
    DAG_ERR_INVALID = -2
} DagStatus;

typedef struct {
    NodeId   node_id;
    uint32_t reserved;
    uint64_t prime;
    uint64_t phase;
    NodeId   result_id;
    uint32_t occupied;
} DagMemoEntry;

typedef struct {
    DagNode        *nodes;
    size_t          node_count;
    size_t          node_cap;

    NodeId         *buckets;
    size_t          bucket_cap;

    DagMemoEntry   *memo;
    size_t          memo_count;
    size_t          memo_cap;

    DagJumpDesc    *jumps;
    size_t          jump_count;
    size_t          jump_cap;

    /* Stage 2 upper-path jump depth:
     *   0 = dynamic word-scale D(n) = clamp(floor(log2(log2(n))), 3, 6) -> B(n) = Theta(log n)
     *   1 = pure 2-way Stage 1 baseline (no compressed jumps)
     *   2..6 = fixed fanout B = 2^D (4, 8, 16, 32, 64) */
    unsigned        upper_jump_depth;
    uint64_t        min_jump_span;

    DagFaultConfig  faults;
    DagStats        stats;
} DagArena;

/* Lifecycle & Fault-Injectable Allocator */
DagStatus dag_arena_init(DagArena *arena, size_t initial_node_cap, const DagFaultConfig *faults);
void      dag_arena_free(DagArena *arena);
void     *dag_malloc(DagArena *arena, size_t bytes);
void     *dag_calloc(DagArena *arena, size_t count, size_t elem_size);
void      dag_free_mem(void *ptr);

uint64_t  dag_total_elementary_ops(const DagStats *s);
size_t    dag_arena_memory_bytes(const DagArena *arena);
unsigned  dag_choose_jump_depth(const DagArena *arena, uint64_t limit_n);
DagStatus dag_get_or_build_jump(
    DagArena *arena,
    NodeId    branch_id,
    unsigned  target_depth,
    uint32_t *out_jump_idx
);

/* Canonical Node Interning & Seam Merging */
DagStatus dag_intern_one(DagArena *arena, u128 span, NodeId *out_id);
DagStatus dag_intern_branch_raw(DagArena *arena, NodeId left, NodeId right, NodeId *out_id);
DagStatus dag_seam_join(DagArena *arena, NodeId left, NodeId right, NodeId *out_id);
DagStatus dag_repeat(DagArena *arena, NodeId child, uint64_t count, NodeId *out_id);
DagStatus dag_crop_prefix(DagArena *arena, NodeId root, u128 prefix_len, NodeId *out_id);
DagStatus dag_point_mark_one(DagArena *arena, NodeId root, u128 offset, NodeId *out_id);

/* Read-only Queries & Structural Audits */
int       dag_lookup(const DagArena *arena, NodeId root, u128 offset);
bool      dag_memo_get(DagArena *arena, NodeId node_id, uint64_t prime, uint64_t phase, NodeId *out_id);
DagStatus dag_memo_put(DagArena *arena, NodeId node_id, uint64_t prime, uint64_t phase, NodeId res_id);
DagStatus dag_apply_periodic_promise(
    DagArena *arena,
    NodeId    node_id,
    uint64_t  prime,
    u128      phase,
    NodeId   *out_id,
    u128     *out_next_phase
);

typedef struct {
    u128 width;
    bool is_one;
} DagRun;

DagStatus dag_collect_runs(DagArena *arena, NodeId root, DagRun **out_runs, size_t *out_count);
DagStatus dag_audit_wheel(
    DagArena *arena,
    NodeId    root,
    u128     *out_zero_count,
    size_t   *out_distinct_nodes,
    size_t   *out_tree_leaves,
    bool     *out_has_adjacent_ones,
    bool     *out_is_palindromic
);

/* Lazy Multi-Stage Logical Wheel (supports > 2^64 periods such as 53#) */
typedef struct {
    DagArena *arena;
    NodeId    base_root;
    uint64_t  primes[64];
    NodeId    stage_roots[64];
    size_t    stage_count;
    u128      period;
} LazyWheel;

DagStatus lazy_wheel_init(LazyWheel *lw, DagArena *arena);
DagStatus lazy_wheel_extend(LazyWheel *lw, uint64_t prime);
DagStatus lazy_wheel_query(LazyWheel *lw, u128 position, int *out_is_marked);

#endif /* DAG_H */
