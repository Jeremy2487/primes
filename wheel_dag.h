#ifndef WHEEL_DAG_H
#define WHEEL_DAG_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Persistent Canonical Wheel-DAG (`poc5` / `poc6` shared wheel builder):
 *   W_2 = Concat(Gap(1), Open) = [0, 1]
 *   W_{p_{i+1}} = Strike(Repeat(p_{i+1}, W_{p_i}), p_{i+1}, 0)
 *
 * All adjacent `Gap` leaves coalesce automatically across `Concat` seams so
 * closed runs collapse into single `Gap(extent)` nodes (`0` visits to closed
 * positions during flattening).
 */

typedef enum WheelNodeKind {
    WDAG_OPEN   = 1,
    WDAG_GAP    = 2,
    WDAG_CONCAT = 3,
    WDAG_REPEAT = 4
} WheelNodeKind;

typedef struct WheelNode {
    uint64_t extent;     /* Integer span covered by this subtree            */
    uint64_t open_count; /* Exact count of surviving Open(1) positions      */
    uint32_t left;       /* CONCAT: left_id; REPEAT: child_id               */
    uint32_t right;      /* CONCAT: right_id; REPEAT: repeat_count          */
    uint8_t  kind;       /* WheelNodeKind                                   */
    uint8_t  all_gap;    /* 1 iff open_count == 0 (coalesced Gap(extent))   */
    uint16_t reserved;
} WheelNode;

typedef struct WheelMemoEntry {
    uint64_t key;        /* ((uint64_t)node_id << 32) | phase               */
    uint32_t result_id;  /* 0 = empty slot                                  */
    uint32_t pad;
} WheelMemoEntry;

typedef struct WheelDag {
    WheelNode      *nodes;
    uint32_t        node_len;
    uint32_t        node_cap;
    uint32_t        open_leaf_id;

    WheelMemoEntry *memo;
    uint32_t        memo_cap;
    uint32_t        memo_used;

    /* Honest Word-RAM elementary operation counters */
    uint64_t        dag_alloc_ops;
    uint64_t        dag_strike_visits;
    uint64_t        dag_memo_hits;
    uint64_t        dag_coalesce_ops;
    uint64_t        dag_flatten_ops;
} WheelDag;

typedef struct CompiledWheel {
    uint32_t  B;                /* Primorial period p_b#                    */
    uint32_t  phi_B;            /* Euler totient phi(B)                     */
    uint32_t  p_b;              /* Highest prime in completed wheel         */
    uint32_t  num_base_primes;
    uint32_t  base_primes[16];
    uint32_t  root_id;
    uint32_t *spokes;           /* Sorted Open offsets r in [0, B)          */
    uint64_t  build_elem_ops;   /* Total Word-RAM ops to build & flatten    */
} CompiledWheel;

bool     wheel_dag_init(WheelDag *dag, uint32_t initial_node_cap);
void     wheel_dag_free(WheelDag *dag);

uint32_t wheel_dag_make_gap(WheelDag *dag, uint64_t extent);
uint32_t wheel_dag_make_concat(WheelDag *dag, uint32_t left_id, uint32_t right_id);
uint32_t wheel_dag_make_repeat(WheelDag *dag, uint32_t count, uint32_t child_id);
uint32_t wheel_dag_build_w2(WheelDag *dag);

uint64_t wheel_dag_kth_open(WheelDag *dag, uint32_t root_id, uint64_t k);
uint32_t wheel_dag_strike(WheelDag *dag, uint32_t root_id, uint32_t prime, uint32_t phase);
size_t   wheel_dag_flatten(WheelDag *dag, uint32_t root_id, uint32_t *spokes_out, size_t cap);

bool     wheel_compile_dynamic(uint64_t max_period, CompiledWheel *out_wheel, WheelDag *opt_keep_dag);
void     wheel_compiled_free(CompiledWheel *wheel);

#ifdef __cplusplus
}
#endif

#endif /* WHEEL_DAG_H */
