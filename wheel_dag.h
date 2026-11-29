#ifndef ZIPPER_WHEEL_DAG_H
#define ZIPPER_WHEEL_DAG_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Canonical Persistent Confluent Wheel DAG.
   - All structs indexed in arrays are power-of-2 sized (WheelNode = 32B)
     so compiled object code emits zero hardware mul/madd/div/rem opcodes.
   - NodeRef encodes (node_id << 1) | mirror_bit, giving O(1) zero-copy
     dihedral palindromic involution (gcd(x, p#) = gcd(p# - x, p#)).
   - Extents saturate cleanly at WHEEL_SPAN_INF (2^62) so symbolic primorial
     wheels past 2000+ bits (e.g. W_1481, > 2^2056) never overflow uint64_t
     while preserving exact O(1) short-circuit navigation on prefixes. */

#define WHEEL_SPAN_INF (UINT64_C(1) << 62)
#define WHEEL_GAP32_INF UINT32_C(0x7fffffff)

enum {
    WHEEL_NONE = 0,
    WHEEL_OPEN = 1,
    WHEEL_GAP = 2,
    WHEEL_CONCAT = 3
};

#define REF_NONE UINT32_C(0)
#define EDGE_MIRROR UINT32_C(1)
#define MAKE_REF(id, rev) (((uint32_t)(id) << 1) | ((uint32_t)(rev) & UINT32_C(1)))
#define REF_ID(ref) ((ref) >> 1)
#define REF_REV(ref) ((ref) & UINT32_C(1))

/* 32-byte power-of-2 persistent DAG node (indexed via id << 5). */
typedef struct {
    uint64_t extent;
    uint32_t first_gap;
    uint32_t last_gap;
    uint32_t left;
    uint32_t right;
    uint32_t hash_next;
    uint32_t kind;
} WheelNode;

_Static_assert(sizeof(WheelNode) == 32, "WheelNode must be 32 bytes (power of 2)");

typedef struct {
    WheelNode *nodes;
    uint32_t node_count;
    uint32_t node_cap;
    uint32_t frozen_id; /* Nodes >= frozen_id may be updated transiently when unshared */

    uint32_t small_gaps[2048];
    uint32_t *gap_buckets;
    uint32_t gap_mask;
    uint32_t gap_entries;

    uint32_t *concat_buckets;
    uint32_t concat_mask;
    uint32_t concat_entries;

    uint32_t ref_open; /* Canonical OPEN(1) ref */
    uint32_t ref_seed; /* Canonical W_2 = Concat(GAP(1), OPEN(1)) ref */

    /* Structural telemetry */
    uint64_t nodes_created;
    uint64_t hash_dedups;
    uint64_t seam_merges;
    bool coalesce_seams; /* Always true in normal operation; toggled only by negative control */
} WheelDag;

bool wheel_dag_init(WheelDag *dag, uint32_t initial_node_cap);
void wheel_dag_destroy(WheelDag *dag);

static inline uint64_t wheel_sat_add(uint64_t a, uint64_t b)
{
    if (a >= WHEEL_SPAN_INF || b >= WHEEL_SPAN_INF)
        return WHEEL_SPAN_INF;
    uint64_t s = a + b;
    return (s < a || s >= WHEEL_SPAN_INF) ? WHEEL_SPAN_INF : s;
}

static inline uint32_t wheel_sat_gap32(uint64_t w)
{
    return w >= WHEEL_GAP32_INF ? WHEEL_GAP32_INF : (uint32_t)w;
}

/* Zero-multiply binary shift-and-add product (saturating at WHEEL_SPAN_INF).
   Compiler barrier blocks scalar-evolution from synthesizing mul/madd. */
static inline uint64_t wheel_shift_add_mul(uint64_t a, uint64_t b)
{
    uint64_t acc = 0;
    while (b != 0) {
#if defined(__clang__) || defined(__GNUC__)
        __asm__("" : "+r"(acc), "+r"(a), "+r"(b));
#endif
        if (b & UINT64_C(1))
            acc = wheel_sat_add(acc, a);
        a = wheel_sat_add(a, a);
        b >>= 1;
    }
    return acc;
}

static inline const WheelNode *wheel_node(const WheelDag *dag, uint32_t ref)
{
    return &dag->nodes[REF_ID(ref)];
}

static inline uint64_t wheel_extent(const WheelDag *dag, uint32_t ref)
{
    return ref ? dag->nodes[REF_ID(ref)].extent : 0;
}

static inline uint32_t wheel_kind(const WheelDag *dag, uint32_t ref)
{
    return ref ? dag->nodes[REF_ID(ref)].kind : WHEEL_NONE;
}

/* O(1) Dihedral Mirror Involution: leaves (OPEN and GAP) are self-palindromic
   so canonical leaf refs keep rev == 0; CONCAT flips bit 0. */
static inline uint32_t wheel_mirror(const WheelDag *dag, uint32_t ref)
{
    if (!ref)
        return REF_NONE;
    if (dag->nodes[REF_ID(ref)].kind != WHEEL_CONCAT)
        return ref & ~EDGE_MIRROR;
    return ref ^ EDGE_MIRROR;
}

static inline uint32_t wheel_left(const WheelDag *dag, uint32_t ref)
{
    const WheelNode *n = &dag->nodes[REF_ID(ref)];
    return REF_REV(ref) ? wheel_mirror(dag, n->right) : n->left;
}

static inline uint32_t wheel_right(const WheelDag *dag, uint32_t ref)
{
    const WheelNode *n = &dag->nodes[REF_ID(ref)];
    return REF_REV(ref) ? wheel_mirror(dag, n->left) : n->right;
}

static inline uint64_t wheel_first_gap(const WheelDag *dag, uint32_t ref)
{
    if (!ref)
        return 0;
    const WheelNode *n = &dag->nodes[REF_ID(ref)];
    if (n->kind == WHEEL_GAP)
        return n->extent;
    return REF_REV(ref) ? n->last_gap : n->first_gap;
}

static inline uint64_t wheel_last_gap(const WheelDag *dag, uint32_t ref)
{
    if (!ref)
        return 0;
    const WheelNode *n = &dag->nodes[REF_ID(ref)];
    if (n->kind == WHEEL_GAP)
        return n->extent;
    return REF_REV(ref) ? n->first_gap : n->last_gap;
}

/* Highest power of 2 strictly less than count (for count >= 2).
   Used identically by Repeat, Eager Oracle, and Lazy Zipper spine wrapping
   so eager and lazy builds produce 100% identical binary tree topologies. */
static inline uint64_t wheel_split_left_copies(uint64_t count)
{
    uint64_t p2 = 1;
    uint64_t rem = count - 1;
    while (rem > 1) {
        rem >>= 1;
        p2 <<= 1;
    }
    return p2;
}

uint32_t wheel_dag_gap(WheelDag *dag, uint64_t width);
uint32_t wheel_dag_raw_concat(WheelDag *dag, uint32_t left_ref, uint32_t right_ref);
uint32_t wheel_dag_concat(WheelDag *dag, uint32_t left_ref, uint32_t right_ref);
uint32_t wheel_dag_repeat(WheelDag *dag, uint32_t child_ref, uint64_t count);

/* Palindromic wheel closure: given half-wheel H_p on [0, p#/2) (where index 0
   is GAP(1) and [1, p#/2) is the lower half of [1, p# - 1]), constructs the
   full period W_p on [0, p#) in O(1) time and +0 extra interior subtree nodes:
   body = strip_first_gap_1(H_p) on [1, p#/2), and
   W_p = Concat(GAP(1), Concat(body, Mirror(body)))? Wait:
   [1, p# - 1] has odd length p# - 1 = 2*(p#/2) - 1!
   Specifically: [0, p#/2) has length M = p#/2 (indices 0 .. M-1).
   [1, M-1] has length M - 1, index M is GAP(1) (since M = p#/2 is divisible by 3
   for all p >= 5, and for p = 3, M = 3 is divisible by 3!), and [M+1, 2M-1] is
   the exact palindrome Mirror([1, M-1])!
   Check: 1 + (M - 1) + 1 + (M - 1) = 2M = p#! */
uint32_t wheel_dag_close_palindrome(WheelDag *dag, uint32_t half_wheel_ref);

size_t wheel_dag_memory_bytes(const WheelDag *dag);

#endif /* ZIPPER_WHEEL_DAG_H */
