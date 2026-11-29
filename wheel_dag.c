#include "wheel_dag.h"

#include <stdlib.h>
#include <string.h>

static inline uint32_t mix_u64(uint64_t x)
{
    x ^= x >> 30;
    x ^= x << 19;
    x ^= x >> 27;
    x ^= x << 13;
    x ^= x >> 31;
    return (uint32_t)x;
}

static bool grow_nodes(WheelDag *dag)
{
    uint32_t new_cap = dag->node_cap ? (dag->node_cap << 1) : UINT32_C(4096);
    if (new_cap <= dag->node_cap)
        return false;
    /* sizeof(WheelNode) == 32 (1 << 5) */
    size_t bytes = (size_t)new_cap << 5;
    WheelNode *next = realloc(dag->nodes, bytes);
    if (!next)
        return false;
    dag->nodes = next;
    dag->node_cap = new_cap;
    return true;
}

static uint32_t alloc_node(WheelDag *dag)
{
    if (dag->node_count >= dag->node_cap && !grow_nodes(dag))
        abort();
    uint32_t id = dag->node_count++;
    ++dag->nodes_created;
    return id;
}

static void rehash_gaps(WheelDag *dag)
{
    uint32_t new_cap = (dag->gap_mask + 1u) << 1;
    uint32_t new_mask = new_cap - 1u;
    uint32_t *nb = calloc(new_cap, sizeof(uint32_t));
    if (!nb)
        abort();
    uint32_t old_cap = dag->gap_mask + 1u;
    for (uint32_t i = 0; i < old_cap; ++i) {
        uint32_t id = dag->gap_buckets[i];
        while (id != 0) {
            uint32_t next = dag->nodes[id].hash_next;
            uint32_t slot = mix_u64(dag->nodes[id].extent) & new_mask;
            dag->nodes[id].hash_next = nb[slot];
            nb[slot] = id;
            id = next;
        }
    }
    free(dag->gap_buckets);
    dag->gap_buckets = nb;
    dag->gap_mask = new_mask;
}

static void rehash_concats(WheelDag *dag)
{
    uint32_t new_cap = (dag->concat_mask + 1u) << 1;
    uint32_t new_mask = new_cap - 1u;
    uint32_t *nb = calloc(new_cap, sizeof(uint32_t));
    if (!nb)
        abort();
    uint32_t old_cap = dag->concat_mask + 1u;
    for (uint32_t i = 0; i < old_cap; ++i) {
        uint32_t id = dag->concat_buckets[i];
        while (id != 0) {
            uint32_t next = dag->nodes[id].hash_next;
            uint64_t key = ((uint64_t)dag->nodes[id].left << 32) |
                           (uint64_t)dag->nodes[id].right;
            uint32_t slot = mix_u64(key) & new_mask;
            dag->nodes[id].hash_next = nb[slot];
            nb[slot] = id;
            id = next;
        }
    }
    free(dag->concat_buckets);
    dag->concat_buckets = nb;
    dag->concat_mask = new_mask;
}

bool wheel_dag_init(WheelDag *dag, uint32_t initial_node_cap)
{
    memset(dag, 0, sizeof(*dag));
    uint32_t cap = UINT32_C(4096);
    while (cap < initial_node_cap)
        cap <<= 1;

    dag->nodes = calloc(cap, sizeof(WheelNode));
    uint32_t gcap = UINT32_C(1024);
    uint32_t ccap = UINT32_C(16384);
    dag->gap_buckets = calloc(gcap, sizeof(uint32_t));
    dag->concat_buckets = calloc(ccap, sizeof(uint32_t));
    if (!dag->nodes || !dag->gap_buckets || !dag->concat_buckets) {
        wheel_dag_destroy(dag);
        return false;
    }

    dag->node_cap = cap;
    dag->gap_mask = gcap - 1u;
    dag->concat_mask = ccap - 1u;
    dag->coalesce_seams = true;

    /* Node 0: sentinel NONE */
    dag->node_count = 1;
    dag->nodes[0] = (WheelNode){0};

    /* Node 1: canonical singleton OPEN(1) */
    uint32_t open_id = alloc_node(dag);
    dag->nodes[open_id] = (WheelNode){
        .extent = 1,
        .first_gap = 0,
        .last_gap = 0,
        .left = 0,
        .right = 0,
        .hash_next = 0,
        .kind = WHEEL_OPEN
    };
    dag->ref_open = MAKE_REF(open_id, 0);

    /* Canonical W_2 = Concat(GAP(1), OPEN(1)) = [0, 1] */
    uint32_t g1 = wheel_dag_gap(dag, 1);
    dag->ref_seed = wheel_dag_raw_concat(dag, g1, dag->ref_open);
    dag->frozen_id = dag->node_count;
    return true;
}

void wheel_dag_destroy(WheelDag *dag)
{
    free(dag->nodes);
    free(dag->gap_buckets);
    free(dag->concat_buckets);
    memset(dag, 0, sizeof(*dag));
}

uint32_t wheel_dag_gap(WheelDag *dag, uint64_t width)
{
    if (width == 0)
        return REF_NONE;
    if (width >= WHEEL_SPAN_INF)
        width = WHEEL_SPAN_INF;

    if (width < 2048u) {
        uint32_t cached = dag->small_gaps[width];
        if (cached != 0) {
            ++dag->hash_dedups;
            return cached;
        }
        uint32_t id = alloc_node(dag);
        uint32_t g32 = (uint32_t)width;
        dag->nodes[id] = (WheelNode){
            .extent = width,
            .first_gap = g32,
            .last_gap = g32,
            .left = 0,
            .right = 0,
            .hash_next = 0,
            .kind = WHEEL_GAP
        };
        uint32_t ref = MAKE_REF(id, 0);
        dag->small_gaps[width] = ref;
        return ref;
    }

    uint32_t slot = mix_u64(width) & dag->gap_mask;
    uint32_t cur = dag->gap_buckets[slot];
    while (cur != 0) {
        if (dag->nodes[cur].extent == width) {
            ++dag->hash_dedups;
            return MAKE_REF(cur, 0);
        }
        cur = dag->nodes[cur].hash_next;
    }

    if ((dag->gap_entries << 1) >= dag->gap_mask) {
        rehash_gaps(dag);
        slot = mix_u64(width) & dag->gap_mask;
    }

    uint32_t id = alloc_node(dag);
    uint32_t g32 = wheel_sat_gap32(width);
    dag->nodes[id] = (WheelNode){
        .extent = width,
        .first_gap = g32,
        .last_gap = g32,
        .left = 0,
        .right = 0,
        .hash_next = dag->gap_buckets[slot],
        .kind = WHEEL_GAP
    };
    dag->gap_buckets[slot] = id;
    ++dag->gap_entries;
    return MAKE_REF(id, 0);
}

uint32_t wheel_dag_raw_concat(WheelDag *dag, uint32_t left_ref, uint32_t right_ref)
{
    if (left_ref == REF_NONE)
        return right_ref;
    if (right_ref == REF_NONE)
        return left_ref;

    /* Canonical mirror normalization: if we look up (left_ref, right_ref),
       hash directly on the exact child edge handles. */
    uint64_t key = ((uint64_t)left_ref << 32) | (uint64_t)right_ref;
    uint32_t slot = mix_u64(key) & dag->concat_mask;
    uint32_t cur = dag->concat_buckets[slot];
    while (cur != 0) {
        const WheelNode *n = &dag->nodes[cur];
        if (n->left == left_ref && n->right == right_ref) {
            ++dag->hash_dedups;
            return MAKE_REF(cur, 0);
        }
        cur = n->hash_next;
    }

    if ((dag->concat_entries + (dag->concat_entries >> 1)) >= dag->concat_mask) {
        rehash_concats(dag);
        slot = mix_u64(key) & dag->concat_mask;
    }

    uint64_t ext = wheel_sat_add(wheel_extent(dag, left_ref), wheel_extent(dag, right_ref));
    uint64_t fg64 = wheel_first_gap(dag, left_ref);
    if (wheel_kind(dag, left_ref) == WHEEL_GAP)
        fg64 = wheel_sat_add(fg64, wheel_first_gap(dag, right_ref));

    uint64_t lg64 = wheel_last_gap(dag, right_ref);
    if (wheel_kind(dag, right_ref) == WHEEL_GAP)
        lg64 = wheel_sat_add(wheel_last_gap(dag, left_ref), lg64);

    uint32_t id = alloc_node(dag);
    dag->nodes[id] = (WheelNode){
        .extent = ext,
        .first_gap = wheel_sat_gap32(fg64),
        .last_gap = wheel_sat_gap32(lg64),
        .left = left_ref,
        .right = right_ref,
        .hash_next = dag->concat_buckets[slot],
        .kind = WHEEL_CONCAT
    };
    dag->concat_buckets[slot] = id;
    ++dag->concat_entries;
    return MAKE_REF(id, 0);
}

static uint32_t peel_last_gap(WheelDag *dag, uint32_t ref, uint64_t *gap_out)
{
    if (wheel_kind(dag, ref) == WHEEL_GAP) {
        *gap_out = wheel_extent(dag, ref);
        return REF_NONE;
    }
    uint32_t l = wheel_left(dag, ref);
    uint32_t r = wheel_right(dag, ref);
    uint32_t r_trim = peel_last_gap(dag, r, gap_out);
    if (r_trim == REF_NONE)
        return l;
    return wheel_dag_raw_concat(dag, l, r_trim);
}

static uint32_t replace_first_gap(WheelDag *dag, uint32_t ref, uint64_t merged_width)
{
    if (wheel_kind(dag, ref) == WHEEL_GAP)
        return wheel_dag_gap(dag, merged_width);
    uint32_t l = wheel_left(dag, ref);
    uint32_t r = wheel_right(dag, ref);
    uint32_t l_new = replace_first_gap(dag, l, merged_width);
    return wheel_dag_raw_concat(dag, l_new, r);
}

uint32_t wheel_dag_concat(WheelDag *dag, uint32_t left_ref, uint32_t right_ref)
{
    if (left_ref == REF_NONE)
        return right_ref;
    if (right_ref == REF_NONE)
        return left_ref;

    if (!dag->coalesce_seams)
        return wheel_dag_raw_concat(dag, left_ref, right_ref);

    if (wheel_kind(dag, left_ref) == WHEEL_GAP && wheel_kind(dag, right_ref) == WHEEL_GAP) {
        ++dag->seam_merges;
        return wheel_dag_gap(dag, wheel_sat_add(wheel_extent(dag, left_ref),
                                                wheel_extent(dag, right_ref)));
    }

    uint64_t lg = wheel_last_gap(dag, left_ref);
    uint64_t fg = wheel_first_gap(dag, right_ref);
    if (lg > 0 && fg > 0) {
        ++dag->seam_merges;
        uint64_t peeled = 0;
        uint32_t l_body = peel_last_gap(dag, left_ref, &peeled);
        uint32_t r_merged = replace_first_gap(dag, right_ref, wheel_sat_add(peeled, fg));
        if (l_body == REF_NONE)
            return r_merged;
        return wheel_dag_raw_concat(dag, l_body, r_merged);
    }

    return wheel_dag_raw_concat(dag, left_ref, right_ref);
}

uint32_t wheel_dag_repeat(WheelDag *dag, uint32_t child_ref, uint64_t count)
{
    if (child_ref == REF_NONE || count == 0)
        return REF_NONE;
    if (count == 1)
        return child_ref;
    if (wheel_kind(dag, child_ref) == WHEEL_GAP)
        return wheel_dag_gap(dag, wheel_shift_add_mul(wheel_extent(dag, child_ref), count));

    /* Precompute power-of-2 doublings D[k] = Repeat(2^k, child_ref) in O(log count)
       hash-consed nodes, then fold identically to wheel_split_left_copies(count). */
    uint32_t doublings[64];
    doublings[0] = child_ref;
    uint32_t max_k = 0;
    while ((UINT64_C(1) << max_k) < count && max_k < 62u) {
        doublings[max_k + 1u] = wheel_dag_concat(dag, doublings[max_k], doublings[max_k]);
        ++max_k;
    }
    if ((UINT64_C(1) << max_k) == count)
        return doublings[max_k];

    /* Assemble bits of count from LSB to MSB so every recursive split
       count = high_pow2 + rem matches wheel_split_left_copies(count) exactly! */
    uint32_t acc = REF_NONE;
    for (uint32_t k = 0; k <= max_k; ++k) {
        if ((count >> k) & UINT64_C(1)) {
            if (acc == REF_NONE)
                acc = doublings[k];
            else
                acc = wheel_dag_concat(dag, doublings[k], acc);
        }
    }
    return acc;
}

static uint32_t strip_leading_unit_gap(WheelDag *dag, uint32_t ref)
{
    uint64_t fg = wheel_first_gap(dag, ref);
    if (fg == 0)
        return ref;
    if (wheel_kind(dag, ref) == WHEEL_GAP) {
        uint64_t ext = wheel_extent(dag, ref);
        return ext > 1 ? wheel_dag_gap(dag, ext - 1) : REF_NONE;
    }
    uint32_t l = wheel_left(dag, ref);
    uint32_t r = wheel_right(dag, ref);
    uint32_t l_rem = strip_leading_unit_gap(dag, l);
    if (l_rem == REF_NONE)
        return r;
    return wheel_dag_raw_concat(dag, l_rem, r);
}

uint32_t wheel_dag_close_palindrome(WheelDag *dag, uint32_t half_wheel_ref)
{
    /* half_wheel_ref covers [0, p#/2) with index 0 == GAP(1) and [1, p#/2)
       as low_body. Index p#/2 is divisible by 3 (hence GAP(1)), and
       [p#/2 + 1, p#) is Mirror(low_body). */
    uint32_t low_body = strip_leading_unit_gap(dag, half_wheel_ref);
    uint32_t mid_gap = wheel_dag_gap(dag, 1);
    uint32_t upper = wheel_dag_concat(dag, mid_gap, wheel_mirror(dag, low_body));
    return wheel_dag_concat(dag, half_wheel_ref, upper);
}

size_t wheel_dag_memory_bytes(const WheelDag *dag)
{
    size_t node_bytes = (size_t)dag->node_cap << 5;
    size_t gap_bytes = (size_t)(dag->gap_mask + 1u) << 2;
    size_t concat_bytes = (size_t)(dag->concat_mask + 1u) << 2;
    return sizeof(*dag) + node_bytes + gap_bytes + concat_bytes;
}
