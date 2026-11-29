#ifndef ZIPPER_WHEEL_WIDE_DAG_H
#define ZIPPER_WHEEL_WIDE_DAG_H

#include "wheel_dag.h"

#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define WIDE_ARITY 16u
#define WIDE_MAX_SPAN32 UINT32_C(0x7fffffff)

enum {
    WIDE_TAG_NONE = 0u,
    WIDE_TAG_OPEN = 1u,
    WIDE_TAG_GAP = 2u,
    WIDE_TAG_NODE = 3u
};

#define WIDE_NONE UINT32_C(0)
#define WIDE_OPEN_REF UINT32_C(5)

static inline uint32_t wide_tag(uint32_t ref)
{
    return ref & UINT32_C(3);
}

static inline uint32_t wide_id(uint32_t ref)
{
    return ref >> 2;
}

static inline uint32_t wide_make_gap(uint32_t width)
{
    return (width << 2) | WIDE_TAG_GAP;
}

static inline uint32_t wide_make_node(uint32_t id)
{
    return (id << 2) | WIDE_TAG_NODE;
}

/* 128-byte power-of-2 internal node (indexed via id << 7, zero madd/mul). */
typedef struct {
    uint32_t child_end[16];
    uint32_t child_ref[16];
} WideNode16;

_Static_assert(sizeof(WideNode16) == 128, "WideNode16 must be 128 bytes (power of 2)");

/* 64-byte power-of-2 cumulative OPEN count prefix array per node (id << 6). */
typedef struct {
    uint32_t cum_opens[16];
} WideOpens16;

_Static_assert(sizeof(WideOpens16) == 64, "WideOpens16 must be 64 bytes (power of 2)");

typedef struct {
    WideNode16 *nodes;
    WideOpens16 *opens16;
    uint64_t *node_extent;
    uint64_t *node_opens;
    uint32_t *node_arity;
    uint32_t *hash_next;
    uint32_t node_count;
    uint32_t node_cap;

    uint32_t *buckets;
    uint32_t bucket_mask;
    uint32_t bucket_entries;

    uint64_t nodes_created;
    uint64_t hash_dedups;
} WideDag;

bool wide_dag_init(WideDag *wdag, uint32_t initial_cap);
void wide_dag_destroy(WideDag *wdag);
size_t wide_dag_memory_bytes(const WideDag *wdag);

static inline uint64_t wide_extent(const WideDag *wdag, uint32_t ref)
{
    if (ref == WIDE_NONE)
        return 0;
    uint32_t t = wide_tag(ref);
    if (t == WIDE_TAG_OPEN)
        return 1u;
    if (t == WIDE_TAG_GAP)
        return (uint64_t)wide_id(ref);
    return wdag->node_extent[wide_id(ref)];
}

static inline uint64_t wide_opens(const WideDag *wdag, uint32_t ref)
{
    if (ref == WIDE_NONE)
        return 0;
    uint32_t t = wide_tag(ref);
    if (t == WIDE_TAG_OPEN)
        return 1u;
    if (t == WIDE_TAG_GAP)
        return 0u;
    return wdag->node_opens[wide_id(ref)];
}

static inline uint32_t wide16_find_slot(const uint32_t end[16], uint32_t ord)
{
#if defined(__ARM_NEON)
    uint32x4_t v = vdupq_n_u32(ord);
    uint32x4_t c0 = vcgeq_u32(v, vld1q_u32(&end[0]));
    uint32x4_t c1 = vcgeq_u32(v, vld1q_u32(&end[4]));
    uint32x4_t c2 = vcgeq_u32(v, vld1q_u32(&end[8]));
    uint32x4_t c3 = vcgeq_u32(v, vld1q_u32(&end[12]));
    uint32x4_t s = vaddq_u32(vaddq_u32(c0, c1), vaddq_u32(c2, c3));
    return 0u - vaddvq_u32(s);
#else
    uint32_t idx = 0;
    idx += (ord >= end[idx + 7u]) ? 8u : 0u;
    idx += (ord >= end[idx + 3u]) ? 4u : 0u;
    idx += (ord >= end[idx + 1u]) ? 2u : 0u;
    idx += (ord >= end[idx]) ? 1u : 0u;
    return idx;
#endif
}

uint32_t wide_dag_compile_wheel(WideDag *wdag, const WheelDag *bdag, uint32_t wheel_ref);
uint32_t wide_dag_repeat(WideDag *wdag, uint32_t child_ref, uint64_t count);

#endif /* ZIPPER_WHEEL_WIDE_DAG_H */
