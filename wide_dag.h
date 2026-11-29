#ifndef ZIPPER_WHEEL_WIDE_DAG_H
#define ZIPPER_WHEEL_WIDE_DAG_H

#include "wheel_dag.h"

#if defined(__ARM_NEON)
#include <arm_neon.h>
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* =========================================================================
   POC3: Adaptive Two-Stage 256-Way (16x16) Coalesced-Spoke Super-Node DAG
   - WIDE_TAG_SUPER256: 256 coalesced wheel spokes (OPEN + trailing GAP fused
     into one variable-extent graph edge) resolved in 2 branchless 16-lane
     uint16_t ARM NEON comparisons (~6 cycles, 0 branches, 0 mul/div).
   - WIDE_TAG_NODE: 16-way internal DAG node with full 64-bit cumulative spans
     (supporting windows past 2^62 without 32-bit saturation).
   - Streaming 1-byte Dihedral Palindromic Half-Wheel builder constructs W_13
     in ~15 us, W_17 in ~80 us, and W_19 in ~1.4 ms with 0 wasted hits.
   ========================================================================= */

#define WIDE_ARITY 16u
#define WIDE_SUPER_ARITY 256u

enum {
    WIDE_TAG_NONE = 0u,
    WIDE_TAG_OPEN = 1u,
    WIDE_TAG_GAP = 2u,
    WIDE_TAG_NODE = 3u,
    WIDE_TAG_SUPER256 = 4u
};

#define WIDE_TAG_MASK UINT32_C(7)
#define WIDE_ID_SHIFT 3u

#define WIDE_NONE UINT32_C(0)
#define WIDE_OPEN_REF UINT32_C(9) /* (1 << 3) | WIDE_TAG_OPEN */

static inline uint32_t wide_tag(uint32_t ref)
{
    return ref & WIDE_TAG_MASK;
}

static inline uint32_t wide_id(uint32_t ref)
{
    return ref >> WIDE_ID_SHIFT;
}

static inline uint32_t wide_make_gap(uint32_t width)
{
    return (width << WIDE_ID_SHIFT) | WIDE_TAG_GAP;
}

static inline uint32_t wide_make_node(uint32_t id)
{
    return (id << WIDE_ID_SHIFT) | WIDE_TAG_NODE;
}

static inline uint32_t wide_make_super256(uint32_t id)
{
    return (id << WIDE_ID_SHIFT) | WIDE_TAG_SUPER256;
}

/* 256-byte power-of-2 upper 16-ary internal node (indexed via id << 8). */
typedef struct {
    uint64_t child_end[16]; /* 128 B: cumulative 64-bit extent per child */
    uint32_t child_ref[16]; /*  64 B: child WideRef */
    uint32_t arity;         /*   4 B: active children (1..16) */
    uint8_t pad[60];        /*  60 B -> 256 B */
} WideNode16;

_Static_assert(sizeof(WideNode16) == 256, "WideNode16 must be 256 bytes (power of 2)");

/* 128-byte power-of-2 cumulative OPEN count prefix array per WideNode16 (id << 7). */
typedef struct {
    uint64_t cum_opens[16];
} WideOpens16;

_Static_assert(sizeof(WideOpens16) == 128, "WideOpens16 must be 128 bytes (power of 2)");

/* 32-byte power-of-2 Stage-1 16-group cumulative threshold block (id << 5). */
typedef struct {
    uint16_t group_end[16];
} WideGroup16;

_Static_assert(sizeof(WideGroup16) == 32, "WideGroup16 must be 32 bytes (power of 2)");

/* 512-byte power-of-2 Stage-2 256-spoke cumulative end block (id << 9).
   Spoke s covers [s ? spoke_end[s-1] : 0, spoke_end[s]), with its OPEN
   survivor at relative offset (s ? spoke_end[s-1] : 0). */
typedef struct {
    uint16_t spoke_end[256];
} WideSpoke256;

_Static_assert(sizeof(WideSpoke256) == 512, "WideSpoke256 must be 512 bytes (power of 2)");

typedef struct {
    WideNode16 *nodes;
    WideOpens16 *opens16;
    uint32_t *hash_next;
    uint32_t node_count;
    uint32_t node_cap;

    WideGroup16 *super_groups;
    WideSpoke256 *super_spokes;
    uint32_t *super_arity;
    uint32_t *super_extent;
    uint32_t super_count;
    uint32_t super_cap;

    uint32_t *buckets;
    uint32_t bucket_mask;
    uint32_t bucket_entries;

    uint64_t nodes_created;
    uint64_t super_created;
    uint64_t hash_dedups;
} WideDag;

bool wide_dag_init(WideDag *wdag, uint32_t initial_node_cap);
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
    if (t == WIDE_TAG_SUPER256)
        return (uint64_t)wdag->super_extent[wide_id(ref)];
    uint32_t id = wide_id(ref);
    uint32_t ar = wdag->nodes[id].arity;
    return ar ? wdag->nodes[id].child_end[ar - 1u] : 0u;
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
    if (t == WIDE_TAG_SUPER256)
        return (uint64_t)wdag->super_arity[wide_id(ref)];
    uint32_t id = wide_id(ref);
    uint32_t ar = wdag->nodes[id].arity;
    return ar ? wdag->opens16[id].cum_opens[ar - 1u] : 0u;
}

/* Returns first slot i in 0..15 with ord < end[i] (exclusive end thresholds). */
static inline uint32_t wide16_u64_find_slot(const uint64_t end[16], uint64_t ord)
{
#if defined(__ARM_NEON)
    uint64x2_t v = vdupq_n_u64(ord);
    int64x2_t c0 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[0])));
    int64x2_t c1 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[2])));
    int64x2_t c2 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[4])));
    int64x2_t c3 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[6])));
    int64x2_t c4 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[8])));
    int64x2_t c5 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[10])));
    int64x2_t c6 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[12])));
    int64x2_t c7 = vreinterpretq_s64_u64(vcgeq_u64(v, vld1q_u64(&end[14])));
    int64x2_t s0 = vaddq_s64(vaddq_s64(c0, c1), vaddq_s64(c2, c3));
    int64x2_t s1 = vaddq_s64(vaddq_s64(c4, c5), vaddq_s64(c6, c7));
    int64x2_t st = vaddq_s64(s0, s1);
    return (uint32_t)(-(vgetq_lane_s64(st, 0) + vgetq_lane_s64(st, 1)));
#else
    uint32_t idx = 0;
    idx += (ord >= end[idx + 7u]) ? 8u : 0u;
    idx += (ord >= end[idx + 3u]) ? 4u : 0u;
    idx += (ord >= end[idx + 1u]) ? 2u : 0u;
    idx += (ord >= end[idx]) ? 1u : 0u;
    return idx;
#endif
}

/* Two-stage 256-way parallel comparator: resolves exact spoke 0..255 with
   ord < spoke_end[idx] in 4 uint16x8_t NEON compares (0 branches, 0 mul). */
static inline uint32_t wide256_find_slot(const WideGroup16 *grp,
                                         const WideSpoke256 *spk,
                                         uint16_t ord)
{
#if defined(__ARM_NEON)
    uint16x8_t v = vdupq_n_u16(ord);
    int16x8_t g0 = vreinterpretq_s16_u16(vcgeq_u16(v, vld1q_u16(&grp->group_end[0])));
    int16x8_t g1 = vreinterpretq_s16_u16(vcgeq_u16(v, vld1q_u16(&grp->group_end[8])));
    uint32_t g = (uint32_t)(-(int32_t)vaddvq_s16(vaddq_s16(g0, g1)));
    const uint16_t *row = &spk->spoke_end[g << 4];
    int16x8_t s0 = vreinterpretq_s16_u16(vcgeq_u16(v, vld1q_u16(&row[0])));
    int16x8_t s1 = vreinterpretq_s16_u16(vcgeq_u16(v, vld1q_u16(&row[8])));
    return (g << 4) + (uint32_t)(-(int32_t)vaddvq_s16(vaddq_s16(s0, s1)));
#else
    uint32_t g = 0;
    g += (ord >= grp->group_end[g + 7u]) ? 8u : 0u;
    g += (ord >= grp->group_end[g + 3u]) ? 4u : 0u;
    g += (ord >= grp->group_end[g + 1u]) ? 2u : 0u;
    g += (ord >= grp->group_end[g]) ? 1u : 0u;
    const uint16_t *row = &spk->spoke_end[g << 4];
    uint32_t s = 0;
    s += (ord >= row[s + 7u]) ? 8u : 0u;
    s += (ord >= row[s + 3u]) ? 4u : 0u;
    s += (ord >= row[s + 1u]) ? 2u : 0u;
    s += (ord >= row[s]) ? 1u : 0u;
    return (g << 4) + s;
#endif
}

/* Returns first index i in 0..15 with arr[i] >= val (inclusive lower_bound). */
static inline uint32_t wide16_u16_lower_bound(const uint16_t arr[16], uint16_t val)
{
#if defined(__ARM_NEON)
    uint16x8_t v = vdupq_n_u16(val);
    int16x8_t c0 = vreinterpretq_s16_u16(vcgtq_u16(v, vld1q_u16(&arr[0])));
    int16x8_t c1 = vreinterpretq_s16_u16(vcgtq_u16(v, vld1q_u16(&arr[8])));
    return (uint32_t)(-(int32_t)vaddvq_s16(vaddq_s16(c0, c1)));
#else
    uint32_t idx = 0;
    idx += (val > arr[idx + 7u]) ? 8u : 0u;
    idx += (val > arr[idx + 3u]) ? 4u : 0u;
    idx += (val > arr[idx + 1u]) ? 2u : 0u;
    idx += (val > arr[idx]) ? 1u : 0u;
    return idx;
#endif
}

/* Self-generating Dihedral Palindromic Spoke Half-Wheel builder: discovers each
   next wheel prime q = 1 + 2*cur_w[0] directly from the previous wheel (zero
   hardcoded prime table!). If wdag != NULL, compiles into WideSuper256 +
   WideNode16; if wdag == NULL, builds only w_hgap_out in microseconds. */
uint32_t wide_dag_build_spoke_wheel(WideDag *wdag, uint32_t max_prime,
                                    uint64_t *period_out, uint64_t *phi_out,
                                    uint64_t *pal_strikes_out,
                                    uint8_t **w_hgap_out);

uint32_t wide_dag_compile_spokes(WideDag *wdag, const uint8_t *w_hgap, uint64_t phi);
uint32_t wide_dag_compile_wheel(WideDag *wdag, const WheelDag *bdag, uint32_t wheel_ref);
uint32_t wide_dag_repeat(WideDag *wdag, uint32_t child_ref, uint64_t count);

/* Extracts partitionable subtree units (Super256 or 16-Super256 L1 nodes) from
   the base wheel in wdag (super IDs [1 .. super_count - 1]) for parallel slicing. */
uint32_t wide_dag_extract_base_units(WideDag *wdag, uint32_t **units_out);

/* Builds a DAG slice covering [copy_lo:off_lo, copy_hi:off_hi) with 0 div/mul. */
uint32_t wide_dag_build_unit_slice(WideDag *wdag, uint32_t base_root,
                                   const uint32_t *units, uint32_t units_per_period,
                                   uint64_t copy_lo, uint32_t off_lo,
                                   uint64_t copy_hi, uint32_t off_hi);

#endif /* ZIPPER_WHEEL_WIDE_DAG_H */
