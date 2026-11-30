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
   POC4: Uncapped Dynamic-Fanout K(n) = 16^D(n) Coalesced-Spoke Wheel DAG
   - WIDE_TAG_SUPER: Dynamic D(n)-stage parallel-comparator super-node
     scaling K(n) = 16^D(n) = 2^{Theta((log log n)^2)} spokes dynamically
     with n (uncapped: K = 16, 256, 4096, 65536, 1048576, 16777216, ...),
     tying the Theta(n / log log n) Big-O record in wide-comparator ops
     while executing on ARM64 via branchless 16-lane NEON vector stages.
   - WIDE_TAG_NODE: 16-way internal DAG node with full 64-bit cumulative spans.
   - Self-generating 1-byte Dihedral Palindromic Half-Wheel builder discovers
     wheel primes q = 1 + 2*cur_w[0] with zero hardcoded prime tables,
     zero coordinate bit-arrays/radix buckets/heaps, and zero mul/div/rem.
   ========================================================================= */

#define WIDE_ARITY 16u
#define WIDE_SUPER_ARITY 256u
#define WIDE_MAX_SUPER_DEPTH 6u /* Single-node uint32 span cap: 16^6 = 16,777,216 spokes */

enum {
    WIDE_TAG_NONE = 0u,
    WIDE_TAG_OPEN = 1u,
    WIDE_TAG_GAP = 2u,
    WIDE_TAG_NODE = 3u,
    WIDE_TAG_SUPER = 4u
};

/* Backwards-compatible alias */
#define WIDE_TAG_SUPER256 WIDE_TAG_SUPER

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

static inline uint32_t wide_make_super(uint32_t id)
{
    return (id << WIDE_ID_SHIFT) | WIDE_TAG_SUPER;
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

/* 64-byte power-of-2 upper-stage 16-lane uint32 cumulative end block (idx << 6). */
typedef struct {
    uint32_t end[16];
} WideRow32;

_Static_assert(sizeof(WideRow32) == 64, "WideRow32 must be 64 bytes (power of 2)");

/* 64-byte power-of-2 dynamic super-node descriptor (super_id << 6). */
typedef struct {
    uint32_t depth;          /*  4 B: effective stages D in 1..6 (arity <= 16^D) */
    uint32_t arity;          /*  4 B: active coalesced OPEN spokes in this node */
    uint32_t total_ext;      /*  4 B: total integer span of this super-node */
    uint32_t sub256_base;    /*  4 B: base index in super_groups[] / super_spokes[] */
    uint32_t sub256_count;   /*  4 B: ceil(arity / 256) */
    uint32_t lvl_row_off[6]; /* 24 B: base index in super_rows32[] for levels u=0..5 */
    uint32_t pad[5];         /* 20 B -> 64 B */
} WideSuperMeta;

_Static_assert(sizeof(WideSuperMeta) == 64, "WideSuperMeta must be 64 bytes (power of 2)");

/* 32-byte power-of-2 bottom-penultimate 16-group cumulative threshold block (idx << 5). */
typedef struct {
    uint16_t group_end[16];
} WideGroup16;

_Static_assert(sizeof(WideGroup16) == 32, "WideGroup16 must be 32 bytes (power of 2)");

/* 512-byte power-of-2 bottom 256-spoke cumulative end block (idx << 9).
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

    WideSuperMeta *super_meta;
    uint32_t super_count;
    uint32_t super_cap;

    WideGroup16 *super_groups;
    WideSpoke256 *super_spokes;
    uint32_t sub256_count;
    uint32_t sub256_cap;

    WideRow32 *super_rows32;
    uint32_t row32_count;
    uint32_t row32_cap;

    uint32_t configured_depth;
    uint32_t configured_arity;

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

/* Uncapped asymptotic depth law D(bit_len) = max(1, floor((3 * lam4^2 - 1) / 256))
   where lam4 = floor(4 * log2(bit_len)), giving D(n) = Theta((log log n)^2)
   for arbitrary >2000-bit integers with zero floats and zero mul/div. */
uint32_t wide_dag_super_depth_for_bits(uint64_t bit_len);

/* Chooses practical/asymptotic super-node depth D(limit) (honoring optional
   ZIPPER_SUPER_DEPTH=1..6 override). */
uint32_t wide_dag_choose_super_depth(uint64_t limit, bool *forced_out);

static inline uint64_t wide_extent(const WideDag *wdag, uint32_t ref)
{
    if (ref == WIDE_NONE)
        return 0;
    uint32_t t = wide_tag(ref);
    if (t == WIDE_TAG_OPEN)
        return 1u;
    if (t == WIDE_TAG_GAP)
        return (uint64_t)wide_id(ref);
    if (t == WIDE_TAG_SUPER)
        return (uint64_t)wdag->super_meta[wide_id(ref)].total_ext;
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
    if (t == WIDE_TAG_SUPER)
        return (uint64_t)wdag->super_meta[wide_id(ref)].arity;
    uint32_t id = wide_id(ref);
    uint32_t ar = wdag->nodes[id].arity;
    return ar ? wdag->opens16[id].cum_opens[ar - 1u] : 0u;
}

/* Returns first slot i in 0..15 with ord < end[i] (uint64 exclusive thresholds). */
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

/* Returns first slot i in 0..15 with ord < end[i] (uint32 exclusive thresholds). */
static inline uint32_t wide16_u32_find_slot(const uint32_t end[16], uint32_t ord)
{
#if defined(__ARM_NEON)
    uint32x4_t v = vdupq_n_u32(ord);
    int32x4_t c0 = vreinterpretq_s32_u32(vcgeq_u32(v, vld1q_u32(&end[0])));
    int32x4_t c1 = vreinterpretq_s32_u32(vcgeq_u32(v, vld1q_u32(&end[4])));
    int32x4_t c2 = vreinterpretq_s32_u32(vcgeq_u32(v, vld1q_u32(&end[8])));
    int32x4_t c3 = vreinterpretq_s32_u32(vcgeq_u32(v, vld1q_u32(&end[12])));
    int32x4_t s = vaddq_s32(vaddq_s32(c0, c1), vaddq_s32(c2, c3));
    return (uint32_t)(-vaddvq_s32(s));
#else
    uint32_t idx = 0;
    idx += (ord >= end[idx + 7u]) ? 8u : 0u;
    idx += (ord >= end[idx + 3u]) ? 4u : 0u;
    idx += (ord >= end[idx + 1u]) ? 2u : 0u;
    idx += (ord >= end[idx]) ? 1u : 0u;
    return idx;
#endif
}

/* Returns first slot i in 0..15 with ord < end[i] (uint16 exclusive thresholds). */
static inline uint32_t wide16_u16_find_slot(const uint16_t end[16], uint16_t ord)
{
#if defined(__ARM_NEON)
    uint16x8_t v = vdupq_n_u16(ord);
    int16x8_t c0 = vreinterpretq_s16_u16(vcgeq_u16(v, vld1q_u16(&end[0])));
    int16x8_t c1 = vreinterpretq_s16_u16(vcgeq_u16(v, vld1q_u16(&end[8])));
    return (uint32_t)(-(int32_t)vaddvq_s16(vaddq_s16(c0, c1)));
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

/* Dynamic D(n)-stage parallel-comparator super-node lookup (K(n) = 16^D):
   Resolves exact spoke slot in 0..meta->arity-1 with ord < spoke_end[slot]
   and writes that spoke's super-node-relative start offset to *spoke_start_out. */
static inline uint32_t wide_super_dyn_find_slot(const WideDag *wdag,
                                                const WideSuperMeta *meta,
                                                uint32_t ord,
                                                uint32_t *spoke_start_out)
{
    uint32_t d = meta->depth;
    if (__builtin_expect(d == 3u, 1)) {
        const WideRow32 *r0 = &wdag->super_rows32[meta->lvl_row_off[0]];
        uint32_t b = wide16_u32_find_slot(r0->end, ord);
        uint32_t b_start = b ? r0->end[b - 1u] : 0u;
        uint32_t sid = meta->sub256_base + b;
        const WideSpoke256 *spk = &wdag->super_spokes[sid];
        uint32_t low8 = wide256_find_slot(&wdag->super_groups[sid], spk,
                                          (uint16_t)(ord - b_start));
        *spoke_start_out = b_start + (low8 ? (uint32_t)spk->spoke_end[low8 - 1u] : 0u);
        return (b << 8) + low8;
    }
    if (d == 2u) {
        uint32_t sid = meta->sub256_base;
        const WideSpoke256 *spk = &wdag->super_spokes[sid];
        uint32_t slot = wide256_find_slot(&wdag->super_groups[sid], spk, (uint16_t)ord);
        *spoke_start_out = slot ? (uint32_t)spk->spoke_end[slot - 1u] : 0u;
        return slot;
    }
    if (d == 1u) {
        const WideSpoke256 *spk = &wdag->super_spokes[meta->sub256_base];
        uint32_t slot = wide16_u16_find_slot(spk->spoke_end, (uint16_t)ord);
        *spoke_start_out = slot ? (uint32_t)spk->spoke_end[slot - 1u] : 0u;
        return slot;
    }

    uint32_t b = 0u;
    for (uint32_t u = d - 2u; u > 0u; --u) {
        const WideRow32 *row = &wdag->super_rows32[meta->lvl_row_off[u - 1u] + b];
        b = (b << 4) + wide16_u32_find_slot(row->end, ord);
    }
    uint32_t prev_b = b - 1u;
    uint32_t b_start = b ? wdag->super_rows32[meta->lvl_row_off[0] + (prev_b >> 4)].end[prev_b & 15u] : 0u;
    uint32_t sid = meta->sub256_base + b;
    const WideSpoke256 *spk = &wdag->super_spokes[sid];
    uint32_t low8 = wide256_find_slot(&wdag->super_groups[sid], spk, (uint16_t)(ord - b_start));
    *spoke_start_out = b_start + (low8 ? (uint32_t)spk->spoke_end[low8 - 1u] : 0u);
    return (b << 8) + low8;
}

/* Returns super-node-relative start offset of spoke `slot` in O(1) time. */
static inline uint32_t wide_super_dyn_spoke_offset(const WideDag *wdag,
                                                   const WideSuperMeta *meta,
                                                   uint32_t slot)
{
    if (slot == 0u)
        return 0u;
    if (meta->depth <= 2u) {
        const WideSpoke256 *spk = &wdag->super_spokes[meta->sub256_base];
        return (uint32_t)spk->spoke_end[slot - 1u];
    }
    uint32_t b = slot >> 8;
    uint32_t low8 = slot & 255u;
    uint32_t prev_b = b - 1u;
    uint32_t b_start = b ? wdag->super_rows32[meta->lvl_row_off[0] + (prev_b >> 4)].end[prev_b & 15u] : 0u;
    const WideSpoke256 *spk = &wdag->super_spokes[meta->sub256_base + b];
    return b_start + (low8 ? (uint32_t)spk->spoke_end[low8 - 1u] : 0u);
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

/* Compiles `tile_copies` consecutive copies of `w_hgap[0..base_phi-1]` into
   dynamic K(n)=16^super_depth coalesced-spoke super-nodes + WideNode16 upper DAG. */
uint32_t wide_dag_compile_spokes_dyn(WideDag *wdag, const uint8_t *w_hgap,
                                     uint64_t base_phi, uint64_t tile_copies,
                                     uint32_t super_depth);

uint32_t wide_dag_compile_spokes(WideDag *wdag, const uint8_t *w_hgap, uint64_t phi);

/* Self-generating Dihedral Palindromic Spoke Half-Wheel builder: discovers each
   next wheel prime q = 1 + 2*cur_w[0] directly from the previous wheel (zero
   hardcoded prime table!). If wdag != NULL, compiles with wdag->configured_depth
   (defaulting to D=2 if unset); if wdag == NULL, builds only w_hgap_out. */
uint32_t wide_dag_build_spoke_wheel(WideDag *wdag, uint32_t max_prime,
                                    uint64_t *period_out, uint64_t *phi_out,
                                    uint64_t *pal_strikes_out,
                                    uint8_t **w_hgap_out);

uint32_t wide_dag_compile_wheel(WideDag *wdag, const WheelDag *bdag, uint32_t wheel_ref);
uint32_t wide_dag_repeat(WideDag *wdag, uint32_t child_ref, uint64_t count);

/* Extracts partitionable subtree units from the compiled base block in wdag
   (super IDs [1 .. super_count - 1]) for lock-free parallel subtree slicing. */
uint32_t wide_dag_extract_base_units(WideDag *wdag, uint32_t **units_out);

/* Builds a DAG slice covering [copy_lo:off_lo, copy_hi:off_hi) with 0 div/mul. */
uint32_t wide_dag_build_unit_slice(WideDag *wdag, uint32_t base_root,
                                   const uint32_t *units, uint32_t units_per_period,
                                   uint64_t copy_lo, uint32_t off_lo,
                                   uint64_t copy_hi, uint32_t off_hi);

#endif /* ZIPPER_WHEEL_WIDE_DAG_H */
