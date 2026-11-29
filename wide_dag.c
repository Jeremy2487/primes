#include "wide_dag.h"
#include "sieve_inspector.h"

#include <stdlib.h>
#include <string.h>

static inline uint32_t wide_hash_children(const uint32_t refs[16], uint32_t arity)
{
    uint64_t h = arity;
    for (uint32_t i = 0; i < arity; ++i) {
        h ^= ((uint64_t)refs[i] << 17) ^ ((uint64_t)refs[i] >> 13);
        h ^= h >> 29;
        h += (h << 11);
#if defined(__clang__) || defined(__GNUC__)
        __asm__("" : "+r"(h));
#endif
    }
    h ^= h >> 31;
    h ^= h << 19;
    h ^= h >> 23;
    return (uint32_t)h;
}

static void wide_grow_nodes(WideDag *wdag)
{
    uint32_t ncap = wdag->node_cap ? (wdag->node_cap << 1) : 4096u;
    wdag->nodes = realloc(wdag->nodes, (size_t)ncap << 7);
    wdag->opens16 = realloc(wdag->opens16, (size_t)ncap << 6);
    wdag->node_extent = realloc(wdag->node_extent, (size_t)ncap << 3);
    wdag->node_opens = realloc(wdag->node_opens, (size_t)ncap << 3);
    wdag->node_arity = realloc(wdag->node_arity, (size_t)ncap << 2);
    wdag->hash_next = realloc(wdag->hash_next, (size_t)ncap << 2);
    if (!wdag->nodes || !wdag->opens16 || !wdag->node_extent ||
        !wdag->node_opens || !wdag->node_arity || !wdag->hash_next)
        abort();
    wdag->node_cap = ncap;
}

static void wide_rehash(WideDag *wdag)
{
    uint32_t ncap = (wdag->bucket_mask + 1u) << 1;
    uint32_t nmask = ncap - 1u;
    uint32_t *nb = calloc(ncap, sizeof(uint32_t));
    if (!nb)
        abort();
    uint32_t ocap = wdag->bucket_mask + 1u;
    for (uint32_t i = 0; i < ocap; ++i) {
        uint32_t id = wdag->buckets[i];
        while (id != 0) {
            uint32_t nxt = wdag->hash_next[id];
            uint32_t slot = wide_hash_children(wdag->nodes[id].child_ref,
                                               wdag->node_arity[id]) & nmask;
            wdag->hash_next[id] = nb[slot];
            nb[slot] = id;
            id = nxt;
        }
    }
    free(wdag->buckets);
    wdag->buckets = nb;
    wdag->bucket_mask = nmask;
}

bool wide_dag_init(WideDag *wdag, uint32_t initial_cap)
{
    memset(wdag, 0, sizeof(*wdag));
    uint32_t cap = 4096u;
    while (cap < initial_cap)
        cap <<= 1;

    wdag->nodes = calloc(cap, sizeof(WideNode16));
    wdag->opens16 = calloc(cap, sizeof(WideOpens16));
    wdag->node_extent = calloc(cap, sizeof(uint64_t));
    wdag->node_opens = calloc(cap, sizeof(uint64_t));
    wdag->node_arity = calloc(cap, sizeof(uint32_t));
    wdag->hash_next = calloc(cap, sizeof(uint32_t));

    uint32_t bcap = 16384u;
    wdag->buckets = calloc(bcap, sizeof(uint32_t));
    if (!wdag->nodes || !wdag->opens16 || !wdag->node_extent ||
        !wdag->node_opens || !wdag->node_arity || !wdag->hash_next || !wdag->buckets) {
        wide_dag_destroy(wdag);
        return false;
    }

    wdag->node_cap = cap;
    wdag->node_count = 1u;
    wdag->bucket_mask = bcap - 1u;
    return true;
}

void wide_dag_destroy(WideDag *wdag)
{
    free(wdag->nodes);
    free(wdag->opens16);
    free(wdag->node_extent);
    free(wdag->node_opens);
    free(wdag->node_arity);
    free(wdag->hash_next);
    free(wdag->buckets);
    memset(wdag, 0, sizeof(*wdag));
}

size_t wide_dag_memory_bytes(const WideDag *wdag)
{
    size_t mem = sizeof(*wdag);
    size_t cap = wdag->node_cap;
    mem += cap << 7;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += cap << 6;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += cap << 4;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += cap << 3;
    mem += (size_t)(wdag->bucket_mask + 1u) << 2;
    return mem;
}

static uint32_t wide_intern_node(WideDag *wdag, const uint32_t refs[16], uint32_t arity)
{
    if (arity == 0)
        return WIDE_NONE;
    if (arity == 1u)
        return refs[0];

    uint32_t h = wide_hash_children(refs, arity);
    uint32_t slot = h & wdag->bucket_mask;
    uint32_t cur = wdag->buckets[slot];
    while (cur != 0) {
        if (wdag->node_arity[cur] == arity) {
            bool match = true;
            for (uint32_t i = 0; i < arity; ++i) {
                if (wdag->nodes[cur].child_ref[i] != refs[i]) {
                    match = false;
                    break;
                }
            }
            if (match) {
                ++wdag->hash_dedups;
                return wide_make_node(cur);
            }
        }
        cur = wdag->hash_next[cur];
    }

    if ((wdag->bucket_entries + (wdag->bucket_entries >> 1)) >= wdag->bucket_mask) {
        wide_rehash(wdag);
        slot = h & wdag->bucket_mask;
    }
    if (wdag->node_count >= wdag->node_cap)
        wide_grow_nodes(wdag);

    uint32_t id = wdag->node_count++;
    ++wdag->nodes_created;

    WideNode16 *n = &wdag->nodes[id];
    WideOpens16 *op = &wdag->opens16[id];
    uint64_t cum_ext = 0;
    uint64_t cum_opens = 0;
    for (uint32_t i = 0; i < 16u; ++i) {
        if (i < arity) {
            uint64_t ce = wide_extent(wdag, refs[i]);
            uint64_t co = wide_opens(wdag, refs[i]);
            cum_ext += ce;
            cum_opens += co;
            n->child_ref[i] = refs[i];
            n->child_end[i] = cum_ext >= WIDE_MAX_SPAN32
                                  ? WIDE_MAX_SPAN32
                                  : (uint32_t)cum_ext;
            op->cum_opens[i] = (uint32_t)cum_opens;
        } else {
            n->child_ref[i] = WIDE_NONE;
            n->child_end[i] = UINT32_MAX;
            op->cum_opens[i] = (uint32_t)cum_opens;
        }
    }
    wdag->node_extent[id] = cum_ext;
    wdag->node_opens[id] = cum_opens;
    wdag->node_arity[id] = arity;
    wdag->hash_next[id] = wdag->buckets[slot];
    wdag->buckets[slot] = id;
    ++wdag->bucket_entries;
    return wide_make_node(id);
}

typedef struct {
    uint32_t refs[16];
    uint64_t total_ext;
    uint32_t count;
    uint32_t pad[13];
} WideBuildLevel;

_Static_assert(sizeof(WideBuildLevel) == 128, "WideBuildLevel must be 128 bytes");

static void wide_push_level(WideDag *wdag, WideBuildLevel lvls[16],
                            uint32_t depth, uint32_t ref)
{
    uint64_t ext = wide_extent(wdag, ref);
    if (lvls[depth].count > 0 &&
        (lvls[depth].count == 16u ||
         lvls[depth].total_ext + ext > (uint64_t)WIDE_MAX_SPAN32)) {
        uint32_t parent = wide_intern_node(wdag, lvls[depth].refs, lvls[depth].count);
        lvls[depth].count = 0;
        lvls[depth].total_ext = 0;
        wide_push_level(wdag, lvls, depth + 1u, parent);
    }
    lvls[depth].refs[lvls[depth].count++] = ref;
    lvls[depth].total_ext += ext;
    if (lvls[depth].count == 16u) {
        uint32_t parent = wide_intern_node(wdag, lvls[depth].refs, 16u);
        lvls[depth].count = 0;
        lvls[depth].total_ext = 0;
        wide_push_level(wdag, lvls, depth + 1u, parent);
    }
}

uint32_t wide_dag_compile_wheel(WideDag *wdag, const WheelDag *bdag, uint32_t wheel_ref)
{
    WideBuildLevel lvls[16];
    memset(lvls, 0, sizeof(lvls));

    WheelLeafIter it;
    wheel_iter_init(&it, bdag, wheel_ref);
    uint32_t kind = 0;
    uint64_t w = 0;
    while (wheel_iter_next(&it, &kind, &w)) {
        if (kind == WHEEL_OPEN) {
            wide_push_level(wdag, lvls, 0, WIDE_OPEN_REF);
        } else {
            while (w > 0) {
                uint32_t chunk = w > UINT64_C(0x3fffffff) ? UINT32_C(0x3fffffff) : (uint32_t)w;
                wide_push_level(wdag, lvls, 0, wide_make_gap(chunk));
                w -= chunk;
            }
        }
    }

    uint32_t carry = WIDE_NONE;
    for (uint32_t d = 0; d < 16u; ++d) {
        if (carry != WIDE_NONE) {
            uint64_t cext = wide_extent(wdag, carry);
            if (lvls[d].count > 0 &&
                (lvls[d].count == 16u ||
                 lvls[d].total_ext + cext > (uint64_t)WIDE_MAX_SPAN32)) {
                uint32_t flushed = wide_intern_node(wdag, lvls[d].refs, lvls[d].count);
                lvls[d].refs[0] = flushed;
                lvls[d].refs[1] = carry;
                lvls[d].count = 2u;
            } else {
                lvls[d].refs[lvls[d].count++] = carry;
            }
            carry = WIDE_NONE;
        }
        if (lvls[d].count > 0)
            carry = wide_intern_node(wdag, lvls[d].refs, lvls[d].count);
    }
    return carry;
}

uint32_t wide_dag_repeat(WideDag *wdag, uint32_t child_ref, uint64_t count)
{
    if (child_ref == WIDE_NONE || count == 0)
        return WIDE_NONE;
    if (count == 1u)
        return child_ref;

    uint32_t cur = child_ref;
    uint64_t rem = count;
    WideBuildLevel lvls[8];
    memset(lvls, 0, sizeof(lvls));
    for (uint64_t i = 0; i < rem; ++i)
        wide_push_level(wdag, lvls, 0, cur);

    uint32_t carry = WIDE_NONE;
    for (uint32_t d = 0; d < 8u; ++d) {
        if (carry != WIDE_NONE) {
            if (lvls[d].count == 16u) {
                uint32_t f = wide_intern_node(wdag, lvls[d].refs, 16u);
                lvls[d].refs[0] = f;
                lvls[d].refs[1] = carry;
                lvls[d].count = 2u;
            } else {
                lvls[d].refs[lvls[d].count++] = carry;
            }
            carry = WIDE_NONE;
        }
        if (lvls[d].count > 0)
            carry = wide_intern_node(wdag, lvls[d].refs, lvls[d].count);
    }
    return carry;
}
