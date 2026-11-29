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
    uint32_t ncap = wdag->node_cap ? (wdag->node_cap << 1) : 64u;
    wdag->nodes = realloc(wdag->nodes, (size_t)ncap << 8);
    wdag->opens16 = realloc(wdag->opens16, (size_t)ncap << 7);
    wdag->hash_next = realloc(wdag->hash_next, (size_t)ncap << 2);
    if (!wdag->nodes || !wdag->opens16 || !wdag->hash_next)
        abort();
    wdag->node_cap = ncap;
}

static void wide_ensure_super_cap(WideDag *wdag, uint32_t needed)
{
    if (needed <= wdag->super_cap)
        return;
    uint32_t scap = wdag->super_cap ? wdag->super_cap : 32u;
    while (scap < needed)
        scap <<= 1;
    wdag->super_groups = realloc(wdag->super_groups, (size_t)scap << 5);
    wdag->super_spokes = realloc(wdag->super_spokes, (size_t)scap << 9);
    wdag->super_arity = realloc(wdag->super_arity, (size_t)scap << 2);
    wdag->super_extent = realloc(wdag->super_extent, (size_t)scap << 2);
    if (!wdag->super_groups || !wdag->super_spokes ||
        !wdag->super_arity || !wdag->super_extent)
        abort();
    wdag->super_cap = scap;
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
                                               wdag->nodes[id].arity) & nmask;
            wdag->hash_next[id] = nb[slot];
            nb[slot] = id;
            id = nxt;
        }
    }
    free(wdag->buckets);
    wdag->buckets = nb;
    wdag->bucket_mask = nmask;
}

bool wide_dag_init(WideDag *wdag, uint32_t initial_node_cap)
{
    memset(wdag, 0, sizeof(*wdag));
    uint32_t cap = 64u;
    while (cap < initial_node_cap)
        cap <<= 1;

    wdag->nodes = malloc((size_t)cap << 8);
    wdag->opens16 = malloc((size_t)cap << 7);
    wdag->hash_next = malloc((size_t)cap << 2);

    uint32_t bcap = cap << 1;
    if (bcap < 128u)
        bcap = 128u;
    wdag->buckets = calloc(bcap, sizeof(uint32_t));
    if (!wdag->nodes || !wdag->opens16 || !wdag->hash_next || !wdag->buckets) {
        wide_dag_destroy(wdag);
        return false;
    }
    memset(&wdag->nodes[0], 0, sizeof(WideNode16));
    memset(&wdag->opens16[0], 0, sizeof(WideOpens16));
    wdag->hash_next[0] = 0;

    wdag->node_cap = cap;
    wdag->node_count = 1u;
    wdag->super_count = 1u;
    wdag->bucket_mask = bcap - 1u;
    return true;
}

void wide_dag_destroy(WideDag *wdag)
{
    free(wdag->nodes);
    free(wdag->opens16);
    free(wdag->hash_next);
    free(wdag->super_groups);
    free(wdag->super_spokes);
    free(wdag->super_arity);
    free(wdag->super_extent);
    free(wdag->buckets);
    memset(wdag, 0, sizeof(*wdag));
}

size_t wide_dag_memory_bytes(const WideDag *wdag)
{
    size_t mem = sizeof(*wdag);
    size_t ncap = wdag->node_cap;
    mem += ncap << 8;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += ncap << 7;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += ncap << 2;

    size_t scap = wdag->super_cap;
    mem += scap << 9;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += scap << 5;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += scap << 3;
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
        if (wdag->nodes[cur].arity == arity) {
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
    n->arity = arity;
    uint64_t cum_ext = 0;
    uint64_t cum_opens = 0;
    for (uint32_t i = 0; i < 16u; ++i) {
        if (i < arity) {
            uint64_t ce = wide_extent(wdag, refs[i]);
            uint64_t co = wide_opens(wdag, refs[i]);
            cum_ext += ce;
            cum_opens += co;
            n->child_ref[i] = refs[i];
            n->child_end[i] = cum_ext;
            op->cum_opens[i] = cum_opens;
        } else {
            n->child_ref[i] = WIDE_NONE;
            n->child_end[i] = UINT64_MAX;
            op->cum_opens[i] = cum_opens;
        }
    }
    wdag->hash_next[id] = wdag->buckets[slot];
    wdag->buckets[slot] = id;
    ++wdag->bucket_entries;
    return wide_make_node(id);
}

static uint32_t wide_alloc_super256(WideDag *wdag, const uint8_t *hgaps, uint32_t arity)
{
    wide_ensure_super_cap(wdag, wdag->super_count + 1u);
    uint32_t id = wdag->super_count++;
    ++wdag->super_created;

    WideGroup16 *grp = &wdag->super_groups[id];
    WideSpoke256 *spk = &wdag->super_spokes[id];

    uint32_t cum = 0;
    for (uint32_t i = 0; i < 256u; ++i) {
        if (i < arity) {
            cum += (uint32_t)hgaps[i] << 1;
            spk->spoke_end[i] = (uint16_t)cum;
        } else {
            spk->spoke_end[i] = UINT16_MAX;
        }
    }
    for (uint32_t g = 0; g < 16u; ++g) {
        uint32_t last = (g << 4) + 15u;
        grp->group_end[g] = spk->spoke_end[last];
    }
    wdag->super_arity[id] = arity;
    wdag->super_extent[id] = cum;
    return wide_make_super256(id);
}

typedef struct {
    uint32_t refs[16];
    uint32_t count;
    uint32_t pad[15];
} WideBuildLevel;

_Static_assert(sizeof(WideBuildLevel) == 128, "WideBuildLevel must be 128 bytes");

static void wide_push_level(WideDag *wdag, WideBuildLevel lvls[12],
                            uint32_t depth, uint32_t ref)
{
    lvls[depth].refs[lvls[depth].count++] = ref;
    if (lvls[depth].count == 16u) {
        uint32_t parent = wide_intern_node(wdag, lvls[depth].refs, 16u);
        lvls[depth].count = 0;
        wide_push_level(wdag, lvls, depth + 1u, parent);
    }
}

static uint32_t wide_finish_levels(WideDag *wdag, WideBuildLevel lvls[12])
{
    uint32_t carry = WIDE_NONE;
    for (uint32_t d = 0; d < 12u; ++d) {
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

uint32_t wide_dag_compile_spokes(WideDag *wdag, const uint8_t *w_hgap, uint64_t phi)
{
    uint64_t num_super = (phi + 255u) >> 8;
    wide_ensure_super_cap(wdag, wdag->super_count + (uint32_t)num_super + 2u);

    WideBuildLevel lvls[12];
    memset(lvls, 0, sizeof(lvls));

    uint64_t off = 0;
    while (off < phi) {
        uint32_t chunk = (phi - off) > 256u ? 256u : (uint32_t)(phi - off);
        uint32_t sref = wide_alloc_super256(wdag, &w_hgap[off], chunk);
        wide_push_level(wdag, lvls, 0, sref);
        off += chunk;
    }
    return wide_finish_levels(wdag, lvls);
}

uint32_t wide_dag_build_spoke_wheel(WideDag *wdag, uint32_t max_prime,
                                    uint64_t *period_out, uint64_t *phi_out,
                                    uint64_t *pal_strikes_out,
                                    uint8_t **w_hgap_out)
{
    uint64_t total_strikes = 1u;

    uint64_t period = 6u;
    uint64_t phi = 2u;
    uint8_t *cur_w = malloc(2u);
    if (!cur_w)
        abort();
    cur_w[0] = 2u;
    cur_w[1] = 1u;

    /* Self-generating primorial loop: spoke 1 of W_prev (1 + 2*cur_w[0]) IS
       always the exact next prime q — zero hardcoded prime table! */
    for (;;) {
        uint32_t q = 1u + ((uint32_t)cur_w[0] << 1);
        if (q > max_prime)
            break;

        uint64_t next_period = wheel_shift_add_mul(period, q);
        uint64_t next_phi = wheel_shift_add_mul(phi, q - 1u);
        uint64_t h_out = next_phi >> 1;
        uint64_t h_prev = phi >> 1;
        uint64_t full_copies = (uint64_t)(q - 1u) >> 1;

        uint8_t *next_w = malloc((size_t)next_phi);
        if (!next_w)
            abort();

        uint32_t q_scale[64];
        q_scale[0] = 0u;
        uint32_t acc = 0u, step_q = q;
        for (uint32_t k = 1u; k < 64u; ++k) {
#if defined(__clang__) || defined(__GNUC__)
            __asm__("" : "+r"(acc), "+r"(step_q));
#endif
            acc += step_q;
            q_scale[k] = acc;
        }

        uint64_t mult_idx = 0;
        uint64_t half_ord = (uint64_t)(q - 1u) >> 1;
        uint64_t out_idx = 0;

        for (uint64_t c = 0; c <= full_copies; ++c) {
            uint64_t lim = (c < full_copies) ? phi : (h_prev - 1u);
            for (uint64_t j = 0; j < lim; ++j) {
                uint8_t hg = cur_w[j];
                if (half_ord == 0) {
                    ++total_strikes;
                    next_w[out_idx - 1u] = (uint8_t)(next_w[out_idx - 1u] + hg);
                    uint8_t m_hg = cur_w[mult_idx++];
                    if (mult_idx == phi)
                        mult_idx = 0;
                    uint64_t step_half = (m_hg < 64u)
                                             ? (uint64_t)q_scale[m_hg]
                                             : wheel_shift_add_mul(q, m_hg);
                    half_ord = step_half - (uint64_t)hg;
                } else {
                    half_ord -= (uint64_t)hg;
                    next_w[out_idx++] = hg;
                }
            }
        }

        uint8_t d_full = cur_w[h_prev - 1u];
        if (half_ord == 0) {
            ++total_strikes;
            next_w[out_idx - 1u] = (uint8_t)((next_w[out_idx - 1u] << 1) + d_full);
        } else {
            next_w[out_idx++] = d_full;
        }

        for (uint64_t k = 0; k < h_out - 1u; ++k)
            next_w[h_out + k] = next_w[(h_out - 2u) - k];
        next_w[next_phi - 1u] = 1u;

        free(cur_w);
        cur_w = next_w;
        period = next_period;
        phi = next_phi;
    }

    uint32_t root = wdag ? wide_dag_compile_spokes(wdag, cur_w, phi) : WIDE_NONE;
    if (period_out)
        *period_out = period;
    if (phi_out)
        *phi_out = phi;
    if (pal_strikes_out)
        *pal_strikes_out = total_strikes;
    if (w_hgap_out)
        *w_hgap_out = cur_w;
    else
        free(cur_w);
    return root;
}

uint32_t wide_dag_compile_wheel(WideDag *wdag, const WheelDag *bdag, uint32_t wheel_ref)
{
    WideBuildLevel lvls[12];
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
                uint32_t chunk = w > UINT64_C(0x1fffffff) ? UINT32_C(0x1fffffff) : (uint32_t)w;
                wide_push_level(wdag, lvls, 0, wide_make_gap(chunk));
                w -= chunk;
            }
        }
    }
    return wide_finish_levels(wdag, lvls);
}

uint32_t wide_dag_repeat(WideDag *wdag, uint32_t child_ref, uint64_t count)
{
    if (child_ref == WIDE_NONE || count == 0)
        return WIDE_NONE;
    if (count == 1u)
        return child_ref;

    uint32_t unit = child_ref;
    uint64_t rem = count;
    uint32_t carry = WIDE_NONE;

    while (rem > 0) {
        uint32_t digit = (uint32_t)(rem & UINT64_C(15));
        rem >>= 4;
        if (digit > 0) {
            uint32_t part_refs[16];
            for (uint32_t i = 0; i < digit; ++i)
                part_refs[i] = unit;
            uint32_t block = wide_intern_node(wdag, part_refs, digit);
            if (carry == WIDE_NONE) {
                carry = block;
            } else {
                uint32_t pair[16];
                pair[0] = block;
                pair[1] = carry;
                carry = wide_intern_node(wdag, pair, 2u);
            }
        }
        if (rem > 0) {
            uint32_t sixteen[16];
            for (uint32_t i = 0; i < 16u; ++i)
                sixteen[i] = unit;
            unit = wide_intern_node(wdag, sixteen, 16u);
        }
    }
    return carry;
}

uint32_t wide_dag_extract_base_units(WideDag *wdag, uint32_t **units_out)
{
    uint32_t s_total = wdag->super_count - 1u;
    if (s_total <= 64u) {
        uint32_t *u = malloc((size_t)s_total << 2);
        if (!u)
            abort();
        for (uint32_t i = 0; i < s_total; ++i)
            u[i] = wide_make_super256(i + 1u);
        *units_out = u;
        return s_total;
    }

    uint32_t n_units = (s_total + 15u) >> 4;
    uint32_t *u = malloc((size_t)n_units << 2);
    if (!u)
        abort();
    uint32_t cur = 1u;
    for (uint32_t k = 0; k < n_units; ++k) {
        uint32_t rem = (s_total + 1u) - cur;
        uint32_t ar = rem > 16u ? 16u : rem;
        uint32_t refs[16];
        for (uint32_t j = 0; j < ar; ++j)
            refs[j] = wide_make_super256(cur + j);
        u[k] = wide_intern_node(wdag, refs, ar);
        cur += ar;
    }
    *units_out = u;
    return n_units;
}

uint32_t wide_dag_build_unit_slice(WideDag *wdag, uint32_t base_root,
                                   const uint32_t *units, uint32_t units_per_period,
                                   uint64_t copy_lo, uint32_t off_lo,
                                   uint64_t copy_hi, uint32_t off_hi)
{
    WideBuildLevel lvls[12];
    memset(lvls, 0, sizeof(lvls));

    if (copy_lo == copy_hi) {
        for (uint32_t i = off_lo; i < off_hi; ++i)
            wide_push_level(wdag, lvls, 0, units[i]);
        return wide_finish_levels(wdag, lvls);
    }

    if (off_lo == 0u) {
        /* copy_lo starts at period boundary: fold into full_copies! */
        uint64_t full = copy_hi - copy_lo;
        uint32_t rep = wide_dag_repeat(wdag, base_root, full);
        wide_push_level(wdag, lvls, 0, rep);
    } else {
        for (uint32_t i = off_lo; i < units_per_period; ++i)
            wide_push_level(wdag, lvls, 0, units[i]);
        if (copy_hi > copy_lo + 1u) {
            uint64_t full = copy_hi - (copy_lo + 1u);
            uint32_t rep = wide_dag_repeat(wdag, base_root, full);
            wide_push_level(wdag, lvls, 0, rep);
        }
    }

    for (uint32_t i = 0; i < off_hi; ++i)
        wide_push_level(wdag, lvls, 0, units[i]);

    return wide_finish_levels(wdag, lvls);
}
