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

uint32_t wide_dag_super_depth_for_bits(uint64_t bit_len)
{
    if (bit_len < 4u)
        return 1u;
    uint32_t e = 63u - (uint32_t)__builtin_clzll(bit_len);
    uint32_t frac2 = (uint32_t)((bit_len >> (e - 2u)) & UINT64_C(3));
    uint64_t lam4 = ((uint64_t)e << 2) | (uint64_t)frac2;
    uint64_t sq = wheel_shift_add_mul(lam4, lam4);
    uint64_t three_sq = sq << 1;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(three_sq));
#endif
    three_sq += sq;
    uint64_t d = (three_sq - 1u) >> 8;
    return d < 1u ? 1u : (uint32_t)d;
}

uint32_t wide_dag_choose_super_depth(uint64_t limit, bool *forced_out)
{
    if (forced_out)
        *forced_out = false;
    const char *env = getenv("ZIPPER_SUPER_DEPTH");
    if (env && *env) {
        unsigned long v = strtoul(env, NULL, 10);
        if (v >= 1ul && v <= WIDE_MAX_SUPER_DEPTH) {
            if (forced_out)
                *forced_out = true;
            return (uint32_t)v;
        }
    }
    uint64_t bit_len = (limit >= 16u)
                           ? (uint64_t)(64 - __builtin_clzll(limit))
                           : 4u;
    uint32_t d = wide_dag_super_depth_for_bits(bit_len);
    if (d > WIDE_MAX_SUPER_DEPTH)
        d = WIDE_MAX_SUPER_DEPTH;
    return d;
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

static void wide_ensure_super_meta_cap(WideDag *wdag, uint32_t needed)
{
    if (needed <= wdag->super_cap)
        return;
    uint32_t scap = wdag->super_cap ? wdag->super_cap : 32u;
    while (scap < needed)
        scap <<= 1;
    wdag->super_meta = realloc(wdag->super_meta, (size_t)scap << 6);
    if (!wdag->super_meta)
        abort();
    wdag->super_cap = scap;
}

static void wide_ensure_sub256_cap(WideDag *wdag, uint32_t needed)
{
    if (needed <= wdag->sub256_cap)
        return;
    uint32_t cap = wdag->sub256_cap ? wdag->sub256_cap : 32u;
    while (cap < needed)
        cap <<= 1;
    wdag->super_groups = realloc(wdag->super_groups, (size_t)cap << 5);
    wdag->super_spokes = realloc(wdag->super_spokes, (size_t)cap << 9);
    if (!wdag->super_groups || !wdag->super_spokes)
        abort();
    wdag->sub256_cap = cap;
}

static void wide_ensure_row32_cap(WideDag *wdag, uint32_t needed)
{
    if (needed <= wdag->row32_cap)
        return;
    uint32_t cap = wdag->row32_cap ? wdag->row32_cap : 32u;
    while (cap < needed)
        cap <<= 1;
    wdag->super_rows32 = realloc(wdag->super_rows32, (size_t)cap << 6);
    if (!wdag->super_rows32)
        abort();
    wdag->row32_cap = cap;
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
    wdag->sub256_count = 0u;
    wdag->row32_count = 0u;
    wdag->configured_depth = 2u;
    wdag->configured_arity = 256u;
    wdag->bucket_mask = bcap - 1u;
    return true;
}

void wide_dag_destroy(WideDag *wdag)
{
    free(wdag->nodes);
    free(wdag->opens16);
    free(wdag->hash_next);
    free(wdag->super_meta);
    free(wdag->super_groups);
    free(wdag->super_spokes);
    free(wdag->super_rows32);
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

    mem += (size_t)wdag->super_cap << 6;
    mem += (size_t)wdag->row32_cap << 6;

    size_t b256 = wdag->sub256_cap;
    mem += b256 << 9;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += b256 << 5;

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

static uint32_t wide_alloc_super_dyn(WideDag *wdag, const uint8_t *w_hgap,
                                     uint64_t base_phi, uint64_t *cur_mod_idx,
                                     uint32_t arity)
{
    uint32_t eff_depth = 1u;
    if (arity > 16u) {
        eff_depth = 2u;
        uint32_t cap = 256u;
        while (cap < arity && eff_depth < WIDE_MAX_SUPER_DEPTH) {
            cap <<= 4;
            ++eff_depth;
        }
    }

    uint32_t n_sub256 = (arity + 255u) >> 8;
    wide_ensure_super_meta_cap(wdag, wdag->super_count + 1u);
    wide_ensure_sub256_cap(wdag, wdag->sub256_count + n_sub256);

    uint32_t super_id = wdag->super_count++;
    ++wdag->super_created;

    uint32_t sub_base = wdag->sub256_count;
    wdag->sub256_count += n_sub256;

    WideSuperMeta meta;
    memset(&meta, 0, sizeof(meta));
    meta.depth = eff_depth;
    meta.arity = arity;
    meta.sub256_base = sub_base;
    meta.sub256_count = n_sub256;

    uint32_t lvl0_off = 0u;
    uint32_t rows_u0 = 0u;
    if (eff_depth >= 3u) {
        rows_u0 = (n_sub256 + 15u) >> 4;
        lvl0_off = wdag->row32_count;
        wide_ensure_row32_cap(wdag, lvl0_off + rows_u0);
        wdag->row32_count += rows_u0;
        meta.lvl_row_off[0] = lvl0_off;
    }

    uint32_t total_cum = 0u;
    uint64_t mod_i = *cur_mod_idx;

    for (uint32_t b = 0; b < n_sub256; ++b) {
        uint32_t rem_spokes = arity - (b << 8);
        uint32_t sub_ar = rem_spokes > 256u ? 256u : rem_spokes;
        WideGroup16 *grp = &wdag->super_groups[sub_base + b];
        WideSpoke256 *spk = &wdag->super_spokes[sub_base + b];

        uint32_t local_cum = 0u;
        for (uint32_t i = 0; i < 256u; ++i) {
            if (i < sub_ar) {
                uint8_t hg = w_hgap[mod_i];
                if (++mod_i == base_phi)
                    mod_i = 0u;
                local_cum += (uint32_t)hg << 1;
                spk->spoke_end[i] = (uint16_t)local_cum;
            } else {
                spk->spoke_end[i] = UINT16_MAX;
            }
        }
        for (uint32_t g = 0; g < 16u; ++g)
            grp->group_end[g] = spk->spoke_end[(g << 4) + 15u];

        total_cum += local_cum;
        if (eff_depth >= 3u)
            wdag->super_rows32[lvl0_off + (b >> 4)].end[b & 15u] = total_cum;
    }

    *cur_mod_idx = mod_i;
    meta.total_ext = total_cum;

    if (eff_depth >= 3u) {
        uint32_t padded_u0 = rows_u0 << 4;
        for (uint32_t t = n_sub256; t < padded_u0; ++t)
            wdag->super_rows32[lvl0_off + (t >> 4)].end[t & 15u] = UINT32_MAX;

        uint32_t prev_rows = rows_u0;
        uint32_t prev_off = lvl0_off;
        for (uint32_t u = 1u; u + 2u < eff_depth; ++u) {
            uint32_t cur_rows = (prev_rows + 15u) >> 4;
            uint32_t cur_off = wdag->row32_count;
            wide_ensure_row32_cap(wdag, cur_off + cur_rows);
            wdag->row32_count += cur_rows;
            meta.lvl_row_off[u] = cur_off;

            uint32_t padded_cur = cur_rows << 4;
            for (uint32_t r = 0; r < padded_cur; ++r) {
                uint32_t val = (r < prev_rows)
                                   ? wdag->super_rows32[prev_off + r].end[15]
                                   : UINT32_MAX;
                wdag->super_rows32[cur_off + (r >> 4)].end[r & 15u] = val;
            }
            prev_rows = cur_rows;
            prev_off = cur_off;
        }
    }

    wdag->super_meta[super_id] = meta;
    return wide_make_super(super_id);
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

uint32_t wide_dag_compile_spokes_dyn(WideDag *wdag, const uint8_t *w_hgap,
                                     uint64_t base_phi, uint64_t tile_copies,
                                     uint32_t super_depth)
{
    if (super_depth < 1u)
        super_depth = 1u;
    if (super_depth > WIDE_MAX_SUPER_DEPTH)
        super_depth = WIDE_MAX_SUPER_DEPTH;

    uint32_t max_arity = UINT32_C(1) << (super_depth << 2);
    wdag->configured_depth = super_depth;
    wdag->configured_arity = max_arity;

    uint64_t total_phi = wheel_shift_add_mul(base_phi, tile_copies);
    uint64_t est_supers = (total_phi >> (super_depth << 2)) + 2u;
    if (est_supers < UINT64_C(0x3fffffff))
        wide_ensure_super_meta_cap(wdag, wdag->super_count + (uint32_t)est_supers);

    WideBuildLevel lvls[12];
    memset(lvls, 0, sizeof(lvls));

    uint64_t off = 0u;
    uint64_t mod_idx = 0u;
    while (off < total_phi) {
        uint64_t rem = total_phi - off;
        uint32_t chunk = rem > (uint64_t)max_arity ? max_arity : (uint32_t)rem;
        uint32_t sref = wide_alloc_super_dyn(wdag, w_hgap, base_phi, &mod_idx, chunk);
        wide_push_level(wdag, lvls, 0, sref);
        off += chunk;
    }
    return wide_finish_levels(wdag, lvls);
}

uint32_t wide_dag_compile_spokes(WideDag *wdag, const uint8_t *w_hgap, uint64_t phi)
{
    uint32_t d = wdag->configured_depth ? wdag->configured_depth : 2u;
    return wide_dag_compile_spokes_dyn(wdag, w_hgap, phi, 1u, d);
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
            u[i] = wide_make_super(i + 1u);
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
            refs[j] = wide_make_super(cur + j);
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
