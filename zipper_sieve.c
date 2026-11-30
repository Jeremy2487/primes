#ifdef __APPLE__
#define _DARWIN_C_SOURCE
#endif
#define _POSIX_C_SOURCE 200809L
#include "zipper_sieve.h"
#include "sieve.h"

#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* =========================================================================
   Zero-Multiply / Zero-Divide Integer Helpers (0 mul/madd/div/rem opcodes)
   ========================================================================= */

static inline uint64_t divmod_u64_nomul(uint64_t num, uint64_t den, uint64_t *rem_out)
{
    uint64_t q = 0, rem = 0;
    if (num != 0) {
        int top = 63 - __builtin_clzll(num);
        for (int b = top; b >= 0; --b) {
            rem = (rem << 1) | ((num >> b) & UINT64_C(1));
#if defined(__clang__) || defined(__GNUC__)
            __asm__("" : "+r"(rem));
#endif
            if (rem >= den) {
                rem -= den;
                q |= (UINT64_C(1) << b);
            }
        }
    }
    *rem_out = rem;
    return q;
}

static uint64_t isqrt_u64_nomul(uint64_t n)
{
    if (n < 2u)
        return n;
    uint64_t res = 0;
    for (int bit = 31; bit >= 0; --bit) {
        uint64_t cand = res | (UINT64_C(1) << bit);
        uint64_t sq = wheel_shift_add_mul(cand, cand);
        if (sq <= n && sq < WHEEL_SPAN_INF)
            res = cand;
    }
    return res;
}

static uint64_t walk_scale_hgap_slow(WalkCold *c, uint32_t hgap)
{
    if (hgap >= c->step_ext_cap) {
        uint32_t old_cap = c->step_ext_cap;
        uint32_t new_cap = old_cap ? old_cap : 32u;
        while (new_cap <= hgap)
            new_cap <<= 1;
        uint64_t *ext = realloc(c->step_ext, (size_t)new_cap << 3);
        if (!ext)
            abort();
        uint32_t start = old_cap;
        if (start == 0u) {
            for (uint32_t i = 0; i < 21u; ++i)
                ext[i] = c->step_even[i];
            start = 21u;
        }
        uint64_t acc = ext[start - 1u];
        uint64_t step2 = c->two_prime;
        for (uint32_t i = start; i < new_cap; ++i) {
#if defined(__clang__) || defined(__GNUC__)
            __asm__("" : "+r"(acc), "+r"(step2));
#endif
            acc += step2;
            ext[i] = acc;
        }
        c->step_ext = ext;
        c->step_ext_cap = new_cap;
    }
    return c->step_ext[hgap];
}

static inline uint64_t walk_scale_hgap(WalkCold *c, uint32_t hgap)
{
    if (__builtin_expect(hgap < 21u, 1))
        return c->step_even[hgap];
    return walk_scale_hgap_slow(c, hgap);
}

static inline void walk_cold_init_fast(WalkCold *c, uint64_t prime, uint32_t ver_idx)
{
    memset(c, 0, sizeof(*c));
    c->prime = prime;
    c->two_prime = prime + prime;
    c->ver_idx = ver_idx;
    uint64_t acc = 0;
    uint64_t step2 = c->two_prime;
    c->step_even[0] = 0;
    for (uint32_t k = 1u; k < 21u; ++k) {
#if defined(__clang__) || defined(__GNUC__)
        __asm__("" : "+r"(acc), "+r"(step2));
#endif
        acc += step2;
        c->step_even[k] = acc;
    }
}

/* =========================================================================
   SpokeChunkBank: 16-ary Persistent COW Multiplier DAG (M_CHUNK = 30,030)
   ========================================================================= */

#define M_CHUNK_SPAN UINT64_C(30030)
#define MREF_LEAF_BIT UINT32_C(0x80000000)

/* 64-byte leaf (indexed via id << 6, 0 madd/mul) */
typedef struct {
    uint16_t off[16];
    uint32_t len;
    uint8_t pad[28];
} MLeaf16;

_Static_assert(sizeof(MLeaf16) == 64, "MLeaf16 must be 64 bytes (power of 2)");

/* 128-byte internal 16-ary node (indexed via id << 7, 0 madd/mul) */
typedef struct {
    uint16_t max_off[16];
    uint32_t child[16];
    uint32_t arity;
    uint8_t pad[28];
} MNode16;

_Static_assert(sizeof(MNode16) == 128, "MNode16 must be 128 bytes (power of 2)");

/* 32-byte chunk record (indexed via chunk << 5, 0 madd/mul) */
typedef struct {
    uint32_t *ver_roots;
    uint32_t ver_count;
    uint32_t frozen_root;
    uint64_t pad0;
    uint64_t pad1;
} MChunkRec;

_Static_assert(sizeof(MChunkRec) == 32, "MChunkRec must be 32 bytes (power of 2)");

struct SpokeChunkBank {
    MLeaf16 *leaves;
    uint32_t leaf_count;
    uint32_t leaf_cap;

    MNode16 *nodes;
    uint32_t node_count;
    uint32_t node_cap;

    uint32_t w13_root;
    uint64_t max_n_hint;

    uint64_t *primes;
    uint32_t prime_count;
    uint32_t prime_cap;
    uint32_t scanned_chunks_for_primes;

    MChunkRec *chunks;
    uint32_t chunk_count;
    uint32_t chunk_cap;
};

static uint32_t mchunk_alloc_leaf(SpokeChunkBank *b, const uint16_t *offs, uint32_t len)
{
    if (b->leaf_count >= b->leaf_cap) {
        uint32_t ncap = b->leaf_cap ? (b->leaf_cap << 1) : 1024u;
        b->leaves = realloc(b->leaves, (size_t)ncap << 6);
        if (!b->leaves)
            abort();
        b->leaf_cap = ncap;
    }
    uint32_t id = b->leaf_count++;
    MLeaf16 *lf = &b->leaves[id];
    lf->len = len;
    for (uint32_t i = 0; i < 16u; ++i)
        lf->off[i] = (i < len) ? offs[i] : UINT16_MAX;
    return id | MREF_LEAF_BIT;
}

static uint32_t mchunk_alloc_node(SpokeChunkBank *b, const uint32_t *ch,
                                  const uint16_t *mx, uint32_t arity)
{
    if (b->node_count >= b->node_cap) {
        uint32_t ncap = b->node_cap ? (b->node_cap << 1) : 256u;
        b->nodes = realloc(b->nodes, (size_t)ncap << 7);
        if (!b->nodes)
            abort();
        b->node_cap = ncap;
    }
    uint32_t id = b->node_count++;
    MNode16 *nd = &b->nodes[id];
    nd->arity = arity;
    for (uint32_t i = 0; i < 16u; ++i) {
        nd->child[i] = (i < arity) ? ch[i] : 0u;
        nd->max_off[i] = (i < arity) ? mx[i] : UINT16_MAX;
    }
    return id;
}

static inline uint16_t mref_max_off(const SpokeChunkBank *b, uint32_t ref)
{
    if (ref & MREF_LEAF_BIT) {
        const MLeaf16 *lf = &b->leaves[ref & UINT32_C(0x7fffffff)];
        return lf->off[lf->len - 1u];
    }
    const MNode16 *nd = &b->nodes[ref];
    return nd->max_off[nd->arity - 1u];
}

static uint32_t mchunk_strike_sorted(SpokeChunkBank *b, uint32_t ref,
                                     const uint16_t *targets,
                                     uint32_t *t_idx, uint32_t t_len)
{
    if (ref == 0u || *t_idx >= t_len)
        return ref;
    uint16_t rmax = mref_max_off(b, ref);
    while (*t_idx < t_len && targets[*t_idx] > rmax)
        return ref;

    if (ref & MREF_LEAF_BIT) {
        MLeaf16 src = b->leaves[ref & UINT32_C(0x7fffffff)];
        uint16_t kept[16];
        uint32_t klen = 0;
        bool changed = false;
        for (uint32_t j = 0; j < src.len; ++j) {
            uint16_t v = src.off[j];
            while (*t_idx < t_len && targets[*t_idx] < v)
                ++(*t_idx);
            if (*t_idx < t_len && targets[*t_idx] == v) {
                ++(*t_idx);
                changed = true;
            } else {
                kept[klen++] = v;
            }
        }
        if (!changed)
            return ref;
        if (klen == 0u)
            return 0u;
        return mchunk_alloc_leaf(b, kept, klen);
    }

    MNode16 src = b->nodes[ref];
    uint32_t n_child[16];
    uint16_t n_max[16];
    uint32_t n_arity = 0;
    bool changed = false;
    for (uint32_t j = 0; j < src.arity; ++j) {
        uint32_t c_old = src.child[j];
        uint32_t c_new = mchunk_strike_sorted(b, c_old, targets, t_idx, t_len);
        if (c_new != c_old)
            changed = true;
        if (c_new != 0u) {
            n_child[n_arity] = c_new;
            n_max[n_arity] = mref_max_off(b, c_new);
            ++n_arity;
        }
    }
    if (!changed)
        return ref;
    if (n_arity == 0u)
        return 0u;
    if (n_arity == 1u)
        return n_child[0];
    return mchunk_alloc_node(b, n_child, n_max, n_arity);
}

static void spchunk_register_prime(SpokeChunkBank *b, uint64_t p)
{
    if (b->prime_count > 0u && b->primes[b->prime_count - 1u] >= p)
        return;
    if (b->prime_count >= b->prime_cap) {
        b->prime_cap <<= 1;
        b->primes = realloc(b->primes, (size_t)b->prime_cap << 3);
        if (!b->primes)
            abort();
    }
    b->primes[b->prime_count++] = p;
}

static void spchunk_collect_primes_from_ref(SpokeChunkBank *b, uint32_t ref,
                                            uint64_t chunk_lo, uint64_t min_p)
{
    if (ref == 0u)
        return;
    if (ref & MREF_LEAF_BIT) {
        MLeaf16 lf = b->leaves[ref & UINT32_C(0x7fffffff)];
        for (uint32_t i = 0; i < lf.len; ++i) {
            uint64_t val = chunk_lo + (uint64_t)lf.off[i];
            if (val >= min_p)
                spchunk_register_prime(b, val);
        }
        return;
    }
    MNode16 nd = b->nodes[ref];
    for (uint32_t i = 0; i < nd.arity; ++i)
        spchunk_collect_primes_from_ref(b, nd.child[i], chunk_lo, min_p);
}

static uint32_t spchunk_get_root(SpokeChunkBank *b, uint32_t ver_idx, uint32_t chunk_idx);

static uint64_t spchunk_seek_ge(SpokeChunkBank *b, uint32_t ver_idx,
                                uint64_t m_min, WalkCold *c)
{
    uint64_t rem = 0;
    uint32_t c_idx = (m_min > 1u)
                         ? (uint32_t)divmod_u64_nomul(m_min - 1u, M_CHUNK_SPAN, &rem)
                         : 0u;
    uint16_t target_off = (m_min > 1u) ? (uint16_t)rem : 0u;

    for (;;) {
        uint32_t root = spchunk_get_root(b, ver_idx, c_idx);
        if (root != 0u && target_off <= mref_max_off(b, root)) {
            uint32_t cur = root;
            uint32_t d = 0;
            while ((cur & MREF_LEAF_BIT) == 0u) {
                const MNode16 *nd = &b->nodes[cur];
                uint32_t sl = wide16_u16_lower_bound(nd->max_off, target_off);
                c->m_node[d] = cur;
                c->m_slot[d] = (uint8_t)sl;
                ++d;
                cur = nd->child[sl];
            }
            uint32_t lid = cur & UINT32_C(0x7fffffff);
            const MLeaf16 *lf = &b->leaves[lid];
            uint32_t idx = wide16_u16_lower_bound(lf->off, target_off);
            uint16_t found_off = lf->off[idx];
            c->cur_offs = (const uint16_t *)(uintptr_t)lid;
            c->chunk_idx = c_idx;
            c->mdepth = (uint8_t)d;
            c->cur_len = (uint8_t)lf->len;
            c->cur_idx = (uint8_t)(idx + 1u);
            c->prev_off = (int32_t)found_off;
            return 1u + wheel_shift_add_mul(M_CHUNK_SPAN, c_idx) + (uint64_t)found_off;
        }
        ++c_idx;
        target_off = 0u;
    }
}

static uint32_t spchunk_advance_slow(SpokeChunkBank *b, WalkCold *c)
{
    uint32_t d = c->mdepth;
    uint32_t cur = 0u;
    while (d > 0u) {
        uint32_t nid = c->m_node[d - 1u];
        uint32_t next_sl = (uint32_t)c->m_slot[d - 1u] + 1u;
        if (next_sl < b->nodes[nid].arity) {
            c->m_slot[d - 1u] = (uint8_t)next_sl;
            cur = b->nodes[nid].child[next_sl];
            break;
        }
        --d;
    }
    if (cur == 0u) {
        d = 0u;
        do {
            ++c->chunk_idx;
            c->prev_off -= (int32_t)M_CHUNK_SPAN;
            cur = spchunk_get_root(b, c->ver_idx, c->chunk_idx);
        } while (cur == 0u);
    }
    while ((cur & MREF_LEAF_BIT) == 0u) {
        c->m_node[d] = cur;
        c->m_slot[d] = 0u;
        ++d;
        cur = b->nodes[cur].child[0];
    }
    uint32_t lid = cur & UINT32_C(0x7fffffff);
    const MLeaf16 *lf = &b->leaves[lid];
    c->cur_offs = (const uint16_t *)(uintptr_t)lid;
    c->mdepth = (uint8_t)d;
    c->cur_len = (uint8_t)lf->len;
    c->cur_idx = 1u;
    int32_t next_off = (int32_t)lf->off[0];
    uint32_t hgap = (uint32_t)(next_off - c->prev_off) >> 1;
    c->prev_off = next_off;
    return hgap;
}

static inline uint32_t spchunk_next_hgap(SpokeChunkBank *b, WalkCold *c)
{
    if (__builtin_expect(c->cur_idx < c->cur_len, 1)) {
        uint32_t lid = (uint32_t)(uintptr_t)c->cur_offs;
        int32_t next_off = (int32_t)b->leaves[lid].off[c->cur_idx++];
        uint32_t hgap = (uint32_t)(next_off - c->prev_off) >> 1;
        c->prev_off = next_off;
        return hgap;
    }
    return spchunk_advance_slow(b, c);
}

static void spchunk_build_next(SpokeChunkBank *b)
{
    uint32_t c = b->chunk_count;
    if (c >= b->chunk_cap) {
        b->chunk_cap <<= 1;
        b->chunks = realloc(b->chunks, (size_t)b->chunk_cap << 5);
        if (!b->chunks)
            abort();
    }

    uint64_t m_lo = 1u + wheel_shift_add_mul(M_CHUNK_SPAN, c);
    uint64_t m_hi = m_lo + (M_CHUNK_SPAN - 1u);
    uint64_t freeze_q = isqrt_u64_nomul(m_hi);
    uint64_t reader_cap = freeze_q;

    if (c > 0u && b->max_n_hint > 0u) {
        uint64_t rem_cap = 0;
        uint64_t p_max = divmod_u64_nomul(b->max_n_hint + UINT64_C(60060), m_lo, &rem_cap) + 2u;
        if (p_max < reader_cap)
            reader_cap = p_max;
    }

    while (c > 0u &&
           (b->prime_count == 0u || b->primes[b->prime_count - 1u] <= reader_cap) &&
           b->scanned_chunks_for_primes < c) {
        uint32_t sc = b->scanned_chunks_for_primes++;
        uint64_t sc_lo = 1u + wheel_shift_add_mul(M_CHUNK_SPAN, sc);
        spchunk_collect_primes_from_ref(b, b->chunks[sc].frozen_root, sc_lo, 17u);
    }

    if (c == 0u) {
        uint32_t *vers = calloc(64u, sizeof(uint32_t));
        if (!vers)
            abort();
        b->chunks[0] = (MChunkRec){
            .ver_roots = vers,
            .ver_count = 1u,
            .frozen_root = b->w13_root
        };
        b->chunk_count = 1u;

        uint32_t cur_root = b->w13_root;
        vers[0] = cur_root;
        uint32_t v_idx = 0u;
        uint16_t targets[512];

        for (;;) {
            WalkCold scan;
            memset(&scan, 0, sizeof(scan));
            uint64_t min_cand = (v_idx == 0u) ? 17u : (b->primes[v_idx - 1u] + 2u);
            uint64_t q = spchunk_seek_ge(b, v_idx, min_cand, &scan);
            if (q > freeze_q)
                break;
            spchunk_register_prime(b, q);

            WalkCold mwalk;
            walk_cold_init_fast(&mwalk, q, v_idx);
            uint64_t m0 = spchunk_seek_ge(b, v_idx, q, &mwalk);
            uint64_t pos = wheel_shift_add_mul(q, m0);
            uint32_t nt = 0u;
            while (pos <= m_hi) {
                targets[nt++] = (uint16_t)(pos - 1u);
                uint32_t hg = spchunk_next_hgap(b, &mwalk);
                pos += walk_scale_hgap(&mwalk, hg);
            }
            free(mwalk.step_ext);

            if (nt > 0u) {
                uint32_t tidx = 0u;
                cur_root = mchunk_strike_sorted(b, cur_root, targets, &tidx, nt);
            }
            ++v_idx;
            vers[v_idx] = cur_root;
            b->chunks[0].ver_count = v_idx + 1u;
            b->chunks[0].frozen_root = cur_root;
        }
        spchunk_collect_primes_from_ref(b, cur_root, 1u, 17u);
        b->scanned_chunks_for_primes = 1u;
        return;
    }

    uint32_t k = 0u;
    while (k < b->prime_count && b->primes[k] <= reader_cap)
        ++k;

    uint32_t alloc_vers = 1u;
    while (alloc_vers <= k + 1u)
        alloc_vers <<= 1;
    uint32_t *vers = calloc(alloc_vers, sizeof(uint32_t));
    if (!vers)
        abort();

    b->chunks[c] = (MChunkRec){
        .ver_roots = vers,
        .ver_count = k + 1u,
        .frozen_root = b->w13_root
    };
    ++b->chunk_count;

    uint32_t cur_root = b->w13_root;
    vers[0] = cur_root;
    uint16_t targets[512];

    for (uint32_t i = 0; i < k; ++i) {
        uint64_t q = b->primes[i];
        uint64_t rem_lo = 0;
        uint64_t quo_lo = divmod_u64_nomul(m_lo, q, &rem_lo);
        uint64_t m_min = rem_lo ? (quo_lo + 1u) : quo_lo;
        if (m_min < q)
            m_min = q;

        uint64_t rem_hi = 0;
        uint64_t m_max = divmod_u64_nomul(m_hi, q, &rem_hi);

        if (m_min <= m_max) {
            WalkCold mwalk;
            walk_cold_init_fast(&mwalk, q, i);
            uint64_t m0 = spchunk_seek_ge(b, i, m_min, &mwalk);
            uint64_t pos = wheel_shift_add_mul(q, m0);
            uint32_t nt = 0u;
            while (pos <= m_hi) {
                targets[nt++] = (uint16_t)(pos - m_lo);
                uint32_t hg = spchunk_next_hgap(b, &mwalk);
                pos += walk_scale_hgap(&mwalk, hg);
            }
            free(mwalk.step_ext);

            if (nt > 0u) {
                uint32_t tidx = 0u;
                cur_root = mchunk_strike_sorted(b, cur_root, targets, &tidx, nt);
            }
        }
        vers[i + 1u] = cur_root;
    }
    b->chunks[c].frozen_root = cur_root;
}

static uint32_t spchunk_get_root(SpokeChunkBank *b, uint32_t ver_idx, uint32_t chunk_idx)
{
    while (b->chunk_count <= chunk_idx)
        spchunk_build_next(b);
    const MChunkRec *rec = &b->chunks[chunk_idx];
    return (ver_idx < rec->ver_count) ? rec->ver_roots[ver_idx] : rec->frozen_root;
}

static uint32_t spchunk_build_w13_tree(SpokeChunkBank *b, const uint8_t *w13_hgaps)
{
    uint32_t leaf_refs[360];
    uint16_t cur_off = 0u;
    uint32_t h_idx = 0u;
    for (uint32_t lf = 0; lf < 360u; ++lf) {
        uint16_t block[16];
        for (uint32_t j = 0; j < 16u; ++j) {
            block[j] = cur_off;
            cur_off = (uint16_t)(cur_off + ((uint16_t)w13_hgaps[h_idx++] << 1));
        }
        leaf_refs[lf] = mchunk_alloc_leaf(b, block, 16u);
    }

    uint32_t l1_refs[23];
    uint32_t idx = 0u;
    for (uint32_t g = 0; g < 23u; ++g) {
        uint32_t rem = 360u - idx;
        uint32_t ar = rem > 16u ? 16u : rem;
        uint32_t ch[16];
        uint16_t mx[16];
        for (uint32_t j = 0; j < ar; ++j) {
            ch[j] = leaf_refs[idx + j];
            mx[j] = mref_max_off(b, ch[j]);
        }
        l1_refs[g] = mchunk_alloc_node(b, ch, mx, ar);
        idx += ar;
    }

    uint32_t l2_refs[2];
    {
        uint32_t ch0[16];
        uint16_t mx0[16];
        for (uint32_t j = 0; j < 16u; ++j) {
            ch0[j] = l1_refs[j];
            mx0[j] = mref_max_off(b, ch0[j]);
        }
        l2_refs[0] = mchunk_alloc_node(b, ch0, mx0, 16u);

        uint32_t ch1[16];
        uint16_t mx1[16];
        for (uint32_t j = 0; j < 7u; ++j) {
            ch1[j] = l1_refs[16u + j];
            mx1[j] = mref_max_off(b, ch1[j]);
        }
        l2_refs[1] = mchunk_alloc_node(b, ch1, mx1, 7u);
    }

    uint16_t root_mx[2] = {
        mref_max_off(b, l2_refs[0]),
        mref_max_off(b, l2_refs[1])
    };
    return mchunk_alloc_node(b, l2_refs, root_mx, 2u);
}

static SpokeChunkBank *spchunk_create(uint64_t max_n_hint, const uint8_t *opt_w13_hg)
{
    SpokeChunkBank *b = calloc(1, sizeof(*b));
    if (!b)
        return NULL;
    b->leaf_cap = 1024u;
    b->node_cap = 256u;
    b->prime_cap = 4096u;
    b->chunk_cap = 32u;
    b->max_n_hint = max_n_hint;

    b->leaves = malloc((size_t)b->leaf_cap << 6);
    b->nodes = malloc((size_t)b->node_cap << 7);
    b->primes = malloc((size_t)b->prime_cap << 3);
    b->chunks = calloc(b->chunk_cap, sizeof(MChunkRec));
    if (!b->leaves || !b->nodes || !b->primes || !b->chunks)
        abort();

    b->leaf_count = 1u;
    b->node_count = 1u;

    uint8_t *owned_w13 = NULL;
    if (!opt_w13_hg) {
        (void)wide_dag_build_spoke_wheel(NULL, 13u, NULL, NULL, NULL, &owned_w13);
        opt_w13_hg = owned_w13;
    }
    b->w13_root = spchunk_build_w13_tree(b, opt_w13_hg);
    free(owned_w13);

    spchunk_build_next(b);
    return b;
}

static void spchunk_ensure_for_limit(SpokeChunkBank *b, uint64_t limit, uint32_t first_striker_p)
{
    uint64_t sqrt_lim = isqrt_u64_nomul(limit);
    while (b->prime_count == 0u || b->primes[b->prime_count - 1u] < sqrt_lim) {
        uint32_t need_c = b->scanned_chunks_for_primes;
        while (b->chunk_count <= need_c)
            spchunk_build_next(b);
        uint64_t sc_lo = 1u + wheel_shift_add_mul(M_CHUNK_SPAN, need_c);
        spchunk_collect_primes_from_ref(b, b->chunks[need_c].frozen_root, sc_lo, 17u);
        b->scanned_chunks_for_primes = need_c + 1u;
        if (sc_lo + M_CHUNK_SPAN > sqrt_lim + 64u)
            break;
    }

    uint32_t p_den = first_striker_p >= 17u ? first_striker_p : 17u;
    uint64_t rem = 0;
    uint64_t max_m = divmod_u64_nomul(limit, p_den, &rem) + 2u;
    uint64_t rem_c = 0;
    uint32_t max_chunk = (uint32_t)divmod_u64_nomul(max_m, M_CHUNK_SPAN, &rem_c) + 1u;
    while (b->chunk_count <= max_chunk)
        spchunk_build_next(b);
}

static size_t spchunk_memory_bytes(const SpokeChunkBank *b)
{
    if (!b)
        return 0;
    size_t mem = sizeof(*b);
    size_t lc = b->leaf_cap;
    size_t nc = b->node_cap;
    mem += lc << 6;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += nc << 7;
    mem += (size_t)b->prime_cap << 3;
    mem += (size_t)b->chunk_cap << 5;
    return mem;
}

static void spchunk_destroy(SpokeChunkBank *b)
{
    if (!b)
        return;
    for (uint32_t c = 0; c < b->chunk_count; ++c)
        free(b->chunks[c].ver_roots);
    free(b->leaves);
    free(b->nodes);
    free(b->primes);
    free(b->chunks);
    free(b);
}

/* =========================================================================
   POC4 Core: Dynamic K(n)=16^D(n) ZipFrameDyn + Zero-Memset 64-ary Pyramid
   ========================================================================= */

static inline void zframe_clear_all_sparse(ZipFrameDyn *lf)
{
    uint64_t rm = lf->root_mask;
    if (__builtin_expect(rm == 0u, 1))
        return;
    while (rm != 0u) {
        uint32_t w2 = (uint32_t)__builtin_ctzll(rm);
        rm &= rm - 1u;
        uint64_t m2 = lf->l2_mask[w2];
        lf->l2_mask[w2] = 0u;
        while (m2 != 0u) {
            uint32_t b2 = (uint32_t)__builtin_ctzll(m2);
            m2 &= m2 - 1u;
            uint32_t w1 = (w2 << 6) + b2;
            uint64_t m1 = lf->l1_mask[w1];
            lf->l1_mask[w1] = 0u;
            while (m1 != 0u) {
                uint32_t b1 = (uint32_t)__builtin_ctzll(m1);
                m1 &= m1 - 1u;
                lf->l0_mask[(w1 << 6) + b1] = 0u;
            }
        }
    }
    lf->root_mask = 0u;
}

static void zframe_ensure_capacity(ZipFrameDyn *lf, uint32_t needed_arity)
{
    if (needed_arity <= lf->cap_arity)
        return;
    zframe_clear_all_sparse(lf);

    uint32_t cap = 256u;
    while (cap < needed_arity)
        cap <<= 4;

    uint32_t n0 = (cap + 63u) >> 6;
    uint32_t n1 = (n0 + 63u) >> 6;
    uint32_t n2 = (n1 + 63u) >> 6;

    free(lf->slot_waiters);
    free(lf->l0_mask);
    free(lf->l1_mask);
    free(lf->l2_mask);

    lf->slot_waiters = malloc((size_t)cap << 2);
    lf->l0_mask = calloc(n0, sizeof(uint64_t));
    lf->l1_mask = calloc(n1, sizeof(uint64_t));
    lf->l2_mask = calloc(n2, sizeof(uint64_t));
    if (!lf->slot_waiters || !lf->l0_mask || !lf->l1_mask || !lf->l2_mask)
        abort();

    lf->root_mask = 0u;
    lf->cap_arity = cap;
}

static void zframe_destroy(ZipFrameDyn *lf)
{
    free(lf->slot_waiters);
    free(lf->l0_mask);
    free(lf->l1_mask);
    free(lf->l2_mask);
    memset(lf, 0, sizeof(*lf));
}

static size_t zframe_memory_bytes(const ZipFrameDyn *lf)
{
    if (lf->cap_arity == 0u)
        return 0u;
    uint32_t n0 = (lf->cap_arity + 63u) >> 6;
    uint32_t n1 = (n0 + 63u) >> 6;
    uint32_t n2 = (n1 + 63u) >> 6;
    size_t mem = (size_t)lf->cap_arity << 2;
    mem += (size_t)(n0 + n1 + n2) << 3;
    return mem;
}

static inline void zframe_park_slot(ZipFrameDyn *lf, WalkHot *hot,
                                    uint32_t slot, uint32_t wid, uint64_t rem_ord)
{
    uint32_t w0 = slot >> 6;
    uint64_t b0 = UINT64_C(1) << (slot & 63u);
    uint64_t prev0 = lf->l0_mask[w0];
    hot[wid].ordinary = rem_ord;
    hot[wid].next_walk = (prev0 & b0) ? lf->slot_waiters[slot] : WALK_NONE;
    lf->slot_waiters[slot] = wid;
    if ((prev0 & b0) == 0u) {
        lf->l0_mask[w0] = prev0 | b0;
        if (prev0 == 0u) {
            uint32_t w1 = w0 >> 6;
            uint64_t b1 = UINT64_C(1) << (w0 & 63u);
            uint64_t prev1 = lf->l1_mask[w1];
            lf->l1_mask[w1] = prev1 | b1;
            if (prev1 == 0u) {
                uint32_t w2 = w1 >> 6;
                uint64_t b2 = UINT64_C(1) << (w1 & 63u);
                lf->l2_mask[w2] |= b2;
                lf->root_mask |= (UINT64_C(1) << w2);
            }
        }
    }
}

static inline void zframe_clear_slot(ZipFrameDyn *lf, uint32_t slot)
{
    uint32_t w0 = slot >> 6;
    uint64_t m0 = lf->l0_mask[w0] & ~(UINT64_C(1) << (slot & 63u));
    lf->l0_mask[w0] = m0;
    if (m0 == 0u) {
        uint32_t w1 = w0 >> 6;
        uint64_t m1 = lf->l1_mask[w1] & ~(UINT64_C(1) << (w0 & 63u));
        lf->l1_mask[w1] = m1;
        if (m1 == 0u) {
            uint32_t w2 = w1 >> 6;
            uint64_t m2 = lf->l2_mask[w2] & ~(UINT64_C(1) << (w1 & 63u));
            lf->l2_mask[w2] = m2;
            if (m2 == 0u)
                lf->root_mask &= ~(UINT64_C(1) << w2);
        }
    }
}

/* Finds next set waiter slot >= `from` in O(1) __builtin_ctzll instructions
   across up to 16,777,216 spokes (0 linear word scans!). */
static inline uint32_t zframe_next_set(const ZipFrameDyn *lf, uint32_t from,
                                       uint32_t limit_slot)
{
    if (lf->root_mask == 0u || from >= limit_slot)
        return limit_slot;

    uint32_t w0 = from >> 6;
    uint64_t m0 = lf->l0_mask[w0] & (~UINT64_C(0) << (from & 63u));
    if (m0 != 0u) {
        uint32_t idx = (w0 << 6) + (uint32_t)__builtin_ctzll(m0);
        return idx < limit_slot ? idx : limit_slot;
    }

    uint32_t w1 = w0 >> 6;
    uint32_t next_b1 = (w0 & 63u) + 1u;
    uint64_t m1 = (next_b1 < 64u) ? (lf->l1_mask[w1] & (~UINT64_C(0) << next_b1)) : 0u;
    if (m1 != 0u) {
        w0 = (w1 << 6) + (uint32_t)__builtin_ctzll(m1);
        uint32_t idx = (w0 << 6) + (uint32_t)__builtin_ctzll(lf->l0_mask[w0]);
        return idx < limit_slot ? idx : limit_slot;
    }

    uint32_t w2 = w1 >> 6;
    uint32_t next_b2 = (w1 & 63u) + 1u;
    uint64_t m2 = (next_b2 < 64u) ? (lf->l2_mask[w2] & (~UINT64_C(0) << next_b2)) : 0u;
    if (m2 == 0u) {
        uint32_t next_r = w2 + 1u;
        uint64_t rm = (next_r < 64u) ? (lf->root_mask & (~UINT64_C(0) << next_r)) : 0u;
        if (rm == 0u)
            return limit_slot;
        w2 = (uint32_t)__builtin_ctzll(rm);
        m2 = lf->l2_mask[w2];
    }
    w1 = (w2 << 6) + (uint32_t)__builtin_ctzll(m2);
    w0 = (w1 << 6) + (uint32_t)__builtin_ctzll(lf->l1_mask[w1]);
    uint32_t idx = (w0 << 6) + (uint32_t)__builtin_ctzll(lf->l0_mask[w0]);
    return idx < limit_slot ? idx : limit_slot;
}

static uint64_t periodic_seek_ge(const uint8_t *hgaps, uint32_t phi,
                                 uint64_t period, uint64_t m_min, WalkCold *c)
{
    uint64_t r_per = 0;
    uint64_t q_per = (m_min > 1u)
                         ? divmod_u64_nomul(m_min - 1u, period, &r_per)
                         : 0u;
    uint64_t cur_off = 0;
    uint32_t idx = 0;
    while (idx < phi && cur_off < r_per) {
        cur_off += (uint64_t)hgaps[idx] << 1;
        ++idx;
    }
    if (idx >= phi) {
        ++q_per;
        cur_off = 0;
        idx = 0;
    }
    c->per_hgaps = hgaps;
    c->per_len = phi;
    c->per_idx = idx;
    c->is_periodic = 1u;
    return 1u + wheel_shift_add_mul(period, q_per) + cur_off;
}

static inline uint32_t walk_next_hgap(SpokeChunkBank *bank, WalkCold *c)
{
    if (__builtin_expect(!c->is_periodic, 1))
        return spchunk_next_hgap(bank, c);
    uint32_t hg = c->per_hgaps[c->per_idx++];
    if (c->per_idx == c->per_len)
        c->per_idx = 0u;
    return hg;
}

static inline void sieve_enter_super_dyn(ZipperSieve *s, uint32_t super_id,
                                         uint64_t sub_start, uint32_t due_list)
{
    const WideDag *dag = s->dag_view;
    const WideSuperMeta *meta = &dag->super_meta[super_id];
    ZipFrameDyn *lf = &s->lframe;

    if (meta->arity > lf->cap_arity)
        zframe_ensure_capacity(lf, meta->arity);
    else
        zframe_clear_all_sparse(lf);

    lf->sub_start = sub_start;
    lf->sub_end = sub_start + (uint64_t)meta->total_ext;
    lf->super_id = super_id;
    /* Skip spoke 0 (integer 1) at the very start of [1, limit]! */
    lf->cur_slot = (s->win_start == 1u && sub_start == 0u) ? 1u : 0u;
    lf->arity = meta->arity;
    lf->active = 1u;

    if (due_list != WALK_NONE) {
        uint32_t d_stages = meta->depth;
        uint32_t wid = due_list;
        while (wid != WALK_NONE) {
            uint32_t nxt = s->hot[wid].next_walk;
            uint32_t ord32 = (uint32_t)s->hot[wid].ordinary;
            ++s->wide_cmps;
            s->simd_stages += d_stages;
            uint32_t prev_end = 0u;
            uint32_t slot = wide_super_dyn_find_slot(dag, meta, ord32, &prev_end);
            zframe_park_slot(lf, s->hot, slot, wid, (uint64_t)(ord32 - prev_end));
            wid = nxt;
        }
    }
}

static inline void sieve_push_upper16(ZipperSieve *s, uint32_t node_id,
                                      uint64_t sub_start, uint32_t due_list)
{
    const WideDag *dag = s->dag_view;
    const WideNode16 *nd = &dag->nodes[node_id];
    ZipFrame16 *uf = &s->ustack[s->udepth++];
    uf->sub_start = sub_start;
    uf->sub_end = sub_start + nd->child_end[nd->arity - 1u];
    uf->node_id = node_id;
    uf->cur_slot = 0u;
    uf->arity = nd->arity;

    uint32_t mask = 0u;
    if (due_list != WALK_NONE) {
        uint32_t wid = due_list;
        while (wid != WALK_NONE) {
            uint32_t nxt = s->hot[wid].next_walk;
            uint64_t ord = s->hot[wid].ordinary;
            ++s->wide_cmps;
            ++s->simd_stages;
            uint32_t slot = wide16_u64_find_slot(nd->child_end, ord);
            uint64_t prev_end = slot ? nd->child_end[slot - 1u] : 0u;
            uint32_t bit = UINT32_C(1) << slot;
            s->hot[wid].ordinary = ord - prev_end;
            s->hot[wid].next_walk = (mask & bit) ? uf->slot_waiters[slot] : WALK_NONE;
            uf->slot_waiters[slot] = wid;
            mask |= bit;
            wid = nxt;
        }
    }
    uf->waiter_mask = mask;
}

static inline void sieve_mount_root(ZipperSieve *s, uint32_t root_ref, uint32_t due_list)
{
    s->udepth = 0u;
    s->lframe.active = 0u;
    zframe_clear_all_sparse(&s->lframe);
    s->has_pending_leaf = false;
    s->due_here = WALK_NONE;
    s->focus_active = true;

    if (wide_tag(root_ref) == WIDE_TAG_SUPER)
        sieve_enter_super_dyn(s, wide_id(root_ref), 0u, due_list);
    else
        sieve_push_upper16(s, wide_id(root_ref), 0u, due_list);
}

/* Intra-SuperDyn O(1) Fast Path + Exponential Finger LCA Search */
static inline void sieve_park_walk_finger(ZipperSieve *s, uint32_t wid, uint64_t target_rel)
{
    const WideDag *dag = s->dag_view;

    /* Fast path: strike lands inside the active K(n)-spoke leaf-parent frame! */
    if (s->lframe.active && target_rel < s->lframe.sub_end) {
        const WideSuperMeta *meta = &dag->super_meta[s->lframe.super_id];
        ++s->lca_probes;
        ++s->wide_cmps;
        s->simd_stages += meta->depth;
        uint32_t local_ord = (uint32_t)(target_rel - s->lframe.sub_start);
        uint32_t prev_end = 0u;
        uint32_t slot = wide_super_dyn_find_slot(dag, meta, local_ord, &prev_end);
        zframe_park_slot(&s->lframe, s->hot, slot, wid,
                         (uint64_t)(local_ord - prev_end));
        return;
    }

    if (s->udepth == 0u || target_rel >= s->ustack[0].sub_end) {
        s->hot[wid].ordinary = target_rel - s->win_ext;
        s->hot[wid].next_walk = s->overflow_waiters;
        s->overflow_waiters = wid;
        return;
    }

    uint32_t bot = s->udepth - 1u;
    ++s->lca_probes;
    uint32_t d_star = 0u;
    if (target_rel < s->ustack[bot].sub_end) {
        d_star = bot;
    } else {
        uint32_t step = 1u;
        uint32_t hi_fail = bot;
        uint32_t lo_ok = 0u;
        for (;;) {
            if (step >= hi_fail) {
                lo_ok = 0u;
                break;
            }
            uint32_t probe = hi_fail - step;
            ++s->lca_probes;
            if (target_rel < s->ustack[probe].sub_end) {
                lo_ok = probe;
                break;
            }
            hi_fail = probe;
            step <<= 1;
        }
        while (lo_ok + 1u < hi_fail) {
            uint32_t mid = (lo_ok + hi_fail) >> 1;
            ++s->lca_probes;
            if (target_rel < s->ustack[mid].sub_end)
                lo_ok = mid;
            else
                hi_fail = mid;
        }
        d_star = lo_ok;
    }

    ZipFrame16 *uf = &s->ustack[d_star];
    const WideNode16 *nd = &dag->nodes[uf->node_id];
    uint64_t local_ord = target_rel - uf->sub_start;
    ++s->wide_cmps;
    ++s->simd_stages;
    uint32_t slot = wide16_u64_find_slot(nd->child_end, local_ord);
    uint64_t prev_end = slot ? nd->child_end[slot - 1u] : 0u;
    uint32_t bit = UINT32_C(1) << slot;
    s->hot[wid].ordinary = local_ord - prev_end;
    s->hot[wid].next_walk = (uf->waiter_mask & bit) ? uf->slot_waiters[slot] : WALK_NONE;
    uf->slot_waiters[slot] = wid;
    uf->waiter_mask |= bit;
}

static bool sieve_advance_to_super_dyn(ZipperSieve *s, bool count_mode,
                                       uint64_t record_horizon, uint64_t limit,
                                       uint64_t *skipped_primes)
{
    const WideDag *dag = s->dag_view;
    while (s->udepth > 0u) {
        ZipFrame16 *uf = &s->ustack[s->udepth - 1u];
        uint32_t slot = uf->cur_slot;
        if (slot >= uf->arity) {
            --s->udepth;
            continue;
        }

        if (count_mode &&
            (s->win_start + uf->sub_start) > record_horizon &&
            (s->win_start + uf->sub_end) <= limit + 1u) {
            const WideOpens16 *op = &dag->opens16[uf->node_id];
            if (uf->waiter_mask == 0u) {
                uint64_t lo_cum = slot ? op->cum_opens[slot - 1u] : 0u;
                *skipped_primes += (op->cum_opens[uf->arity - 1u] - lo_cum);
                ++s->subtree_skips;
                --s->udepth;
                continue;
            }
            uint32_t next_act = (uint32_t)__builtin_ctz(uf->waiter_mask);
            if (next_act > slot) {
                uint64_t lo_cum = slot ? op->cum_opens[slot - 1u] : 0u;
                *skipped_primes += (op->cum_opens[next_act - 1u] - lo_cum);
                ++s->subtree_skips;
                slot = next_act;
            }
        }

        uf->cur_slot = slot + 1u;
        uint32_t bit = UINT32_C(1) << slot;
        uint32_t due = WALK_NONE;
        if (uf->waiter_mask & bit) {
            uf->waiter_mask &= ~bit;
            due = uf->slot_waiters[slot];
        }

        const WideNode16 *nd = &dag->nodes[uf->node_id];
        uint32_t child = nd->child_ref[slot];
        uint64_t slot_lo = uf->sub_start + (slot ? nd->child_end[slot - 1u] : 0u);
        uint64_t slot_hi = uf->sub_start + nd->child_end[slot];

        if (due == WALK_NONE && count_mode &&
            (s->win_start + slot_lo) > record_horizon &&
            (s->win_start + slot_hi) <= limit + 1u) {
            ++s->subtree_skips;
            *skipped_primes += wide_opens(dag, child);
            continue;
        }

        if (wide_tag(child) == WIDE_TAG_SUPER) {
            sieve_enter_super_dyn(s, wide_id(child), slot_lo, due);
            return true;
        }
        sieve_push_upper16(s, wide_id(child), slot_lo, due);
    }
    s->focus_active = false;
    return false;
}

static inline void sieve_consume_spoke_strikes(ZipperSieve *s, uint64_t strike_rel,
                                               uint32_t due)
{
    uint32_t hits = 0u;
    uint32_t wid = due;
    while (wid != WALK_NONE) {
        uint32_t nxt = s->hot[wid].next_walk;
        WalkCold *c = &s->cold[s->hot[wid].cold_id];
        if (hits > 0u || s->hot[wid].ordinary != 0u)
            ++s->wasted_hits;
        ++hits;
        ++s->deferred_strikes;

        SIEVE_HOOK_STRIKE(s, c->prime, s->win_start + strike_rel,
                          hits == 1u ? 1u : 0u, 1u);

        uint32_t hg = walk_next_hgap(s->chunks, c);
        uint64_t step = walk_scale_hgap(c, hg);
        sieve_park_walk_finger(s, wid, strike_rel + step);
        wid = nxt;
    }
}

static uint32_t choose_base_prime(uint64_t limit)
{
    const char *sub_env = getenv("ZIPPER_SUBLINEAR");
    if (sub_env && sub_env[0] == '1') {
        uint64_t cap_period = (limit >> 2) > 6u ? (limit >> 2) : 6u;
        uint64_t primorial = 6u;
        uint32_t best_p = 3u;
        for (uint32_t cand = 5u; cand <= 23u; cand += 2u) {
            bool is_p = true;
            for (uint32_t d = 3u; wheel_shift_add_mul(d, d) <= cand; d += 2u) {
                uint64_t r = 0;
                (void)divmod_u64_nomul(cand, d, &r);
                if (r == 0u) {
                    is_p = false;
                    break;
                }
            }
            if (!is_p)
                continue;
            uint64_t next_prim = wheel_shift_add_mul(primorial, cand);
            if (next_prim > cap_period && cand > 5u)
                break;
            primorial = next_prim;
            best_p = cand;
        }
        return best_p;
    }
    if (limit < UINT64_C(2500))
        return 5u;
    if (limit < UINT64_C(200000))
        return 7u;
    if (limit < UINT64_C(3000000))
        return 13u;
    if (limit < UINT64_C(120000000))
        return 17u;
    if (limit < UINT64_C(2000000000))
        return 19u;
    return 23u;
}

static uint32_t sieve_alloc_walk_fast(ZipperSieve *s, uint64_t prime,
                                      uint64_t init_ord, uint32_t ver_idx,
                                      uint64_t m_min)
{
    if (s->walk_count >= s->walk_cap) {
        uint32_t ncap = s->walk_cap ? (s->walk_cap << 1) : 128u;
        s->hot = realloc(s->hot, (size_t)ncap << 4);
        s->cold = realloc(s->cold, (size_t)ncap << 8);
        if (!s->hot || !s->cold)
            abort();
        s->walk_cap = ncap;
    }
    uint32_t id = s->walk_count++;
    s->hot[id] = (WalkHot){
        .ordinary = init_ord,
        .next_walk = WALK_NONE,
        .cold_id = id
    };
    WalkCold *c = &s->cold[id];
    walk_cold_init_fast(c, prime, ver_idx);

    if (prime == 11u) {
        (void)periodic_seek_ge(s->w7_hgaps, 48u, 210u, m_min, c);
    } else if (prime == 13u) {
        (void)periodic_seek_ge(s->w11_hgaps, 480u, 2310u, m_min, c);
    } else {
        (void)spchunk_seek_ge(s->chunks, ver_idx, m_min, c);
    }
    return id;
}

/* =========================================================================
   Slice Evaluator (Used by Both 1T Fast Path and 14-Core Worker Threads!)
   ========================================================================= */

static uint64_t evaluate_slice_zipper(const WideDag *shared_wdag,
                                      SpokeChunkBank *shared_chunks,
                                      const uint8_t *w7_hg,
                                      const uint8_t *w11_hg,
                                      uint32_t base_prime,
                                      uint32_t slice_root,
                                      uint64_t slice_start,
                                      uint64_t limit,
                                      uint64_t *out_primes,
                                      ZipperTelemetry *tel_out)
{
    uint64_t slice_ext = wide_extent(shared_wdag, slice_root);
    uint64_t slice_end_excl = slice_start + slice_ext;
    uint64_t actual_hi = (slice_end_excl - 1u) < limit ? (slice_end_excl - 1u) : limit;
    if (slice_start > actual_hi) {
        if (tel_out)
            memset(tel_out, 0, sizeof(*tel_out));
        return 0u;
    }

    uint64_t sqrt_hi = isqrt_u64_nomul(actual_hi);

    ZipperSieve s;
    memset(&s, 0, sizeof(s));
    s.dag_view = shared_wdag;
    s.chunks = shared_chunks;
    s.owns_chunks = false;
    s.w7_hgaps = (uint8_t *)(uintptr_t)w7_hg;
    s.w11_hgaps = (uint8_t *)(uintptr_t)w11_hg;
    s.base_prime = base_prime;
    s.win_start = slice_start;
    s.win_ext = slice_ext;
    s.due_here = WALK_NONE;
    s.overflow_waiters = WALK_NONE;

    zframe_ensure_capacity(&s.lframe, shared_wdag->configured_arity);

    uint32_t max_walks = 16u;
    for (uint32_t i = 0; i < shared_chunks->prime_count; ++i) {
        if (shared_chunks->primes[i] > sqrt_hi)
            break;
        ++max_walks;
    }
    uint32_t wcap = 16u;
    while (wcap < max_walks)
        wcap <<= 1;
    s.hot = malloc((size_t)wcap << 4);
    s.cold = malloc((size_t)wcap << 8);
    if (!s.hot || !s.cold)
        abort();
    s.walk_cap = wcap;

    uint32_t due = WALK_NONE;
    static const uint32_t kExtra[2] = { 11u, 13u };
    for (size_t e = 0; e < 2u; ++e) {
        uint32_t p = kExtra[e];
        if (p <= base_prime || p > sqrt_hi)
            continue;
        const uint8_t *hg = (p == 11u) ? w7_hg : w11_hg;
        uint32_t phi = (p == 11u) ? 48u : 480u;
        uint64_t per = (p == 11u) ? 210u : 2310u;

        uint64_t m_min = p;
        uint64_t sq = wheel_shift_add_mul(p, p);
        if (sq < slice_start) {
            uint64_t rem = 0;
            uint64_t quo = divmod_u64_nomul(slice_start, p, &rem);
            m_min = rem ? (quo + 1u) : quo;
            if (m_min < p)
                m_min = p;
        }
        WalkCold tmp_c;
        walk_cold_init_fast(&tmp_c, p, 0u);
        uint64_t m0 = periodic_seek_ge(hg, phi, per, m_min, &tmp_c);
        uint64_t first_abs = wheel_shift_add_mul(p, m0);
        if (first_abs <= actual_hi) {
            uint32_t id = s.walk_count++;
            s.hot[id] = (WalkHot){
                .ordinary = first_abs - slice_start,
                .next_walk = due,
                .cold_id = id
            };
            s.cold[id] = tmp_c;
            due = id;
        }
    }

    for (uint32_t i = 0; i < shared_chunks->prime_count; ++i) {
        uint64_t p = shared_chunks->primes[i];
        if (p <= base_prime)
            continue;
        if (p > sqrt_hi)
            break;

        uint64_t m_min = p;
        uint64_t sq = wheel_shift_add_mul(p, p);
        if (sq < slice_start) {
            uint64_t rem = 0;
            uint64_t quo = divmod_u64_nomul(slice_start, p, &rem);
            m_min = rem ? (quo + 1u) : quo;
            if (m_min < p)
                m_min = p;
        }
        WalkCold tmp_c;
        walk_cold_init_fast(&tmp_c, p, i);
        uint64_t m0 = spchunk_seek_ge(shared_chunks, i, m_min, &tmp_c);
        uint64_t first_abs = wheel_shift_add_mul(p, m0);
        if (first_abs <= actual_hi) {
            uint32_t id = s.walk_count++;
            s.hot[id] = (WalkHot){
                .ordinary = first_abs - slice_start,
                .next_walk = due,
                .cold_id = id
            };
            s.cold[id] = tmp_c;
            due = id;
        }
    }

    uint64_t count = 0u;
    if (slice_start == 1u) {
        static const uint32_t kSmall6[6] = { 2u, 3u, 5u, 7u, 11u, 13u };
        for (size_t i = 0; i < 6u; ++i) {
            uint64_t bp = kSmall6[i];
            if (bp > base_prime || bp > limit)
                break;
            if (out_primes)
                out_primes[count] = bp;
            ++count;
        }
        for (uint32_t i = 0; i < shared_chunks->prime_count; ++i) {
            uint64_t bp = shared_chunks->primes[i];
            if (bp > base_prime || bp > limit)
                break;
            if (out_primes)
                out_primes[count] = bp;
            ++count;
        }
    }

    sieve_mount_root(&s, slice_root, due);
    bool count_only = (out_primes == NULL);

    for (;;) {
        if (!s.lframe.active) {
            uint64_t skipped = 0u;
            if (!sieve_advance_to_super_dyn(&s, count_only, 1u, limit, &skipped))
                break;
            count += skipped;
        }

        ZipFrameDyn *lf = &s.lframe;
        uint64_t base_abs = slice_start + lf->sub_start;
        if (base_abs > limit)
            break;

        const WideSuperMeta *meta = &shared_wdag->super_meta[lf->super_id];
        bool full_in_limit = (slice_start + lf->sub_end) <= (limit + 1u);

        /* Entire Strike-Free SuperDyn O(1) short-circuit in count mode */
        if (count_only && full_in_limit && lf->root_mask == 0u) {
            count += (uint64_t)(lf->arity - lf->cur_slot);
            ++s.subtree_skips;
            lf->active = 0u;
            continue;
        }

        while (lf->cur_slot < lf->arity) {
            uint32_t cur = lf->cur_slot;
            uint32_t next_hit = zframe_next_set(lf, cur, lf->arity);

            if (next_hit > cur) {
                if (full_in_limit) {
                    if (count_only) {
                        count += (uint64_t)(next_hit - cur);
                        if (next_hit - cur > 1u)
                            ++s.subtree_skips;
                    } else {
                        uint32_t pos_slot = cur;
                        while (pos_slot < next_hit) {
                            uint32_t b = pos_slot >> 8;
                            uint32_t low_lo = pos_slot & 255u;
                            uint32_t blk_end = (b + 1u) << 8;
                            uint32_t stop_slot = next_hit < blk_end ? next_hit : blk_end;
                            uint32_t low_hi = stop_slot - (b << 8);

                            uint32_t b_start = 0u;
                            if (meta->depth >= 3u && b > 0u) {
                                uint32_t pb = b - 1u;
                                b_start = shared_wdag->super_rows32[meta->lvl_row_off[0] + (pb >> 4)].end[pb & 15u];
                            }
                            uint64_t sub_base_abs = base_abs + (uint64_t)b_start;
                            const WideSpoke256 *spk = &shared_wdag->super_spokes[meta->sub256_base + b];

                            uint32_t j = low_lo;
                            if (j == 0u) {
                                out_primes[count++] = sub_base_abs;
                                j = 1u;
                            }
                            if (j < low_hi) {
                                const uint16_t *prev_ends = &spk->spoke_end[j - 1u];
                                uint32_t n_emit = low_hi - j;
                                uint64_t *dst = &out_primes[count];
                                for (uint32_t k = 0; k < n_emit; ++k)
                                    dst[k] = sub_base_abs + (uint64_t)prev_ends[k];
                                count += n_emit;
                            }
                            pos_slot = stop_slot;
                        }
                    }
                    lf->cur_slot = next_hit;
                } else {
                    for (uint32_t s_idx = cur; s_idx < next_hit; ++s_idx) {
                        uint64_t pos = base_abs + (uint64_t)wide_super_dyn_spoke_offset(shared_wdag, meta, s_idx);
                        if (pos > limit) {
                            lf->cur_slot = lf->arity;
                            goto done_slice;
                        }
                        if (out_primes)
                            out_primes[count] = pos;
                        ++count;
                    }
                    lf->cur_slot = next_hit;
                }
            }

            if (lf->cur_slot >= lf->arity)
                break;

            uint32_t hit_slot = lf->cur_slot;
            uint64_t rel_off = (uint64_t)wide_super_dyn_spoke_offset(shared_wdag, meta, hit_slot);
            if (!full_in_limit && (base_abs + rel_off) > limit)
                goto done_slice;

            lf->cur_slot = hit_slot + 1u;
            zframe_clear_slot(lf, hit_slot);
            sieve_consume_spoke_strikes(&s, lf->sub_start + rel_off,
                                        lf->slot_waiters[hit_slot]);
        }
        lf->active = 0u;
    }

done_slice:
    if (tel_out) {
        size_t wc = s.walk_cap;
        size_t mem = wc << 8;
#if defined(__clang__) || defined(__GNUC__)
        __asm__("" : "+r"(mem));
#endif
        mem += wc << 4;
        mem += zframe_memory_bytes(&s.lframe);
        *tel_out = (ZipperTelemetry){
            .wide_cmps = s.wide_cmps,
            .simd_stages = s.simd_stages,
            .wasted_hits = s.wasted_hits,
            .lca_probes = s.lca_probes,
            .deferred_strikes = s.deferred_strikes,
            .subtree_skips = s.subtree_skips,
            .max_base_prime = base_prime,
            .super_arity = shared_wdag->configured_arity,
            .super_depth = shared_wdag->configured_depth,
            .peak_memory_bytes = mem
        };
    }

    zframe_destroy(&s.lframe);
    for (uint32_t i = 0; i < s.walk_count; ++i)
        free(s.cold[i].step_ext);
    free(s.hot);
    free(s.cold);
    return count;
}

/* =========================================================================
   Persistent POSIX Worker Thread Pool (Lock-Free Per-Slice Execution)
   ========================================================================= */

#define MAX_POOL_THREADS 16u

/* 256-byte power-of-2 worker descriptor (indexed via t << 8, 0 madd/mul!) */
typedef struct {
    const WideDag *shared_wdag;
    SpokeChunkBank *shared_chunks;
    const uint8_t *w7_hg;
    const uint8_t *w11_hg;
    uint64_t slice_start;
    uint64_t limit;
    uint64_t *out_primes;
    uint64_t out_count;
    uint32_t slice_root;
    uint32_t base_prime;
    ZipperTelemetry tel;
    uint8_t pad[88];
} WorkerTask;

_Static_assert(sizeof(WorkerTask) == 256, "WorkerTask must be 256 bytes (power of 2)");

typedef struct {
    pthread_mutex_t mtx;
    pthread_cond_t cv_start;
    pthread_cond_t cv_done;
    pthread_t tids[MAX_POOL_THREADS];
    WorkerTask tasks[MAX_POOL_THREADS];
    uint32_t hw_threads;
    uint32_t pool_size;
    uint32_t active_workers;
    uint32_t finished_workers;
    uint64_t generation;
    bool initialized;
} ZipperThreadPool;

static ZipperThreadPool g_pool = {
    .mtx = PTHREAD_MUTEX_INITIALIZER,
    .cv_start = PTHREAD_COND_INITIALIZER,
    .cv_done = PTHREAD_COND_INITIALIZER
};

static pthread_once_t g_pool_once = PTHREAD_ONCE_INIT;

typedef struct {
    uint32_t worker_idx;
    uint32_t pad;
} WorkerArg;

static void *pool_worker_main(void *varg)
{
    WorkerArg *arg = varg;
    uint32_t idx = arg->worker_idx;
    free(arg);

    uint64_t seen_gen = 0u;
    for (;;) {
        pthread_mutex_lock(&g_pool.mtx);
        while (g_pool.generation == seen_gen)
            pthread_cond_wait(&g_pool.cv_start, &g_pool.mtx);
        seen_gen = g_pool.generation;
        bool run = (idx <= g_pool.active_workers);
        pthread_mutex_unlock(&g_pool.mtx);

        if (run) {
            WorkerTask *t = &g_pool.tasks[idx];
            t->out_count = evaluate_slice_zipper(
                t->shared_wdag, t->shared_chunks, t->w7_hg, t->w11_hg,
                t->base_prime, t->slice_root, t->slice_start, t->limit,
                t->out_primes, &t->tel);

            pthread_mutex_lock(&g_pool.mtx);
            if (++g_pool.finished_workers == g_pool.active_workers)
                pthread_cond_signal(&g_pool.cv_done);
            pthread_mutex_unlock(&g_pool.mtx);
        }
    }
    return NULL;
}

static void pool_init_once(void)
{
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    uint32_t hw = (ncpu > 1) ? (uint32_t)ncpu : 1u;
    if (hw > MAX_POOL_THREADS)
        hw = MAX_POOL_THREADS;
    g_pool.hw_threads = hw;
    g_pool.pool_size = hw - 1u;
    for (uint32_t i = 1u; i <= g_pool.pool_size; ++i) {
        WorkerArg *arg = malloc(sizeof(*arg));
        if (!arg)
            abort();
        arg->worker_idx = i;
        arg->pad = 0u;
        if (pthread_create(&g_pool.tids[i], NULL, pool_worker_main, arg) != 0)
            abort();
    }
    g_pool.initialized = true;
}

static uint32_t resolve_thread_count(uint64_t limit, uint32_t requested)
{
    pthread_once(&g_pool_once, pool_init_once);
    if (requested > 0u)
        return requested > g_pool.hw_threads ? g_pool.hw_threads : requested;

    const char *env = getenv("ZIPPER_THREADS");
    if (env && *env) {
        unsigned long v = strtoul(env, NULL, 10);
        if (v >= 1ul)
            return v > g_pool.hw_threads ? g_pool.hw_threads : (uint32_t)v;
    }

    if (limit < UINT64_C(300000))
        return 1u;
    if (limit < UINT64_C(2000000))
        return g_pool.hw_threads > 8u ? 8u : g_pool.hw_threads;
    if (limit < UINT64_C(6000000))
        return g_pool.hw_threads > 10u ? 10u : g_pool.hw_threads;
    return g_pool.hw_threads;
}

static uint64_t execute_parallel_sieve(uint64_t limit, uint32_t requested_threads,
                                       uint64_t ***slabs_out, uint32_t **slab_lens_out,
                                       uint32_t *slab_count_out,
                                       ZipperTelemetry *tel_out)
{
    if (limit < 17u) {
        static const uint64_t kTiny[6] = { 2, 3, 5, 7, 11, 13 };
        uint64_t *slab = slabs_out ? malloc(8u * sizeof(uint64_t)) : NULL;
        uint64_t cnt = 0u;
        for (size_t i = 0; i < 6u; ++i) {
            if (kTiny[i] <= limit) {
                if (slab)
                    slab[cnt] = kTiny[i];
                ++cnt;
            }
        }
        if (slabs_out) {
            uint64_t **sl = malloc(sizeof(uint64_t *));
            uint32_t *ln = malloc(sizeof(uint32_t));
            sl[0] = slab;
            ln[0] = (uint32_t)cnt;
            *slabs_out = sl;
            *slab_lens_out = ln;
            *slab_count_out = 1u;
        }
        if (tel_out) {
            memset(tel_out, 0, sizeof(*tel_out));
            tel_out->max_base_prime = 2u;
            tel_out->threads_used = 1u;
            tel_out->super_arity = 16u;
            tel_out->super_depth = 1u;
        }
        return cnt;
    }

    uint32_t nthreads = resolve_thread_count(limit, requested_threads);
    uint32_t base_p = choose_base_prime(limit);
    bool forced_d = false;
    uint32_t super_d = wide_dag_choose_super_depth(limit, &forced_d);

    WideDag wdag;
    uint32_t init_ncap = (base_p >= 19u) ? 512u : 64u;
    if (!wide_dag_init(&wdag, init_ncap))
        abort();

    uint8_t *w7_hg = NULL;
    uint8_t *w11_hg = NULL;
    if (base_p < 11u)
        (void)wide_dag_build_spoke_wheel(NULL, 7u, NULL, NULL, NULL, &w7_hg);
    if (base_p < 13u)
        (void)wide_dag_build_spoke_wheel(NULL, 11u, NULL, NULL, NULL, &w11_hg);

    uint64_t raw_period = 0u, raw_phi = 0u, pal_strikes = 0u;
    uint8_t *raw_base_hg = NULL;
    (void)wide_dag_build_spoke_wheel(NULL, base_p, &raw_period, &raw_phi,
                                     &pal_strikes, &raw_base_hg);

    uint64_t rem_raw = 0;
    uint64_t total_raw_copies = divmod_u64_nomul(limit, raw_period, &rem_raw) + 1u;
    uint64_t est_total_spokes = wheel_shift_add_mul(raw_phi, total_raw_copies);

    /* Ensure parallel worker slices retain >= 8 super-nodes per worker unless
       ZIPPER_SUPER_DEPTH was explicitly forced by caller. */
    if (!forced_d && nthreads > 1u) {
        while (super_d > 2u) {
            uint64_t k_try = UINT64_C(1) << (super_d << 2);
            uint64_t min_spokes = wheel_shift_add_mul((uint64_t)nthreads << 3, k_try);
            if (min_spokes <= est_total_spokes)
                break;
            --super_d;
        }
    }

    /* Cross-period tiling: if raw_phi < K(n), tile enough copies of raw_base_hg
       so compiled super-nodes achieve full K(n) = 16^super_d width! */
    uint64_t target_k = UINT64_C(1) << (super_d << 2);
    uint64_t tile_copies = 1u;
    if (raw_phi < target_k && total_raw_copies > 1u) {
        uint64_t rem_tc = 0;
        tile_copies = divmod_u64_nomul(target_k + raw_phi - 1u, raw_phi, &rem_tc);
        if (tile_copies > total_raw_copies)
            tile_copies = total_raw_copies;
        if (nthreads > 1u) {
            uint64_t rem_lim = 0;
            uint64_t max_tile = divmod_u64_nomul(total_raw_copies, nthreads, &rem_lim);
            if (max_tile < 1u)
                max_tile = 1u;
            if (tile_copies > max_tile)
                tile_copies = max_tile;
        }
    }

    uint32_t base_root = wide_dag_compile_spokes_dyn(
        &wdag, raw_base_hg, raw_phi, tile_copies, super_d);
    uint64_t base_period = wheel_shift_add_mul(raw_period, tile_copies);
    uint64_t base_phi = wheel_shift_add_mul(raw_phi, tile_copies);

    SpokeChunkBank *chunks = spchunk_create(
        limit, (base_p == 13u) ? raw_base_hg : NULL);
    free(raw_base_hg);

    uint32_t first_striker = 17u;
    if (base_p < 13u) {
        first_striker = (base_p == 5u) ? 7u : (base_p == 7u) ? 11u : 13u;
    } else {
        for (uint32_t i = 0; i < chunks->prime_count; ++i) {
            if (chunks->primes[i] > base_p) {
                first_striker = (uint32_t)chunks->primes[i];
                break;
            }
        }
    }
    spchunk_ensure_for_limit(chunks, limit, first_striker);

    uint64_t rem_c = 0;
    uint64_t total_copies = divmod_u64_nomul(limit, base_period, &rem_c) + 1u;

    if (nthreads <= 1u) {
        uint32_t full_root = wide_dag_repeat(&wdag, base_root, total_copies);
        uint64_t *slab = NULL;
        if (slabs_out) {
            uint64_t max_primes = wheel_shift_add_mul(base_phi, total_copies) + 16u;
            slab = malloc((size_t)max_primes << 3);
            if (!slab)
                abort();
        }
        ZipperTelemetry wt;
        uint64_t cnt = evaluate_slice_zipper(&wdag, chunks, w7_hg, w11_hg,
                                             base_p, full_root, 1u, limit, slab, &wt);
        if (slabs_out) {
            uint64_t **sl = malloc(sizeof(uint64_t *));
            uint32_t *ln = malloc(sizeof(uint32_t));
            sl[0] = slab;
            ln[0] = (uint32_t)cnt;
            *slabs_out = sl;
            *slab_lens_out = ln;
            *slab_count_out = 1u;
        }
        if (tel_out) {
            wt.palindromic_strikes = pal_strikes;
            wt.wide_nodes_created = wdag.nodes_created + wdag.super_created;
            wt.threads_used = 1u;
            wt.peak_memory_bytes += wide_dag_memory_bytes(&wdag) +
                                    spchunk_memory_bytes(chunks);
            *tel_out = wt;
        }
        free(w7_hg);
        free(w11_hg);
        spchunk_destroy(chunks);
        wide_dag_destroy(&wdag);
        return cnt;
    }

    uint32_t *units = NULL;
    uint32_t u_per_period = wide_dag_extract_base_units(&wdag, &units);
    uint64_t total_units = wheel_shift_add_mul(total_copies, u_per_period);
    if (total_units < nthreads)
        nthreads = (uint32_t)total_units;

    uint64_t rem_u = 0;
    uint64_t base_u = divmod_u64_nomul(total_units, nthreads, &rem_u);

    uint32_t slice_roots[MAX_POOL_THREADS];
    uint64_t slice_starts[MAX_POOL_THREADS];
    uint64_t *slabs[MAX_POOL_THREADS] = {0};

    uint64_t cur_copy = 0u;
    uint32_t cur_off = 0u;
    uint64_t cur_pos = 1u;
    uint32_t actual_t = 0u;

    for (uint32_t t = 0; t < nthreads; ++t) {
        uint64_t take = base_u + (t < rem_u ? 1u : 0u);
        if (take == 0u || cur_pos > limit)
            break;

        uint64_t next_copy = cur_copy;
        uint32_t next_off = cur_off;
        uint64_t rem_take = take;
        if (rem_take >= u_per_period) {
            uint64_t r_step = 0;
            uint64_t q_step = divmod_u64_nomul(rem_take, u_per_period, &r_step);
            next_copy += q_step;
            rem_take = r_step;
        }
        next_off += (uint32_t)rem_take;
        if (next_off >= u_per_period) {
            next_off -= u_per_period;
            ++next_copy;
        }

        uint32_t sroot = wide_dag_build_unit_slice(
            &wdag, base_root, units, u_per_period,
            cur_copy, cur_off, next_copy, next_off);
        uint64_t sext = wide_extent(&wdag, sroot);
        uint64_t sopens = wide_opens(&wdag, sroot) + 16u;

        slice_roots[actual_t] = sroot;
        slice_starts[actual_t] = cur_pos;
        if (slabs_out) {
            slabs[actual_t] = malloc((size_t)sopens << 3);
            if (!slabs[actual_t])
                abort();
        }
        ++actual_t;

        cur_pos += sext;
        cur_copy = next_copy;
        cur_off = next_off;
    }
    free(units);

    pthread_mutex_lock(&g_pool.mtx);
    uint32_t bg = actual_t > 1u ? (actual_t - 1u) : 0u;
    for (uint32_t i = 1u; i <= bg; ++i) {
        g_pool.tasks[i] = (WorkerTask){
            .shared_wdag = &wdag,
            .shared_chunks = chunks,
            .w7_hg = w7_hg,
            .w11_hg = w11_hg,
            .slice_start = slice_starts[i],
            .limit = limit,
            .out_primes = slabs[i],
            .slice_root = slice_roots[i],
            .base_prime = base_p
        };
    }
    g_pool.active_workers = bg;
    g_pool.finished_workers = 0u;
    if (bg > 0u) {
        ++g_pool.generation;
        pthread_cond_broadcast(&g_pool.cv_start);
    }
    pthread_mutex_unlock(&g_pool.mtx);

    ZipperTelemetry t0_tel;
    uint64_t c0 = evaluate_slice_zipper(&wdag, chunks, w7_hg, w11_hg,
                                        base_p, slice_roots[0], slice_starts[0],
                                        limit, slabs[0], &t0_tel);

    if (bg > 0u) {
        pthread_mutex_lock(&g_pool.mtx);
        while (g_pool.finished_workers < bg)
            pthread_cond_wait(&g_pool.cv_done, &g_pool.mtx);
        pthread_mutex_unlock(&g_pool.mtx);
    }

    uint64_t total_primes = c0;
    if (slabs_out) {
        uint64_t **sl_arr = malloc((size_t)actual_t * sizeof(uint64_t *));
        uint32_t *ln_arr = malloc((size_t)actual_t * sizeof(uint32_t));
        if (!sl_arr || !ln_arr)
            abort();
        sl_arr[0] = slabs[0];
        ln_arr[0] = (uint32_t)c0;
        for (uint32_t i = 1u; i <= bg; ++i) {
            sl_arr[i] = slabs[i];
            ln_arr[i] = (uint32_t)g_pool.tasks[i].out_count;
            total_primes += g_pool.tasks[i].out_count;
        }
        *slabs_out = sl_arr;
        *slab_lens_out = ln_arr;
        *slab_count_out = actual_t;
    } else {
        for (uint32_t i = 1u; i <= bg; ++i)
            total_primes += g_pool.tasks[i].out_count;
    }

    if (tel_out) {
        ZipperTelemetry agg = t0_tel;
        for (uint32_t i = 1u; i <= bg; ++i) {
            const ZipperTelemetry *ti = &g_pool.tasks[i].tel;
            agg.wide_cmps += ti->wide_cmps;
            agg.simd_stages += ti->simd_stages;
            agg.wasted_hits += ti->wasted_hits;
            agg.lca_probes += ti->lca_probes;
            agg.deferred_strikes += ti->deferred_strikes;
            agg.subtree_skips += ti->subtree_skips;
            agg.peak_memory_bytes += ti->peak_memory_bytes;
        }
        agg.palindromic_strikes = pal_strikes;
        agg.wide_nodes_created = wdag.nodes_created + wdag.super_created;
        agg.threads_used = actual_t;
        agg.peak_memory_bytes += wide_dag_memory_bytes(&wdag) +
                                 spchunk_memory_bytes(chunks);
        *tel_out = agg;
    }

    free(w7_hg);
    free(w11_hg);
    spchunk_destroy(chunks);
    wide_dag_destroy(&wdag);
    return total_primes;
}

uint64_t zipper_sieve_count_parallel(uint64_t limit, uint32_t threads,
                                     ZipperTelemetry *tel_out)
{
    if (limit < 2u) {
        if (tel_out)
            memset(tel_out, 0, sizeof(*tel_out));
        return 0u;
    }
    return execute_parallel_sieve(limit, threads, NULL, NULL, NULL, tel_out);
}

uint64_t zipper_sieve_count(uint64_t limit, ZipperTelemetry *tel_out)
{
    return zipper_sieve_count_parallel(limit, 0u, tel_out);
}

/* =========================================================================
   Streaming ZipperSieve (Supports Unbounded Step-by-1 & Dynamic K(n)!)
   ========================================================================= */

static void streaming_record_dormant(ZipperSieve *s, uint64_t p)
{
    if (s->max_limit_hint > 0u && p > s->sqrt_limit_hint)
        return;
    uint64_t sq = wheel_shift_add_mul(p, p);
    if (s->max_limit_hint > 0u && sq > s->max_limit_hint)
        return;

    uint64_t win_end = s->win_start + s->win_ext;
    if (s->focus_active && sq < win_end) {
        uint32_t v_idx = 0u;
        if (p >= 17u) {
            spchunk_ensure_for_limit(s->chunks, win_end, 17u);
            while (v_idx < s->chunks->prime_count &&
                   s->chunks->primes[v_idx] < p)
                ++v_idx;
        }
        uint32_t nw = sieve_alloc_walk_fast(s, p, 0u, v_idx, p);
        sieve_park_walk_finger(s, nw, sq - s->win_start);
        return;
    }

    if (s->dormant_count >= s->dormant_cap) {
        uint32_t ncap = s->dormant_cap ? (s->dormant_cap << 1) : 256u;
        s->dormant = realloc(s->dormant, (size_t)ncap << 4);
        if (!s->dormant)
            abort();
        s->dormant_cap = ncap;
    }
    s->dormant[s->dormant_count++] = (DormantPrime){ .prime = p, .square = sq };
}

static void streaming_open_next_window(ZipperSieve *s, uint64_t caller_limit)
{
    s->win_start += s->win_ext;
    uint64_t target = s->max_limit_hint > caller_limit ? s->max_limit_hint : caller_limit;

    uint32_t promote_to = 0u;
    uint64_t copies = 1u;

    if (s->epoch_stage == 0u) {
        copies = 1u;
        s->epoch_stage = 1u;
    } else if (s->epoch_stage == 1u) {
        copies = 10u;
        s->epoch_stage = 2u;
    } else if (s->epoch_stage == 2u) {
        promote_to = 11u;
        copies = 12u;
        s->epoch_stage = 3u;
    } else if (s->epoch_stage == 3u) {
        promote_to = 13u;
        copies = 16u;
        s->epoch_stage = 4u;
    } else if (s->epoch_stage == 4u) {
        promote_to = 17u;
        if (target == 0u || target >= UINT64_C(20000000)) {
            copies = 18u;
            s->epoch_stage = 5u;
        } else {
            s->epoch_stage = 6u;
            copies = 1u;
            uint64_t span = UINT64_C(510510);
            uint64_t need = (target >= s->win_start) ? ((target - s->win_start) + 1u) : 1u;
            while (span < need && copies < 32u) {
                ++copies;
                span += UINT64_C(510510);
            }
        }
    } else if (s->epoch_stage == 5u) {
        promote_to = 19u;
        s->epoch_stage = 6u;
        copies = 4u;
    } else {
        copies = 4u;
    }

    if (promote_to != 0u) {
        uint32_t kept = WALK_NONE;
        uint32_t wid = s->overflow_waiters;
        while (wid != WALK_NONE) {
            uint32_t nxt = s->hot[wid].next_walk;
            if (s->cold[wid].prime != promote_to) {
                s->hot[wid].next_walk = kept;
                kept = wid;
            }
            wid = nxt;
        }
        s->overflow_waiters = kept;

        uint64_t horizon = target > (s->win_start << 1) ? target : (s->win_start << 4);
        uint32_t dyn_d = wide_dag_choose_super_depth(horizon, NULL);
        s->wdag.configured_depth = dyn_d;
        s->wdag.configured_arity = UINT32_C(1) << (dyn_d << 2);

        uint64_t pal_st = 0u;
        s->wide_base_ref = wide_dag_build_spoke_wheel(
            &s->wdag, promote_to, &s->base_period, &s->base_phi, &pal_st, NULL);
        s->palindromic_strikes += pal_st;
        s->base_prime = promote_to;
        SIEVE_HOOK_COMPLETE(s, promote_to, s->wide_base_ref, s->base_period);
    }

    uint32_t win_root = wide_dag_repeat(&s->wdag, s->wide_base_ref, copies);
    uint64_t win_ext = wide_extent(&s->wdag, win_root);
    uint64_t win_end = s->win_start + win_ext;
    s->win_ext = win_ext;

    uint32_t due = WALK_NONE;
    uint32_t next_over = WALK_NONE;
    uint32_t wid = s->overflow_waiters;
    while (wid != WALK_NONE) {
        uint32_t nxt = s->hot[wid].next_walk;
        if (s->hot[wid].ordinary < win_ext) {
            s->hot[wid].next_walk = due;
            due = wid;
        } else {
            s->hot[wid].ordinary -= win_ext;
            s->hot[wid].next_walk = next_over;
            next_over = wid;
        }
        wid = nxt;
    }
    s->overflow_waiters = next_over;

    while (s->dormant_head < s->dormant_count &&
           s->dormant[s->dormant_head].square < win_end) {
        DormantPrime dp = s->dormant[s->dormant_head++];
        uint64_t init_ord = dp.square - s->win_start;
        uint32_t v_idx = 0u;
        if (dp.prime >= 17u) {
            spchunk_ensure_for_limit(s->chunks, win_end, 17u);
            while (v_idx < s->chunks->prime_count &&
                   s->chunks->primes[v_idx] < dp.prime)
                ++v_idx;
        }
        uint32_t nw = sieve_alloc_walk_fast(s, dp.prime, init_ord, v_idx, dp.prime);
        s->hot[nw].next_walk = due;
        due = nw;
    }

    sieve_mount_root(s, win_root, due);
}

ZipperSieve *zipper_sieve_open(uint64_t max_limit_hint, const SieveHooks *hooks)
{
    ZipperSieve *s = calloc(1, sizeof(*s));
    if (!s)
        return NULL;
    if (!wide_dag_init(&s->wdag, 64u)) {
        free(s);
        return NULL;
    }
    s->dag_view = &s->wdag;
    SIEVE_BIND_HOOKS(s, hooks);

    uint32_t init_d = max_limit_hint
                          ? wide_dag_choose_super_depth(max_limit_hint, NULL)
                          : 1u;
    s->wdag.configured_depth = init_d;
    s->wdag.configured_arity = UINT32_C(1) << (init_d << 2);
    zframe_ensure_capacity(&s->lframe, s->wdag.configured_arity);

    uint64_t pal_st = 0u;
    s->wide_base_ref = wide_dag_build_spoke_wheel(
        &s->wdag, 7u, &s->base_period, &s->base_phi, &pal_st, &s->w7_hgaps);
    s->palindromic_strikes = pal_st;

    (void)wide_dag_build_spoke_wheel(NULL, 11u, NULL, NULL, NULL, &s->w11_hgaps);

    s->chunks = spchunk_create(max_limit_hint, NULL);
    s->owns_chunks = true;

    s->base_prime = 7u;
    s->epoch_stage = 0u;
    s->small_idx = 0u;
    s->due_here = WALK_NONE;
    s->overflow_waiters = WALK_NONE;
    s->win_start = 1u;
    s->win_ext = 0u;
    s->max_limit_hint = max_limit_hint;
    s->sqrt_limit_hint = max_limit_hint ? isqrt_u64_nomul(max_limit_hint) : 0u;
    return s;
}

int zipper_sieve_next(ZipperSieve *s, uint64_t limit, uint64_t *prime_out)
{
    static const uint64_t kSmall[4] = { 2u, 3u, 5u, 7u };
    while (s->small_idx < 4u) {
        uint64_t p = kSmall[s->small_idx];
        if (p > limit)
            return 0;
        ++s->small_idx;
        *prime_out = p;
        SIEVE_HOOK_DISCOVER(s, p, ((SieveHookView){ p, 210u, s->wide_base_ref, 0u }));
        return 1;
    }

    const WideDag *dag = s->dag_view;
    for (;;) {
        if (!s->focus_active) {
            if (s->win_start + s->win_ext > limit)
                return 0;
            streaming_open_next_window(s, limit);
        }

        if (!s->lframe.active) {
            uint64_t dummy = 0u;
            if (!sieve_advance_to_super_dyn(s, false, UINT64_MAX, limit, &dummy))
                continue;
        }

        ZipFrameDyn *lf = &s->lframe;
        if (lf->cur_slot >= lf->arity) {
            lf->active = 0u;
            continue;
        }

        const WideSuperMeta *meta = &dag->super_meta[lf->super_id];
        uint32_t slot = lf->cur_slot;
        uint64_t rel_off = (uint64_t)wide_super_dyn_spoke_offset(dag, meta, slot);
        uint64_t strike_rel = lf->sub_start + rel_off;
        uint64_t pos = s->win_start + strike_rel;
        if (pos > limit)
            return 0;

        lf->cur_slot = slot + 1u;
        uint32_t w0 = slot >> 6;
        uint64_t bit0 = UINT64_C(1) << (slot & 63u);

        if ((lf->l0_mask[w0] & bit0) == 0u) {
            streaming_record_dormant(s, pos);
            SIEVE_HOOK_DISCOVER(s, pos,
                                ((SieveHookView){ pos, s->win_start + s->win_ext,
                                                  lf->super_id, s->udepth }));
            *prime_out = pos;
            return 1;
        }

        zframe_clear_slot(lf, slot);
        sieve_consume_spoke_strikes(s, strike_rel, lf->slot_waiters[slot]);
    }
}

void zipper_sieve_telemetry(const ZipperSieve *s, ZipperTelemetry *out)
{
    size_t mem = sizeof(*s) + wide_dag_memory_bytes(&s->wdag) +
                 zframe_memory_bytes(&s->lframe);
    if (s->owns_chunks)
        mem += spchunk_memory_bytes(s->chunks);
    size_t wc = s->walk_cap;
    mem += wc << 8;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += wc << 4;
    mem += (size_t)s->dormant_cap << 4;

    *out = (ZipperTelemetry){
        .wide_cmps = s->wide_cmps,
        .simd_stages = s->simd_stages,
        .wasted_hits = s->wasted_hits,
        .lca_probes = s->lca_probes,
        .deferred_strikes = s->deferred_strikes,
        .subtree_skips = s->subtree_skips,
        .palindromic_strikes = s->palindromic_strikes,
        .dag_nodes_created = 0u,
        .wide_nodes_created = s->wdag.nodes_created + s->wdag.super_created,
        .max_base_prime = s->base_prime,
        .threads_used = 1u,
        .super_arity = s->wdag.configured_arity,
        .super_depth = s->wdag.configured_depth,
        .peak_memory_bytes = mem
    };
}

void zipper_sieve_close(ZipperSieve *s)
{
    if (!s)
        return;
    zframe_destroy(&s->lframe);
    for (uint32_t i = 0; i < s->walk_count; ++i)
        free(s->cold[i].step_ext);
    free(s->hot);
    free(s->cold);
    free(s->dormant);
    free(s->w7_hgaps);
    free(s->w11_hgaps);
    free(s->base_hgaps);
    if (s->owns_chunks)
        spchunk_destroy(s->chunks);
    wide_dag_destroy(&s->wdag);
    free(s);
}

/* =========================================================================
   Public sieve.h Iterator Wrapper (3-Instruction Slab Streaming!)
   ========================================================================= */

struct sieve {
    const uint64_t *cur_ptr;
    const uint64_t *cur_end;
    uint64_t **slabs;
    uint32_t *slab_lens;
    uint32_t slab_idx;
    uint32_t slab_count;
};

sieve_status sieve_create(uint64_t limit, sieve **out)
{
    if (!out)
        return SIEVE_NOMEM;
    sieve *it = calloc(1, sizeof(*it));
    if (!it)
        return SIEVE_NOMEM;

    if (limit >= 2u) {
        (void)execute_parallel_sieve(limit, 0u, &it->slabs, &it->slab_lens,
                                     &it->slab_count, NULL);
        for (uint32_t i = 0; i < it->slab_count; ++i) {
            if (it->slab_lens[i] > 0u) {
                it->slab_idx = i + 1u;
                it->cur_ptr = it->slabs[i];
                it->cur_end = it->slabs[i] + it->slab_lens[i];
                break;
            }
        }
    }
    *out = it;
    return SIEVE_OK;
}

static sieve_status sieve_next_advance_slab(sieve *it, uint64_t *prime)
{
    while (it->slab_idx < it->slab_count) {
        uint32_t i = it->slab_idx++;
        uint32_t len = it->slab_lens[i];
        if (len > 0u) {
            const uint64_t *p = it->slabs[i];
            *prime = p[0];
            it->cur_ptr = p + 1;
            it->cur_end = p + len;
            return SIEVE_OK;
        }
    }
    return SIEVE_END;
}

sieve_status sieve_next(sieve *it, uint64_t *prime)
{
    if (__builtin_expect(it->cur_ptr < it->cur_end, 1)) {
        *prime = *it->cur_ptr++;
        return SIEVE_OK;
    }
    return sieve_next_advance_slab(it, prime);
}

void sieve_destroy(sieve *it)
{
    if (!it)
        return;
    for (uint32_t i = 0; i < it->slab_count; ++i)
        free(it->slabs[i]);
    free(it->slabs);
    free(it->slab_lens);
    free(it);
}

/* =========================================================================
   Canonical Binary Lazy Wheel Builder & Palindromic Binary Wheel (Oracle Suite)
   ========================================================================= */

static inline uint64_t bin_scale_even_delta(WalkColdBin *c, uint64_t delta)
{
    uint64_t odd_extra = (delta & UINT64_C(1)) ? c->prime : 0u;
    uint64_t k = delta >> 1;
    if (k < 19u)
        return c->step_inline[k] + odd_extra;

    if (k >= c->step_ext_cap) {
        uint32_t old_cap = c->step_ext_cap;
        uint32_t new_cap = old_cap ? old_cap : 32u;
        while (new_cap <= k)
            new_cap <<= 1;
        uint64_t *ext = realloc(c->step_ext, (size_t)new_cap << 3);
        if (!ext)
            abort();
        uint32_t start = old_cap;
        if (start == 0u) {
            for (uint32_t i = 0; i < 19u; ++i)
                ext[i] = c->step_inline[i];
            start = 19u;
        }
        uint64_t acc = ext[start - 1u];
        uint64_t step2 = c->two_prime;
        for (uint32_t i = start; i < new_cap; ++i) {
#if defined(__clang__) || defined(__GNUC__)
            __asm__("" : "+r"(acc), "+r"(step2));
#endif
            acc += step2;
            ext[i] = acc;
        }
        c->step_ext = ext;
        c->step_ext_cap = new_cap;
    }
    return c->step_ext[k] + odd_extra;
}

static void bin_cold_init(WalkColdBin *c, uint64_t prime, uint32_t ver_idx)
{
    memset(c, 0, sizeof(*c));
    c->prime = prime;
    c->two_prime = prime + prime;
    c->ver_idx = ver_idx;
    uint64_t acc = 0;
    uint64_t step2 = c->two_prime;
    for (uint32_t k = 1u; k < 19u; ++k) {
#if defined(__clang__) || defined(__GNUC__)
        __asm__("" : "+r"(acc), "+r"(step2));
#endif
        acc += step2;
        c->step_inline[k] = acc;
    }
}

static void mzip_seek_open(const WheelDag *dag, uint32_t root_ref,
                           uint64_t target_offset, WalkColdBin *c)
{
    uint32_t cur = root_ref;
    uint64_t rem = target_offset;
    uint32_t d = 0;
    while (wheel_kind(dag, cur) == WHEEL_CONCAT) {
        uint32_t l = wheel_left(dag, cur);
        uint32_t r = wheel_right(dag, cur);
        uint64_t lext = wheel_extent(dag, l);
        if (rem < lext) {
            c->mstack[d++] = (MZipFrame){ .right_ref = r, .pad = 0 };
            cur = l;
        } else {
            rem -= lext;
            cur = r;
        }
    }
    c->mdepth = d;
}

static uint32_t dag_strike_walk(WheelDag *dag, uint32_t ref, uint64_t *ord,
                                uint64_t (*next_ord_cb)(void *ctx), void *ctx)
{
    uint64_t ext = wheel_extent(dag, ref);
    if (*ord >= ext) {
        *ord -= ext;
        return ref;
    }
    if (wheel_kind(dag, ref) != WHEEL_CONCAT) {
        *ord = next_ord_cb(ctx);
        return wheel_dag_gap(dag, 1);
    }
    uint32_t l = wheel_left(dag, ref);
    uint32_t r = wheel_right(dag, ref);
    uint32_t l_new = dag_strike_walk(dag, l, ord, next_ord_cb, ctx);
    uint32_t r_new = dag_strike_walk(dag, r, ord, next_ord_cb, ctx);
    if (l_new == l && r_new == r)
        return ref;
    return wheel_dag_concat(dag, l_new, r_new);
}

typedef struct {
    const WheelDag *dag;
    uint32_t periodic_ref;
    WalkColdBin cold;
    uint64_t strikes;
} PeriodicStepCtx;

static uint64_t periodic_next_delta(const WheelDag *dag, uint32_t periodic_ref,
                                    WalkColdBin *c, bool wrap_allowed)
{
    uint64_t skipped = 0;
    for (;;) {
        uint32_t cur = REF_NONE;
        if (c->mdepth > 0) {
            cur = c->mstack[--c->mdepth].right_ref;
        } else {
            if (!wrap_allowed)
                return 0;
            cur = periodic_ref;
        }

        if (wheel_kind(dag, cur) == WHEEL_GAP) {
            skipped += wheel_extent(dag, cur);
            continue;
        }
        while (wheel_kind(dag, cur) == WHEEL_CONCAT) {
            uint32_t l = wheel_left(dag, cur);
            uint32_t r = wheel_right(dag, cur);
            if (wheel_kind(dag, l) == WHEEL_GAP) {
                skipped += wheel_extent(dag, l);
                cur = r;
            } else {
                c->mstack[c->mdepth++] = (MZipFrame){ .right_ref = r, .pad = 0 };
                cur = l;
            }
        }
        if (wheel_kind(dag, cur) == WHEEL_OPEN)
            return skipped + 1u;
        skipped += wheel_extent(dag, cur);
    }
}

static uint64_t half_wheel_step_cb(void *vctx)
{
    PeriodicStepCtx *ctx = vctx;
    ++ctx->strikes;
    uint64_t delta = periodic_next_delta(ctx->dag, ctx->periodic_ref, &ctx->cold, false);
    if (delta == 0)
        return WHEEL_SPAN_INF;
    return bin_scale_even_delta(&ctx->cold, delta) - 1u;
}

static void palindromic_advance_wheel(WheelDag *dag, uint32_t w_prev, uint32_t h_prev,
                                      uint32_t q, uint32_t *w_out, uint32_t *h_out,
                                      uint64_t *strikes_accum)
{
    uint64_t m = (uint64_t)(q - 1u) >> 1;
    uint32_t rep = wheel_dag_repeat(dag, w_prev, m);
    uint32_t raw_half = wheel_dag_concat(dag, rep, h_prev);

    PeriodicStepCtx ctx;
    ctx.dag = dag;
    ctx.periodic_ref = h_prev;
    ctx.strikes = 0;
    bin_cold_init(&ctx.cold, q, 0);
    mzip_seek_open(dag, h_prev, 1u, &ctx.cold);
    uint64_t ord = q;
    uint32_t h_q = dag_strike_walk(dag, raw_half, &ord, half_wheel_step_cb, &ctx);
    free(ctx.cold.step_ext);

    if (strikes_accum)
        *strikes_accum += ctx.strikes;
    *h_out = h_q;
    *w_out = wheel_dag_close_palindrome(dag, h_q);
    dag->frozen_id = dag->node_count;
}

uint32_t zipper_build_palindromic_wheel(WheelDag *dag, uint32_t max_prime,
                                        uint64_t *strikes_out)
{
    if (strikes_out)
        *strikes_out = 0;
    if (max_prime <= 2u)
        return dag->ref_seed;

    uint32_t h_cur = wheel_dag_concat(dag, dag->ref_seed, wheel_dag_gap(dag, 1));
    if (strikes_out)
        *strikes_out += 1u;
    uint32_t w_cur = wheel_dag_close_palindrome(dag, h_cur);
    if (max_prime == 3u)
        return w_cur;

    for (;;) {
        WalkColdBin tmp;
        bin_cold_init(&tmp, 3, 0);
        mzip_seek_open(dag, w_cur, 1u, &tmp);
        uint64_t delta = periodic_next_delta(dag, w_cur, &tmp, true);
        free(tmp.step_ext);
        uint32_t q = (uint32_t)(1u + delta);
        if (q > max_prime)
            break;
        uint32_t w_next = REF_NONE, h_next = REF_NONE;
        palindromic_advance_wheel(dag, w_cur, h_cur, q, &w_next, &h_next, strikes_out);
        w_cur = w_next;
        h_cur = h_next;
        if (q == max_prime)
            break;
    }
    return w_cur;
}

static uint32_t wb_get_stage_wheel(ZipperWheelBuilder *wb, uint32_t prime)
{
    for (uint32_t i = 0; i < wb->stage_count; ++i) {
        if (wb->stage_primes[i] == prime)
            return wb->stage_wheels[i];
    }
    ZipperWheelBuilder sub;
    if (!zipper_wheel_builder_init(&sub, wb->dag, prime, NULL))
        abort();
    uint32_t ref = zipper_wheel_finish_period(&sub);
    zipper_wheel_builder_destroy(&sub);

    if (wb->stage_count < 64u) {
        wb->stage_primes[wb->stage_count] = prime;
        wb->stage_wheels[wb->stage_count] = ref;
        ++wb->stage_count;
    }
    return ref;
}

static void wb_descend_to_leaf(ZipperWheelBuilder *wb)
{
    WheelDag *dag = wb->dag;
    while (wheel_kind(dag, wb->focus_ref) == WHEEL_CONCAT) {
        uint32_t l = wheel_left(dag, wb->focus_ref);
        uint32_t r = wheel_right(dag, wb->focus_ref);
        uint64_t lext = wheel_extent(dag, l);
        uint64_t rext = wheel_extent(dag, r);

        uint32_t l_due = WALK_NONE;
        uint32_t r_due = WALK_NONE;
        uint32_t wid = wb->due_here;
        while (wid != WALK_NONE) {
            uint32_t nxt = wb->hot[wid].next_walk;
            if (wb->hot[wid].ordinary < lext) {
                wb->hot[wid].next_walk = l_due;
                l_due = wid;
            } else {
                wb->hot[wid].ordinary -= lext;
                wb->hot[wid].next_walk = r_due;
                r_due = wid;
            }
            wid = nxt;
        }
        wb->stack[wb->depth++] = (ZipFrame){
            .right_extent = rext,
            .start_pos = wb->cursor_pos,
            .built_left = REF_NONE,
            .right_ref = r,
            .right_waiters = r_due,
            .in_right = 0
        };
        wb->focus_ref = l;
        wb->due_here = l_due;
    }
    wb->focus_consumed = 0;
}

static void wb_finish_leaf(ZipperWheelBuilder *wb, uint32_t built_leaf)
{
    WheelDag *dag = wb->dag;
    uint32_t built = built_leaf;
    while (wb->depth > 0) {
        ZipFrame *f = &wb->stack[wb->depth - 1u];
        if (f->in_right == 0) {
            f->built_left = built;
            f->in_right = 1u;
            wb->focus_ref = f->right_ref;
            wb->due_here = f->right_waiters;
            f->right_waiters = WALK_NONE;
            wb_descend_to_leaf(wb);
            return;
        }
        built = wheel_dag_concat(dag, f->built_left, built);
        --wb->depth;
    }
    wb->focus_ref = REF_NONE;
    wb->due_here = WALK_NONE;
    wb->focus_consumed = 0;
    if (wb->completed_wheel_ref == REF_NONE && wb->cursor_pos == wb->period_extent) {
        wb->completed_wheel_ref = built;
        if (wb->stage_count < 64u) {
            bool found = false;
            for (uint32_t i = 0; i < wb->stage_count; ++i)
                if (wb->stage_primes[i] == wb->active_prime)
                    found = true;
            if (!found) {
                wb->stage_primes[wb->stage_count] = wb->active_prime;
                wb->stage_wheels[wb->stage_count] = built;
                ++wb->stage_count;
            }
        }
        SIEVE_HOOK_COMPLETE(wb, wb->active_prime, built, wb->period_extent);
    }
    wb->current_period_root = built;
}

#ifdef SIEVE_ENABLE_HOOKS
static uint64_t wb_trailing_spine_gap(const ZipperWheelBuilder *wb)
{
    if (!wb->dag->coalesce_seams)
        return 0;
    uint64_t g = 0;
    for (uint32_t d = wb->depth; d > 0; --d) {
        const ZipFrame *f = &wb->stack[d - 1u];
        if (f->in_right && f->built_left != REF_NONE) {
            uint64_t lg = wheel_last_gap(wb->dag, f->built_left);
            g += lg;
            if (wheel_kind(wb->dag, f->built_left) != WHEEL_GAP)
                break;
        }
    }
    return g;
}
#endif

static void wb_park_walk_lca(ZipperWheelBuilder *wb, uint32_t wid, uint64_t ord)
{
    uint32_t d = wb->depth;
    while (d > 0) {
        --d;
        ZipFrame *f = &wb->stack[d];
        if (f->in_right == 0) {
            if (ord < f->right_extent) {
                wb->hot[wid].ordinary = ord;
                wb->hot[wid].next_walk = f->right_waiters;
                f->right_waiters = wid;
                return;
            }
            ord -= f->right_extent;
        }
    }
}

static void wb_advance_walk(ZipperWheelBuilder *wb, uint32_t wid)
{
    WalkColdBin *c = &wb->cold[wb->hot[wid].cold_id];
    uint32_t src_wheel = c->ver_idx;
    uint64_t delta = periodic_next_delta(wb->dag, src_wheel, c, true);
    uint64_t step = bin_scale_even_delta(c, delta);
    wb_park_walk_lca(wb, wid, step - 1u);
}

static void wb_wrap_prime_stage(ZipperWheelBuilder *wb, uint32_t p)
{
    WheelDag *dag = wb->dag;
    uint32_t prev_p = wb->active_prime;
    uint32_t w_prev = wb_get_stage_wheel(wb, prev_p);
    uint32_t repeat_root = wheel_dag_repeat(dag, w_prev, p);

    SIEVE_HOOK_WRAP(wb, p, w_prev, repeat_root,
                    ((SieveHookView){ p, wheel_extent(dag, repeat_root), repeat_root, wb->depth }));

    wb->active_prime = p;
    wb->period_extent = wheel_extent(dag, repeat_root);
    wb->completed_wheel_ref = REF_NONE;
    wb->current_period_root = repeat_root;

    wb->depth = 0;
    wb->due_here = WALK_NONE;
    uint32_t cur = repeat_root;
    uint64_t rem = p;
    uint64_t base_pos = 0;
    while (wheel_kind(dag, cur) == WHEEL_CONCAT) {
        uint32_t l = wheel_left(dag, cur);
        uint32_t r = wheel_right(dag, cur);
        uint64_t lext = wheel_extent(dag, l);
        uint64_t rext = wheel_extent(dag, r);
        if (rem < lext) {
            wb->stack[wb->depth++] = (ZipFrame){
                .right_extent = rext,
                .start_pos = base_pos,
                .built_left = REF_NONE,
                .right_ref = r,
                .right_waiters = WALK_NONE,
                .in_right = 0
            };
            cur = l;
        } else {
            wb->stack[wb->depth++] = (ZipFrame){
                .right_extent = rext,
                .start_pos = base_pos,
                .built_left = l,
                .right_ref = r,
                .right_waiters = WALK_NONE,
                .in_right = 1u
            };
            rem -= lext;
            base_pos += lext;
            cur = r;
        }
    }

    if (wb->walk_count >= wb->walk_cap) {
        uint32_t ncap = wb->walk_cap ? (wb->walk_cap << 1) : 16u;
        wb->hot = realloc(wb->hot, (size_t)ncap << 4);
        wb->cold = realloc(wb->cold, (size_t)ncap << 9);
        if (!wb->hot || !wb->cold)
            abort();
        wb->walk_cap = ncap;
    }
    uint32_t wid = wb->walk_count++;
    uint32_t mult_src = (wb->bug_wrong_source_wheel && p >= 7u) ? dag->ref_seed : w_prev;
    bin_cold_init(&wb->cold[wid], p, mult_src);
    if (mult_src == dag->ref_seed)
        mzip_seek_open(dag, mult_src, 1u, &wb->cold[wid]);
    else
        mzip_seek_open(dag, mult_src, p, &wb->cold[wid]);

    uint64_t first_ord = wheel_shift_add_mul(p, p - 1u) - (wb->bug_off_by_one_wrap ? 2u : 1u);
    wb->hot[wid] = (WalkHot){ .ordinary = first_ord, .next_walk = WALK_NONE, .cold_id = wid };
    wb_park_walk_lca(wb, wid, first_ord);

    wb->cursor_pos = (uint64_t)p + 1u;
    wb_finish_leaf(wb, wheel_dag_gap(dag, 1));
}

bool zipper_wheel_builder_init(ZipperWheelBuilder *wb, WheelDag *shared_dag,
                               uint32_t max_stage_prime, const SieveHooks *hooks)
{
    memset(wb, 0, sizeof(*wb));
    if (shared_dag) {
        wb->dag = shared_dag;
        wb->owns_dag = false;
    } else {
        wb->dag = calloc(1, sizeof(WheelDag));
        if (!wb->dag || !wheel_dag_init(wb->dag, 16384u)) {
            free(wb->dag);
            return false;
        }
        wb->owns_dag = true;
    }
    SIEVE_BIND_HOOKS(wb, hooks);
    wb->max_stage_prime = max_stage_prime < 2u ? 2u : max_stage_prime;
    wb->active_prime = 2u;
    wb->period_extent = 2u;
    wb->current_period_root = wb->dag->ref_seed;
    wb->completed_wheel_ref = wb->dag->ref_seed;
    wb->stage_primes[0] = 2u;
    wb->stage_wheels[0] = wb->dag->ref_seed;
    wb->stage_count = 1u;

    wb->focus_ref = wb->dag->ref_seed;
    wb->due_here = WALK_NONE;
    wb_descend_to_leaf(wb);
    return true;
}

bool zipper_wheel_step_to(ZipperWheelBuilder *wb, uint64_t inclusive_pos)
{
    WheelDag *dag = wb->dag;
    while (wb->cursor_pos <= inclusive_pos) {
        if (wb->focus_ref == REF_NONE) {
            uint32_t w_base = wb->current_period_root != REF_NONE
                                  ? wb->current_period_root
                                  : wb_get_stage_wheel(wb, wb->active_prime);
            wb->depth = 1u;
            wb->stack[0] = (ZipFrame){
                .right_extent = wheel_extent(dag, w_base),
                .start_pos = 0,
                .built_left = wb->current_period_root,
                .right_ref = w_base,
                .right_waiters = WALK_NONE,
                .in_right = 1u
            };
            wb->focus_ref = w_base;
            wb->due_here = WALK_NONE;
            wb_descend_to_leaf(wb);
        }

        if (wheel_kind(dag, wb->focus_ref) == WHEEL_GAP) {
            uint64_t w = wheel_extent(dag, wb->focus_ref);
            uint64_t rem = w - wb->focus_consumed;
            uint64_t want = (inclusive_pos + 1u) - wb->cursor_pos;
            uint64_t step = rem < want ? rem : want;

            if (wb->due_here != WALK_NONE) {
                uint64_t min_ord = wb->hot[wb->due_here].ordinary;
                if (min_ord == 0) {
                    uint32_t wid = wb->due_here;
                    wb->due_here = wb->hot[wid].next_walk;
                    ++wb->wasted_hits;
#ifdef SIEVE_ENABLE_HOOKS
                    WalkColdBin *c = &wb->cold[wb->hot[wid].cold_id];
                    SIEVE_HOOK_STRIKE(wb, c->prime, wb->cursor_pos, 0u, w);
#endif
                    wb_advance_walk(wb, wid);
                    step = 1u;
                } else if (min_ord < step) {
                    step = min_ord;
                }
            }

            uint32_t wid = wb->due_here;
            while (wid != WALK_NONE) {
                wb->hot[wid].ordinary -= step;
                wid = wb->hot[wid].next_walk;
            }
            wb->focus_consumed += step;
            wb->cursor_pos += step;
            if (wb->focus_consumed == w)
                wb_finish_leaf(wb, wb->focus_ref);
            continue;
        }

        if (wb->due_here != WALK_NONE) {
            uint32_t wid = wb->due_here;
            wb->due_here = wb->hot[wid].next_walk;
            ++wb->deferred_strikes;
#ifdef SIEVE_ENABLE_HOOKS
            WalkColdBin *c = &wb->cold[wb->hot[wid].cold_id];
            uint64_t coal_hint = wb_trailing_spine_gap(wb) + 1u;
            SIEVE_HOOK_STRIKE(wb, wb->cold[wb->hot[wid].cold_id].prime, wb->cursor_pos, 1u, coal_hint);
            (void)c;
#endif
            wb_advance_walk(wb, wid);

            while (wb->due_here != WALK_NONE) {
                uint32_t dup = wb->due_here;
                wb->due_here = wb->hot[dup].next_walk;
                ++wb->wasted_hits;
                wb_advance_walk(wb, dup);
            }
            ++wb->cursor_pos;
            wb_finish_leaf(wb, wheel_dag_gap(dag, 1));
            continue;
        }

        uint64_t pos = wb->cursor_pos;
        if (pos >= 2u && pos <= wb->max_stage_prime) {
            SIEVE_HOOK_DISCOVER(wb, pos,
                                ((SieveHookView){ pos, wb->period_extent,
                                                  wb->current_period_root, wb->depth }));
            wb_wrap_prime_stage(wb, (uint32_t)pos);
            continue;
        }

        ++wb->cursor_pos;
        wb_finish_leaf(wb, dag->ref_open);
    }
    return true;
}

uint32_t zipper_wheel_finish_period(ZipperWheelBuilder *wb)
{
    if (wb->cursor_pos <= wb->max_stage_prime)
        zipper_wheel_step_to(wb, wb->max_stage_prime);
    if (wb->period_extent > 0 && wb->cursor_pos < wb->period_extent)
        zipper_wheel_step_to(wb, wb->period_extent - 1u);
    return wb->completed_wheel_ref != REF_NONE ? wb->completed_wheel_ref
                                               : wb->current_period_root;
}

void zipper_wheel_builder_destroy(ZipperWheelBuilder *wb)
{
    for (uint32_t i = 0; i < wb->walk_count; ++i)
        free(wb->cold[i].step_ext);
    free(wb->hot);
    free(wb->cold);
    if (wb->owns_dag && wb->dag) {
        wheel_dag_destroy(wb->dag);
        free(wb->dag);
    }
    memset(wb, 0, sizeof(*wb));
}
