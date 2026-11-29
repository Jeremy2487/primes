#include "zipper_sieve.h"
#include "sieve.h"

#include <stdlib.h>
#include <string.h>

/* =========================================================================
   Zero-Multiply Integer Helpers (shift-add binary search, 0 mul/div/rem)
   ========================================================================= */

static uint64_t isqrt_u64_nomul(uint64_t n)
{
    if (n < 2)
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

static inline uint64_t walk_scale_even_delta(WalkCold *c, uint64_t delta)
{
    uint64_t odd_extra = (delta & UINT64_C(1)) ? c->prime : 0;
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
        if (start == 0) {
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

static void walk_cold_init(WalkCold *c, uint64_t prime, uint32_t ver_idx)
{
    memset(c, 0, sizeof(*c));
    c->prime = prime;
    c->two_prime = prime + prime;
    c->ver_idx = ver_idx;
    c->step_inline[0] = 0;
    uint64_t acc = 0;
    uint64_t step2 = c->two_prime;
    for (uint32_t k = 1; k < 19u; ++k) {
#if defined(__clang__) || defined(__GNUC__)
        __asm__("" : "+r"(acc), "+r"(step2));
#endif
        acc += step2;
        c->step_inline[k] = acc;
    }
}

static void mzip_seek_open(const WheelDag *dag, uint32_t root_ref,
                           uint64_t target_offset, WalkCold *c)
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

/* =========================================================================
   Palindromic Half-Wheel Builder (W_3 -> W_5 -> ... -> W_p in 50% strikes)
   ========================================================================= */

typedef struct {
    const WheelDag *dag;
    uint32_t periodic_ref;
    WalkCold cold;
    uint64_t strikes;
} PeriodicStepCtx;

static uint64_t periodic_next_delta(const WheelDag *dag, uint32_t periodic_ref,
                                    WalkCold *c, bool wrap_allowed)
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
    return walk_scale_even_delta(&ctx->cold, delta) - 1u;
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
    walk_cold_init(&ctx.cold, q, 0);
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
        WalkCold tmp;
        walk_cold_init(&tmp, 3, 0);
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

/* =========================================================================
   Square-Root Frozen Persistent Multiplier Chunk Bank (W_13 = 30,030 chunks)
   ========================================================================= */

#define CHUNK_SPAN UINT64_C(30030)

typedef struct {
    uint32_t *ver_refs;
    uint32_t ver_count;
    uint32_t frozen_ref;
    uint64_t pad;
    uint64_t pad2;
} ChunkRecord;

_Static_assert(sizeof(ChunkRecord) == 32, "ChunkRecord must be 32 bytes (power of 2)");

struct ZipperChunkBank {
    WheelDag *dag;
    uint32_t w13_ref;

    uint64_t *primes;
    uint32_t prime_count;
    uint32_t prime_cap;

    WalkCold *strikers;
    uint64_t *striker_ord;
    uint32_t striker_count;
    uint32_t striker_cap;

    ChunkRecord *records;
    uint32_t chunk_count;
    uint32_t chunk_cap;
};

static uint32_t chunk_bank_get_ref(ZipperChunkBank *bank, uint32_t ver_idx, uint32_t chunk_idx);

typedef struct {
    ZipperChunkBank *bank;
    WalkCold *striker;
    bool at_unit_strike;
} StrikerStepCtx;

static uint64_t striker_next_delta(ZipperChunkBank *bank, WalkCold *c)
{
    const WheelDag *dag = bank->dag;
    uint64_t skipped = 0;
    for (;;) {
        uint32_t cur = REF_NONE;
        if (c->mdepth > 0) {
            cur = c->mstack[--c->mdepth].right_ref;
        } else {
            ++c->chunk_idx;
            cur = chunk_bank_get_ref(bank, c->ver_idx, c->chunk_idx);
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

static uint64_t striker_step_cb(void *vctx)
{
    StrikerStepCtx *ctx = vctx;
    WalkCold *c = ctx->striker;
    if (ctx->at_unit_strike) {
        ctx->at_unit_strike = false;
        return wheel_shift_add_mul(c->prime, c->prime - 1u) - 1u;
    }
    uint64_t delta = striker_next_delta(ctx->bank, c);
    return walk_scale_even_delta(c, delta) - 1u;
}

static ZipperChunkBank *chunk_bank_create(WheelDag *dag, uint32_t w13_ref)
{
    ZipperChunkBank *b = calloc(1, sizeof(*b));
    if (!b)
        return NULL;
    b->dag = dag;
    b->w13_ref = w13_ref;
    b->prime_cap = 256u;
    b->striker_cap = 64u;
    b->chunk_cap = 16u;
    b->primes = calloc(b->prime_cap, sizeof(uint64_t));
    b->strikers = calloc(b->striker_cap, sizeof(WalkCold));
    b->striker_ord = calloc(b->striker_cap, sizeof(uint64_t));
    b->records = calloc(b->chunk_cap, sizeof(ChunkRecord));
    if (!b->primes || !b->strikers || !b->striker_ord || !b->records)
        abort();
    return b;
}

static void chunk_bank_destroy(ZipperChunkBank *b)
{
    if (!b)
        return;
    for (uint32_t i = 0; i < b->striker_count; ++i)
        free(b->strikers[i].step_ext);
    for (uint32_t c = 0; c < b->chunk_count; ++c)
        free(b->records[c].ver_refs);
    free(b->primes);
    free(b->strikers);
    free(b->striker_ord);
    free(b->records);
    free(b);
}

static uint32_t chunk_bank_register_prime(ZipperChunkBank *b, uint64_t p)
{
    if (b->prime_count > 0 && b->primes[b->prime_count - 1u] >= p) {
        for (uint32_t i = 0; i < b->prime_count; ++i)
            if (b->primes[i] == p)
                return i;
    }
    if (b->prime_count >= b->prime_cap) {
        b->prime_cap <<= 1;
        b->primes = realloc(b->primes, (size_t)b->prime_cap << 3);
        if (!b->primes)
            abort();
    }
    uint32_t idx = b->prime_count++;
    b->primes[idx] = p;
    return idx;
}

static void chunk_bank_ensure_striker(ZipperChunkBank *b, uint32_t idx, uint32_t start_chunk)
{
    while (b->striker_count <= idx) {
        uint32_t i = b->striker_count;
        if (i >= b->striker_cap) {
            b->striker_cap <<= 1;
            b->strikers = realloc(b->strikers, (size_t)b->striker_cap << 9);
            b->striker_ord = realloc(b->striker_ord, (size_t)b->striker_cap << 3);
            if (!b->strikers || !b->striker_ord)
                abort();
        }
        uint64_t q = b->primes[i];
        walk_cold_init(&b->strikers[i], q, i);
        b->strikers[i].chunk_idx = 0;
        if (start_chunk == 0) {
            b->striker_ord[i] = q;
        } else {
            uint32_t c0_ref = chunk_bank_get_ref(b, i, 0);
            mzip_seek_open(b->dag, c0_ref, q, &b->strikers[i]);
            uint64_t sq = wheel_shift_add_mul(q, q);
            uint64_t base_off = wheel_shift_add_mul(CHUNK_SPAN, start_chunk);
            b->striker_ord[i] = sq - base_off;
        }
        ++b->striker_count;
    }
}

static void chunk_bank_build_next(ZipperChunkBank *b)
{
    uint32_t c = b->chunk_count;
    if (c >= b->chunk_cap) {
        b->chunk_cap <<= 1;
        b->records = realloc(b->records, (size_t)b->chunk_cap << 5);
        if (!b->records)
            abort();
    }

    uint64_t hi = wheel_shift_add_mul(CHUNK_SPAN, (uint64_t)c + 1u);
    uint64_t freeze_q = isqrt_u64_nomul(hi);

    if (c > 0 && (b->prime_count == 0 || b->primes[b->prime_count - 1u] <= freeze_q)) {
        uint32_t c0 = b->records[0].frozen_ref;
        WalkCold scan;
        walk_cold_init(&scan, 3, 0);
        mzip_seek_open(b->dag, c0, 1u, &scan);
        uint64_t pos = 1u;
        while (pos <= freeze_q + 64u && pos < CHUNK_SPAN) {
            uint64_t d = periodic_next_delta(b->dag, c0, &scan, false);
            if (d == 0)
                break;
            pos += d;
            if (pos >= 17u && pos < CHUNK_SPAN)
                chunk_bank_register_prime(b, pos);
        }
        free(scan.step_ext);
    }

    uint32_t k = 0;
    while (k < b->prime_count && b->primes[k] <= freeze_q)
        ++k;

    uint32_t alloc_vers = 1u;
    while (alloc_vers <= k + 1u)
        alloc_vers <<= 1;
    uint32_t *vers = calloc(alloc_vers, sizeof(uint32_t));
    if (!vers)
        abort();

    b->records[c] = (ChunkRecord){
        .ver_refs = vers,
        .ver_count = k + 1u,
        .frozen_ref = b->w13_ref
    };
    ++b->chunk_count;

    uint32_t cur_ref = b->w13_ref;
    vers[0] = cur_ref;

    for (uint32_t i = 0; i < k; ++i) {
        chunk_bank_ensure_striker(b, i, c);
        if (c == 0)
            mzip_seek_open(b->dag, cur_ref, b->primes[i], &b->strikers[i]);

        StrikerStepCtx ctx = {
            .bank = b,
            .striker = &b->strikers[i],
            .at_unit_strike = (c == 0)
        };
        cur_ref = dag_strike_walk(b->dag, cur_ref, &b->striker_ord[i],
                                  striker_step_cb, &ctx);
        vers[i + 1u] = cur_ref;
    }
    b->records[c].frozen_ref = cur_ref;
    b->dag->frozen_id = b->dag->node_count;
}

static uint32_t chunk_bank_get_ref(ZipperChunkBank *b, uint32_t ver_idx, uint32_t chunk_idx)
{
    while (b->chunk_count <= chunk_idx)
        chunk_bank_build_next(b);
    const ChunkRecord *rec = &b->records[chunk_idx];
    return (ver_idx < rec->ver_count) ? rec->ver_refs[ver_idx] : rec->frozen_ref;
}

/* =========================================================================
   POC2 Core: Wide 16-ary Slot-Parked Zipper + Exponential Finger LCA
   ========================================================================= */

static uint32_t sieve_alloc_walk(ZipperSieve *s, uint64_t prime, uint64_t initial_ord,
                                 uint32_t periodic_wheel_ref, uint32_t ver_idx)
{
    if (s->walk_count >= s->walk_cap) {
        uint32_t new_cap = s->walk_cap ? (s->walk_cap << 1) : 128u;
        s->hot = realloc(s->hot, (size_t)new_cap << 4);
        s->cold = realloc(s->cold, (size_t)new_cap << 9);
        if (!s->hot || !s->cold)
            abort();
        s->walk_cap = new_cap;
    }
    uint32_t id = s->walk_count++;
    s->hot[id] = (WalkHot){
        .ordinary = initial_ord,
        .next_walk = WALK_NONE,
        .cold_id = id
    };
    walk_cold_init(&s->cold[id], prime, ver_idx);
    s->cold[id].chunk_idx = 0;

    if (periodic_wheel_ref != REF_NONE) {
        s->cold[id].ver_idx = periodic_wheel_ref | UINT32_C(0x80000000);
        mzip_seek_open(&s->dag, periodic_wheel_ref, prime, &s->cold[id]);
    } else {
        uint32_t c0 = chunk_bank_get_ref(s->chunks, ver_idx, 0);
        mzip_seek_open(&s->dag, c0, prime, &s->cold[id]);
    }
    return id;
}

static inline uint64_t sieve_walk_next_delta(ZipperSieve *s, WalkCold *c)
{
    if (c->ver_idx & UINT32_C(0x80000000)) {
        uint32_t wref = c->ver_idx & UINT32_C(0x7fffffff);
        return periodic_next_delta(&s->dag, wref, c, true);
    }
    return striker_next_delta(s->chunks, c);
}

static void sieve_record_discovered_prime(ZipperSieve *s, uint64_t p)
{
    if (p >= 17u && s->chunks && p <= UINT64_C(65536))
        chunk_bank_register_prime(s->chunks, p);

    if (s->max_limit_hint > 0 && p > s->sqrt_limit_hint)
        return;

    uint64_t sq = wheel_shift_add_mul(p, p);
    if (s->max_limit_hint > 0 && sq > s->max_limit_hint)
        return;

    if (s->dormant_count >= s->dormant_cap) {
        uint32_t new_cap = s->dormant_cap ? (s->dormant_cap << 1) : 256u;
        s->dormant = realloc(s->dormant, (size_t)new_cap << 4);
        if (!s->dormant)
            abort();
        s->dormant_cap = new_cap;
    }
    s->dormant[s->dormant_count++] = (DormantPrime){ .prime = p, .square = sq };
}

static inline void sieve_push_wide_frame(ZipperSieve *s, uint32_t node_id,
                                         uint64_t sub_start, uint32_t due_list)
{
    ZipFrame16 *f = &s->wstack[s->wdepth++];
    f->sub_start = sub_start;
    f->sub_end = sub_start + s->wdag.node_extent[node_id];
    f->node_id = node_id;
    f->cur_slot = 0; /* Next unentered slot index */
    f->arity = s->wdag.node_arity[node_id];
    uint32_t mask = 0;
    if (due_list != WALK_NONE) {
        const WideNode16 *n = &s->wdag.nodes[node_id];
        uint32_t wid = due_list;
        while (wid != WALK_NONE) {
            uint32_t nxt = s->hot[wid].next_walk;
            ++s->wide_cmps;
            uint32_t ord32 = (uint32_t)s->hot[wid].ordinary;
            uint32_t slot = wide16_find_slot(n->child_end, ord32);
            uint32_t prev_end = slot ? n->child_end[slot - 1u] : 0u;
            uint32_t bit = UINT32_C(1) << slot;
            s->hot[wid].ordinary = (uint64_t)(ord32 - prev_end);
            s->hot[wid].next_walk = (mask & bit) ? f->slot_waiters[slot] : WALK_NONE;
            f->slot_waiters[slot] = wid;
            mask |= bit;
            wid = nxt;
        }
    }
    f->waiter_mask = mask;
}

/* Exponential Finger Search up wstack[0..wdepth-1] (O(log log p) probes!)
   followed by 1 branchless 16-way NEON slot placement at the LCA frame. */
static inline void sieve_park_walk_finger_lca(ZipperSieve *s, uint32_t wid,
                                              uint64_t target_rel)
{
    if (s->wdepth == 0 || target_rel >= s->wstack[0].sub_end) {
        uint64_t base_end = s->wdepth ? s->wstack[0].sub_end : s->win_ext;
        s->hot[wid].ordinary = target_rel - base_end;
        s->hot[wid].next_walk = s->overflow_waiters;
        s->overflow_waiters = wid;
        return;
    }

    uint32_t bot = s->wdepth - 1u;
    ++s->lca_probes;
    uint32_t d_star = 0;
    if (target_rel < s->wstack[bot].sub_end) {
        d_star = bot;
    } else {
        uint32_t step = 1u;
        uint32_t hi_fail = bot;
        uint32_t lo_ok = 0;
        for (;;) {
            if (step >= hi_fail) {
                lo_ok = 0;
                break;
            }
            uint32_t probe = hi_fail - step;
            ++s->lca_probes;
            if (target_rel < s->wstack[probe].sub_end) {
                lo_ok = probe;
                break;
            }
            hi_fail = probe;
            step <<= 1;
        }
        while (lo_ok + 1u < hi_fail) {
            uint32_t mid = (lo_ok + hi_fail) >> 1;
            ++s->lca_probes;
            if (target_rel < s->wstack[mid].sub_end)
                lo_ok = mid;
            else
                hi_fail = mid;
        }
        d_star = lo_ok;
    }

    ZipFrame16 *f = &s->wstack[d_star];
    const WideNode16 *n = &s->wdag.nodes[f->node_id];
    uint32_t local_ord = (uint32_t)(target_rel - f->sub_start);
    ++s->wide_cmps;
    uint32_t slot = wide16_find_slot(n->child_end, local_ord);
    uint32_t prev_end = n->child_end[slot - 1u];
    uint32_t bit = UINT32_C(1) << slot;
    s->hot[wid].ordinary = (uint64_t)(local_ord - prev_end);
    s->hot[wid].next_walk = (f->waiter_mask & bit) ? f->slot_waiters[slot] : WALK_NONE;
    f->slot_waiters[slot] = wid;
    f->waiter_mask |= bit;
}

static inline bool sieve_step_to_next_leaf(ZipperSieve *s, bool count_mode,
                                           uint64_t limit, uint64_t *skipped_primes)
{
    uint64_t record_horizon = s->max_limit_hint ? s->sqrt_limit_hint : UINT64_MAX;
    while (s->wdepth > 0) {
        ZipFrame16 *f = &s->wstack[s->wdepth - 1u];
        uint32_t slot = f->cur_slot;
        if (slot >= f->arity) {
            --s->wdepth;
            continue;
        }

        /* O(1) Multi-Slot Bitmask Jump in Count Mode! */
        if (count_mode &&
            (s->win_start + f->sub_start) > record_horizon &&
            (s->win_start + f->sub_end) <= limit + 1u) {
            const WideOpens16 *op = &s->wdag.opens16[f->node_id];
            if (f->waiter_mask == 0) {
                uint32_t lo_cum = slot ? op->cum_opens[slot - 1u] : 0u;
                *skipped_primes += (uint64_t)(op->cum_opens[f->arity - 1u] - lo_cum);
                ++s->subtree_skips;
                s->win_rel = f->sub_end;
                --s->wdepth;
                continue;
            }
            uint32_t next_act = (uint32_t)__builtin_ctz(f->waiter_mask);
            if (next_act > slot) {
                uint32_t lo_cum = slot ? op->cum_opens[slot - 1u] : 0u;
                *skipped_primes += (uint64_t)(op->cum_opens[next_act - 1u] - lo_cum);
                ++s->subtree_skips;
                slot = next_act;
            }
        }

        f->cur_slot = slot + 1u;
        uint32_t bit = UINT32_C(1) << slot;
        uint32_t due = WALK_NONE;
        if (f->waiter_mask & bit) {
            f->waiter_mask &= ~bit;
            due = f->slot_waiters[slot];
        }

        const WideNode16 *n = &s->wdag.nodes[f->node_id];
        uint32_t child = n->child_ref[slot];

        uint64_t slot_lo = f->sub_start + (slot ? (uint64_t)n->child_end[slot - 1u] : 0u);
        uint64_t slot_hi = f->sub_start + (uint64_t)n->child_end[slot];
        uint32_t tag = wide_tag(child);

        if (due == WALK_NONE) {
            if (tag == WIDE_TAG_GAP) {
                ++s->subtree_skips;
                s->win_rel = slot_hi;
                continue;
            }
            /* O(1) Entire Strike-Free Subtree Short-Circuit in Count Mode! */
            if (count_mode &&
                (s->win_start + slot_lo) > record_horizon &&
                (s->win_start + slot_hi) <= limit + 1u) {
                ++s->subtree_skips;
                *skipped_primes += wide_opens(&s->wdag, child);
                s->win_rel = slot_hi;
                continue;
            }
            if (tag == WIDE_TAG_OPEN) {
                s->win_rel = slot_lo;
                s->focus_ref = child;
                s->due_here = WALK_NONE;
                return true;
            }
            sieve_push_wide_frame(s, wide_id(child), slot_lo, WALK_NONE);
            continue;
        }

        /* due != WALK_NONE */
        if (tag == WIDE_TAG_NODE) {
            sieve_push_wide_frame(s, wide_id(child), slot_lo, due);
            continue;
        }

        s->win_rel = slot_lo;
        s->focus_ref = child;
        s->due_here = due;
        return true;
    }

    s->focus_active = false;
    s->focus_ref = WIDE_NONE;
    s->due_here = WALK_NONE;
    return false;
}

static void sieve_open_next_window(ZipperSieve *s, uint64_t caller_limit)
{
    static const uint32_t kStagePrimes[7] = { 3, 5, 7, 11, 13, 17, 19 };
    static const uint32_t kStageCopies[7] = { 2, 4, 6, 10, 12, 16, 18 };

    s->win_start += s->win_ext;
    s->win_rel = 0;

    uint64_t target = s->max_limit_hint > caller_limit ? s->max_limit_hint : caller_limit;

    /* Dynamic Palindromic Base-Wheel Promotion (now scaling through W_19 and beyond!) */
    if (s->win_start > 2u && s->epoch_stage <= 7u) {
        uint32_t prev_stage = s->epoch_stage - 1u;
        uint32_t promote_p = kStagePrimes[prev_stage];

        bool should_promote = true;
        if (promote_p >= 19u && target > 0 && target < UINT64_C(20000000))
            should_promote = false;

        if (should_promote) {
            uint32_t kept = WALK_NONE;
            uint32_t wid = s->overflow_waiters;
            while (wid != WALK_NONE) {
                uint32_t nxt = s->hot[wid].next_walk;
                if (s->cold[wid].prime != promote_p) {
                    s->hot[wid].next_walk = kept;
                    kept = wid;
                }
                wid = nxt;
            }
            s->overflow_waiters = kept;

            if (promote_p == 3u) {
                s->base_half_ref = wheel_dag_concat(&s->dag, s->dag.ref_seed,
                                                    wheel_dag_gap(&s->dag, 1));
                ++s->palindromic_strikes;
                s->base_wheel_ref = wheel_dag_close_palindrome(&s->dag, s->base_half_ref);
            } else {
                uint32_t w_next = REF_NONE, h_next = REF_NONE;
                palindromic_advance_wheel(&s->dag, s->base_wheel_ref, s->base_half_ref,
                                          promote_p, &w_next, &h_next, &s->palindromic_strikes);
                s->base_wheel_ref = w_next;
                s->base_half_ref = h_next;
                if (promote_p == 13u && !s->chunks) {
                    s->chunks = chunk_bank_create(&s->dag, s->base_wheel_ref);
                    for (uint32_t d = 0; d < s->dormant_count; ++d) {
                        if (s->dormant[d].prime >= 17u)
                            chunk_bank_register_prime(s->chunks, s->dormant[d].prime);
                    }
                }
            }
            s->wide_base_ref = wide_dag_compile_wheel(&s->wdag, &s->dag, s->base_wheel_ref);
            s->base_period = wide_extent(&s->wdag, s->wide_base_ref);
            s->base_prime = promote_p;
            SIEVE_HOOK_COMPLETE(s, promote_p, s->base_wheel_ref, s->base_period);
        } else {
            s->epoch_stage = 8u;
        }
    }

    uint64_t copies = 1u;
    if (s->epoch_stage < 6u) {
        copies = kStageCopies[s->epoch_stage];
        ++s->epoch_stage;
    } else if (s->epoch_stage == 6u) {
        /* At x = 510,510 (W_17): only run full 18-copy epoch to 9,699,690 if
           target >= 20,000,000 (or unbounded); otherwise size tightly! */
        if (target == 0 || target >= UINT64_C(20000000)) {
            copies = kStageCopies[6]; /* 18 copies -> 9,699,690 */
            ++s->epoch_stage;
        } else {
            s->epoch_stage = 8u;
            uint64_t need = (target >= s->win_start) ? ((target - s->win_start) + 1u) : 1u;
            uint64_t span = s->base_period;
            while (span < need && copies < 16u) {
                ++copies;
                span += s->base_period;
            }
        }
    } else {
        s->epoch_stage = 8u;
        if (target >= s->win_start) {
            uint64_t need = (target - s->win_start) + 1u;
            uint64_t span = s->base_period;
            while (span < need && copies < 16u &&
                   span + s->base_period <= (uint64_t)WIDE_MAX_SPAN32) {
                ++copies;
                span += s->base_period;
            }
        }
    }

    uint32_t win_root = wide_dag_repeat(&s->wdag, s->wide_base_ref, copies);
    uint64_t win_ext = wide_extent(&s->wdag, win_root);
    uint64_t win_end = s->win_start + win_ext;
    s->win_ext = win_ext;

    /* Partition existing overflow_waiters */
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

    /* Activate dormant primes whose p^2 falls inside [win_start, win_end) */
    while (s->dormant_head < s->dormant_count &&
           s->dormant[s->dormant_head].square < win_end) {
        DormantPrime dp = s->dormant[s->dormant_head++];
        uint64_t init_ord = dp.square - s->win_start;
        uint32_t p_wheel = REF_NONE;
        uint32_t v_idx = 0;
        if (dp.prime <= 17u) {
            uint32_t prev_p = (dp.prime == 5u) ? 3u :
                              (dp.prime == 7u) ? 5u :
                              (dp.prime == 11u) ? 7u :
                              (dp.prime == 13u) ? 11u : 13u;
            if (prev_p == s->base_prime) {
                p_wheel = s->base_wheel_ref;
            } else {
                uint64_t st = 0;
                p_wheel = zipper_build_palindromic_wheel(&s->dag, prev_p, &st);
            }
        } else {
            if (!s->chunks) {
                uint64_t st = 0;
                uint32_t w13 = zipper_build_palindromic_wheel(&s->dag, 13u, &st);
                s->palindromic_strikes += st;
                s->chunks = chunk_bank_create(&s->dag, w13);
                for (uint32_t d = 0; d < s->dormant_count; ++d) {
                    if (s->dormant[d].prime >= 17u)
                        chunk_bank_register_prime(s->chunks, s->dormant[d].prime);
                }
                chunk_bank_build_next(s->chunks);
            }
            v_idx = chunk_bank_register_prime(s->chunks, dp.prime);
        }
        uint32_t new_id = sieve_alloc_walk(s, dp.prime, init_ord, p_wheel, v_idx);
        s->hot[new_id].next_walk = due;
        due = new_id;
    }

    s->wdepth = 0;
    s->overflow_waiters = next_over;
    s->focus_active = true;
    s->focus_ref = WIDE_NONE;
    s->due_here = WALK_NONE;

    if (wide_tag(win_root) == WIDE_TAG_NODE) {
        sieve_push_wide_frame(s, wide_id(win_root), 0u, due);
    } else {
        s->focus_ref = win_root;
        s->due_here = due;
    }
}

static inline void sieve_consume_strike_leaf(ZipperSieve *s)
{
    uint64_t strike_rel = s->win_rel;
    uint64_t leaf_end = strike_rel + 1u;
    uint32_t cur = s->focus_ref;
    uint32_t count_here = 0;
    uint32_t wid = s->due_here;

    while (wid != WALK_NONE) {
        uint32_t nxt = s->hot[wid].next_walk;
        WalkCold *c = &s->cold[s->hot[wid].cold_id];
        if (count_here > 0 || wide_tag(cur) != WIDE_TAG_OPEN)
            ++s->wasted_hits;
        ++count_here;
        ++s->deferred_strikes;

        SIEVE_HOOK_STRIKE(s, c->prime, s->win_start + strike_rel,
                          wide_tag(cur) == WIDE_TAG_OPEN ? 1u : 0u, 1u);

        uint64_t delta = sieve_walk_next_delta(s, c);
        uint64_t step = walk_scale_even_delta(c, delta);
        uint64_t target_rel = leaf_end + (step - 1u);
        sieve_park_walk_finger_lca(s, wid, target_rel);
        wid = nxt;
    }

    s->win_rel = leaf_end;
    s->focus_ref = WIDE_NONE;
    s->due_here = WALK_NONE;
}

ZipperSieve *zipper_sieve_open(uint64_t max_limit_hint, const SieveHooks *hooks)
{
    ZipperSieve *s = calloc(1, sizeof(*s));
    if (!s)
        return NULL;
    if (!wheel_dag_init(&s->dag, 16384u) || !wide_dag_init(&s->wdag, 16384u)) {
        wheel_dag_destroy(&s->dag);
        wide_dag_destroy(&s->wdag);
        free(s);
        return NULL;
    }
    SIEVE_BIND_HOOKS(s, hooks);
    s->base_wheel_ref = s->dag.ref_seed;
    s->base_half_ref = REF_NONE;
    s->wide_base_ref = wide_dag_compile_wheel(&s->wdag, &s->dag, s->base_wheel_ref);
    s->base_period = 2u;
    s->base_prime = 2u;
    s->epoch_stage = 0;
    s->due_here = WALK_NONE;
    s->overflow_waiters = WALK_NONE;
    s->win_start = 2u;
    s->win_rel = 0;
    s->win_ext = 0;
    s->max_limit_hint = max_limit_hint;
    s->sqrt_limit_hint = max_limit_hint ? isqrt_u64_nomul(max_limit_hint) : 0;
    return s;
}

int zipper_sieve_next(ZipperSieve *s, uint64_t limit, uint64_t *prime_out)
{
    if (!s->reported_two) {
        if (limit < 2u)
            return 0;
        s->reported_two = true;
        *prime_out = 2u;
        SIEVE_HOOK_DISCOVER(s, 2u, ((SieveHookView){ 2u, 2u, s->base_wheel_ref, 0 }));
        return 1;
    }

    uint64_t dummy_skips = 0;
    for (;;) {
        if (!s->focus_active) {
            if (s->win_start + s->win_ext > limit)
                return 0;
            sieve_open_next_window(s, limit);
        }

        if (s->focus_ref == WIDE_NONE) {
            if (!sieve_step_to_next_leaf(s, false, limit, &dummy_skips))
                continue;
        }

        uint64_t pos = s->win_start + s->win_rel;
        if (pos > limit)
            return 0;

        if (s->due_here == WALK_NONE) {
            if (pos >= 5u)
                sieve_record_discovered_prime(s, pos);
            SIEVE_HOOK_DISCOVER(s, pos,
                                ((SieveHookView){ pos, s->win_start + s->win_ext,
                                                  s->focus_ref, s->wdepth }));
            s->win_rel += 1u;
            s->focus_ref = WIDE_NONE;
            *prime_out = pos;
            return 1;
        }

        sieve_consume_strike_leaf(s);
    }
}

uint64_t zipper_sieve_count(uint64_t limit, ZipperTelemetry *tel_out)
{
    if (limit < 2u) {
        if (tel_out)
            memset(tel_out, 0, sizeof(*tel_out));
        return 0;
    }
    ZipperSieve *s = zipper_sieve_open(limit, NULL);
    if (!s)
        abort();

    s->reported_two = true;
    uint64_t count = 1u; /* Prime 2 */

    for (;;) {
        if (!s->focus_active) {
            if (s->win_start + s->win_ext > limit)
                break;
            sieve_open_next_window(s, limit);
        }

        if (s->focus_ref == WIDE_NONE) {
            uint64_t skipped_opens = 0;
            bool got = sieve_step_to_next_leaf(s, true, limit, &skipped_opens);
            count += skipped_opens;
            if (!got)
                continue;
        }

        uint64_t pos = s->win_start + s->win_rel;
        if (pos > limit)
            break;

        if (s->due_here == WALK_NONE) {
            if (pos >= 5u)
                sieve_record_discovered_prime(s, pos);
            ++count;
            s->win_rel += 1u;
            s->focus_ref = WIDE_NONE;
        } else {
            sieve_consume_strike_leaf(s);
        }
    }

    if (tel_out)
        zipper_sieve_telemetry(s, tel_out);
    zipper_sieve_close(s);
    return count;
}

void zipper_sieve_telemetry(const ZipperSieve *s, ZipperTelemetry *out)
{
    size_t mem = sizeof(*s) + wheel_dag_memory_bytes(&s->dag) +
                 wide_dag_memory_bytes(&s->wdag);
    size_t wc = s->walk_cap;
    mem += wc << 4;
#if defined(__clang__) || defined(__GNUC__)
    __asm__("" : "+r"(mem));
#endif
    mem += wc << 9;
    mem += (size_t)s->dormant_cap << 4;
    if (s->chunks) {
        size_t sc = s->chunks->striker_cap;
        mem += sizeof(*s->chunks);
        mem += (size_t)s->chunks->prime_cap << 3;
        mem += sc << 9;
#if defined(__clang__) || defined(__GNUC__)
        __asm__("" : "+r"(mem));
#endif
        mem += sc << 3;
        mem += (size_t)s->chunks->chunk_cap << 5;
    }
    *out = (ZipperTelemetry){
        .wide_cmps = s->wide_cmps,
        .wasted_hits = s->wasted_hits,
        .lca_probes = s->lca_probes,
        .deferred_strikes = s->deferred_strikes,
        .subtree_skips = s->subtree_skips,
        .palindromic_strikes = s->palindromic_strikes,
        .dag_nodes_created = s->dag.nodes_created,
        .wide_nodes_created = s->wdag.nodes_created,
        .max_base_prime = s->base_prime,
        .peak_memory_bytes = mem
    };
}

void zipper_sieve_close(ZipperSieve *s)
{
    if (!s)
        return;
    for (uint32_t i = 0; i < s->walk_count; ++i)
        free(s->cold[i].step_ext);
    free(s->hot);
    free(s->cold);
    free(s->dormant);
    chunk_bank_destroy(s->chunks);
    wide_dag_destroy(&s->wdag);
    wheel_dag_destroy(&s->dag);
    free(s);
}

/* =========================================================================
   Canonical Stage-Capped Binary Lazy Wheel Builder (for Eager Oracle Suite)
   ========================================================================= */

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
    WalkCold *c = &wb->cold[wb->hot[wid].cold_id];
    uint32_t src_wheel = c->ver_idx;
    uint64_t delta = periodic_next_delta(wb->dag, src_wheel, c, true);
    uint64_t step = walk_scale_even_delta(c, delta);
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
    walk_cold_init(&wb->cold[wid], p, mult_src);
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
                    WalkCold *c = &wb->cold[wb->hot[wid].cold_id];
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
            WalkCold *c = &wb->cold[wb->hot[wid].cold_id];
            uint64_t coal_hint = wb_trailing_spine_gap(wb) + 1u;
            SIEVE_HOOK_STRIKE(wb, c->prime, wb->cursor_pos, 1u, coal_hint);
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

/* =========================================================================
   Public sieve.h Iterator Wrapper
   ========================================================================= */

struct sieve {
    ZipperSieve *inner;
    uint64_t limit;
};

sieve_status sieve_create(uint64_t limit, sieve **out)
{
    if (!out)
        return SIEVE_NOMEM;
    sieve *it = malloc(sizeof(*it));
    if (!it)
        return SIEVE_NOMEM;
    it->inner = zipper_sieve_open(limit, NULL);
    if (!it->inner) {
        free(it);
        return SIEVE_NOMEM;
    }
    it->limit = limit;
    *out = it;
    return SIEVE_OK;
}

sieve_status sieve_next(sieve *it, uint64_t *prime)
{
    if (zipper_sieve_next(it->inner, it->limit, prime) == 1)
        return SIEVE_OK;
    return SIEVE_END;
}

void sieve_destroy(sieve *it)
{
    if (!it)
        return;
    zipper_sieve_close(it->inner);
    free(it);
}
