#ifndef ZIPPER_WHEEL_EAGER_ORACLE_H
#define ZIPPER_WHEEL_EAGER_ORACLE_H

#include "sieve_inspector.h"

#include <stddef.h>
#include <stdint.h>

/* Independent Eager Wheel Oracle:
   Starting from W_2 = [0, 1], repeats W_{<p} p times across the entire
   period p# and strikes ALL multiples of p eagerly before advancing to the
   next prime stage. */

typedef struct {
    const WheelDag *dag;
    uint32_t w_prev;
    WalkColdBin cold;
    bool at_unit_strike;
} EagerStrikeCtx;

static inline uint64_t eager_step_cb(void *vctx)
{
    EagerStrikeCtx *ctx = vctx;
    WalkColdBin *c = &ctx->cold;
    if (ctx->at_unit_strike) {
        ctx->at_unit_strike = false;
        return wheel_shift_add_mul(c->prime, c->prime - 1u) - 1u;
    }
    uint64_t skipped = 0;
    for (;;) {
        if (c->mdepth == 0)
            return WHEEL_SPAN_INF;
        uint32_t cur = c->mstack[--c->mdepth].right_ref;
        if (wheel_kind(ctx->dag, cur) == WHEEL_GAP) {
            skipped += wheel_extent(ctx->dag, cur);
            continue;
        }
        while (wheel_kind(ctx->dag, cur) == WHEEL_CONCAT) {
            uint32_t l = wheel_left(ctx->dag, cur);
            uint32_t r = wheel_right(ctx->dag, cur);
            if (wheel_kind(ctx->dag, l) == WHEEL_GAP) {
                skipped += wheel_extent(ctx->dag, l);
                cur = r;
            } else {
                c->mstack[c->mdepth++] = (MZipFrame){ .right_ref = r, .pad = 0 };
                cur = l;
            }
        }
        if (wheel_kind(ctx->dag, cur) == WHEEL_OPEN) {
            uint64_t delta = skipped + 1u;
            uint64_t k = delta >> 1;
            uint64_t step = 0;
            if (k < 19u) {
                step = c->step_inline[k];
            } else {
                step = c->step_inline[18];
                for (uint64_t j = 18; j < k; ++j)
                    step += c->two_prime;
            }
            return step - 1u;
        }
        skipped += wheel_extent(ctx->dag, cur);
    }
}

static inline uint32_t eager_strike_tree(WheelDag *dag, uint32_t ref,
                                         uint64_t *ord, EagerStrikeCtx *ctx)
{
    uint64_t ext = wheel_extent(dag, ref);
    if (*ord >= ext) {
        *ord -= ext;
        return ref;
    }
    if (wheel_kind(dag, ref) != WHEEL_CONCAT) {
        *ord = eager_step_cb(ctx);
        return wheel_dag_gap(dag, 1);
    }
    uint32_t l = wheel_left(dag, ref);
    uint32_t r = wheel_right(dag, ref);
    uint32_t l_new = eager_strike_tree(dag, l, ord, ctx);
    uint32_t r_new = eager_strike_tree(dag, r, ord, ctx);
    if (l_new == l && r_new == r)
        return ref;
    return wheel_dag_concat(dag, l_new, r_new);
}

static inline uint32_t eager_wheel(WheelDag *dag, uint32_t max_prime)
{
    static const uint32_t kPrimes[] = { 3, 5, 7, 11, 13, 17, 19, 23 };
    uint32_t w = dag->ref_seed;
    for (size_t i = 0; i < sizeof(kPrimes) / sizeof(kPrimes[0]); ++i) {
        uint32_t p = kPrimes[i];
        if (p > max_prime)
            break;
        uint32_t rep = wheel_dag_repeat(dag, w, p);
        EagerStrikeCtx ctx = {0};
        ctx.dag = dag;
        ctx.w_prev = w;
        ctx.at_unit_strike = true;
        ctx.cold.prime = p;
        ctx.cold.two_prime = p + p;
        for (uint32_t k = 1; k < 19u; ++k)
            ctx.cold.step_inline[k] = ctx.cold.step_inline[k - 1u] + ctx.cold.two_prime;

        if (p < wheel_extent(dag, w)) {
            uint32_t cur = w;
            uint64_t rem = p;
            uint32_t d = 0;
            while (wheel_kind(dag, cur) == WHEEL_CONCAT) {
                uint32_t l = wheel_left(dag, cur);
                uint32_t r = wheel_right(dag, cur);
                uint64_t lext = wheel_extent(dag, l);
                if (rem < lext) {
                    ctx.cold.mstack[d++] = (MZipFrame){ .right_ref = r, .pad = 0 };
                    cur = l;
                } else {
                    rem -= lext;
                    cur = r;
                }
            }
            ctx.cold.mdepth = d;
        }

        uint64_t ord = p;
        w = eager_strike_tree(dag, rep, &ord, &ctx);
    }
    return w;
}

static inline uint32_t eager_crop_tree(WheelDag *dag, uint32_t ref, uint64_t len)
{
    if (len == 0 || ref == REF_NONE)
        return REF_NONE;
    uint64_t ext = wheel_extent(dag, ref);
    if (len >= ext)
        return ref;
    if (wheel_kind(dag, ref) == WHEEL_GAP)
        return wheel_dag_gap(dag, len);
    uint32_t l = wheel_left(dag, ref);
    uint32_t r = wheel_right(dag, ref);
    uint64_t lext = wheel_extent(dag, l);
    if (len <= lext)
        return eager_crop_tree(dag, l, len);
    return wheel_dag_concat(dag, l, eager_crop_tree(dag, r, len - lext));
}

static inline uint32_t eager_wheel_crop_prefix(WheelDag *dag, uint32_t wheel_ref,
                                               uint64_t prefix_len)
{
    uint64_t ext = wheel_extent(dag, wheel_ref);
    uint32_t tiled = wheel_ref;
    while (wheel_extent(dag, tiled) < prefix_len)
        tiled = wheel_dag_concat(dag, tiled, tiled);
    (void)ext;
    return eager_crop_tree(dag, tiled, prefix_len);
}

static inline bool wheel_runs_equal(const WheelDag *dag_a, uint32_t ref_a,
                                    const WheelDag *dag_b, uint32_t ref_b,
                                    uint64_t *open_count_out, uint64_t *run_count_out)
{
    WheelLeafIter ita, itb;
    wheel_iter_init(&ita, dag_a, ref_a);
    wheel_iter_init(&itb, dag_b, ref_b);
    uint64_t opens = 0, runs = 0;
    for (;;) {
        uint32_t ka = 0, kb = 0;
        uint64_t wa = 0, wb = 0;
        bool ha = wheel_iter_next(&ita, &ka, &wa);
        bool hb = wheel_iter_next(&itb, &kb, &wb);
        if (ha != hb)
            return false;
        if (!ha)
            break;
        if (ka != kb || wa != wb)
            return false;
        ++runs;
        if (ka == WHEEL_OPEN)
            ++opens;
    }
    if (open_count_out)
        *open_count_out = opens;
    if (run_count_out)
        *run_count_out = runs;
    return true;
}

#endif /* ZIPPER_WHEEL_EAGER_ORACLE_H */
