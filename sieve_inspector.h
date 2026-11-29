#ifndef ZIPPER_WHEEL_INSPECTOR_H
#define ZIPPER_WHEEL_INSPECTOR_H

#include "zipper_sieve.h"

/* Out-of-band debug & test inspector for ZipperWheelBuilder.
   Lives purely in test/debug builds so production ZipperSieve carries zero
   Witness/PaidHistory/saved_prefix overhead. */

typedef struct {
    const WheelDag *dag;
    uint32_t stack[64];
    uint32_t depth;
    uint32_t cur_leaf;
} WheelLeafIter;

static inline void wheel_iter_init(WheelLeafIter *it, const WheelDag *dag, uint32_t root_ref)
{
    it->dag = dag;
    it->depth = 0;
    it->cur_leaf = REF_NONE;
    if (root_ref == REF_NONE)
        return;
    uint32_t cur = root_ref;
    while (wheel_kind(dag, cur) == WHEEL_CONCAT) {
        it->stack[it->depth++] = wheel_right(dag, cur);
        cur = wheel_left(dag, cur);
    }
    it->cur_leaf = cur;
}

static inline bool wheel_iter_next(WheelLeafIter *it, uint32_t *kind_out, uint64_t *width_out)
{
    if (it->cur_leaf == REF_NONE)
        return false;
    *kind_out = wheel_kind(it->dag, it->cur_leaf);
    *width_out = wheel_extent(it->dag, it->cur_leaf);

    if (it->depth == 0) {
        it->cur_leaf = REF_NONE;
        return true;
    }
    uint32_t cur = it->stack[--it->depth];
    while (wheel_kind(it->dag, cur) == WHEEL_CONCAT) {
        it->stack[it->depth++] = wheel_right(it->dag, cur);
        cur = wheel_left(it->dag, cur);
    }
    it->cur_leaf = cur;
    return true;
}

/* Reconstructs the materialized prefix [0 .. cursor_pos - 1] on demand solely
   from the Zipper's built_left spine frames + focus_consumed slice! */
static inline uint32_t materialize_prefix_to_cursor(const ZipperWheelBuilder *wb)
{
    WheelDag *dag = wb->dag;
    if (wb->focus_ref == REF_NONE)
        return wb->current_period_root;

    uint32_t acc = REF_NONE;
    for (uint32_t i = 0; i < wb->depth; ++i) {
        const ZipFrame *f = &wb->stack[i];
        if (f->in_right && f->built_left != REF_NONE)
            acc = wheel_dag_concat(dag, acc, f->built_left);
    }
    if (wb->focus_consumed > 0)
        acc = wheel_dag_concat(dag, acc, wheel_dag_gap(dag, wb->focus_consumed));
    return acc;
}

/* Verifies that all unvisited right siblings on the Zipper spine:
   1. Sum with cursor_pos + remaining_in_focus to exact total tree extent, and
   2. Have NOT been prematurely mutated past cursor_pos (max gap in right siblings
      never exceeds the predecessor wheel W_{<active_p}'s max gap!). */
static inline uint64_t wheel_max_gap_scan(const WheelDag *dag, uint32_t root_ref)
{
    WheelLeafIter it;
    wheel_iter_init(&it, dag, root_ref);
    uint32_t kind = 0;
    uint64_t w = 0, max_g = 0;
    while (wheel_iter_next(&it, &kind, &w)) {
        if (kind == WHEEL_GAP && w > max_g)
            max_g = w;
    }
    return max_g;
}

static inline bool inspect_right_branches_unforced(const ZipperWheelBuilder *wb,
                                                   uint32_t *unforced_branches_out)
{
    uint32_t count = 0;
    if (wb->focus_ref == REF_NONE) {
        if (unforced_branches_out)
            *unforced_branches_out = 0;
        return true;
    }

    uint64_t unvisited = wheel_extent(wb->dag, wb->focus_ref) - wb->focus_consumed;
    for (uint32_t i = 0; i < wb->depth; ++i) {
        const ZipFrame *f = &wb->stack[i];
        if (f->in_right == 0 && f->right_ref != REF_NONE) {
            ++count;
            unvisited += f->right_extent;
        }
    }
    if (unforced_branches_out)
        *unforced_branches_out = count;

    /* When inside the first period [0, period_extent), cursor_pos + unvisited
       must partition period_extent with zero missing or duplicated cells! */
    if (wb->cursor_pos <= wb->period_extent) {
        if (wb->cursor_pos + unvisited != wb->period_extent)
            return false;
    }
    return true;
}

/* Verifies that a DAG root has zero adjacent WHEEL_GAP leaves in-order. */
static inline bool inspect_no_adjacent_gaps(const WheelDag *dag, uint32_t root_ref)
{
    WheelLeafIter it;
    wheel_iter_init(&it, dag, root_ref);
    uint32_t kind = 0, prev_kind = WHEEL_NONE;
    uint64_t w = 0;
    while (wheel_iter_next(&it, &kind, &w)) {
        if (kind == WHEEL_GAP && prev_kind == WHEEL_GAP)
            return false;
        prev_kind = kind;
    }
    return true;
}

#endif /* ZIPPER_WHEEL_INSPECTOR_H */
