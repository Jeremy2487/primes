#include "sieve_dag.h"
#include "eager_oracle.h"

#include <string.h>

/* ---------------- Local Multiplier DAG Zipper ---------------- */

static void mul_zipper_descend_leftmost(DagArena *arena, MulZipper *mz, NodeId sub, u128 base_off) {
    NodeId cur = sub;
    u128 off = base_off;
    while (arena->nodes[cur].kind == DAG_NODE_BRANCH) {
        arena->stats.mul_zipper_ops++;
        NodeId left = arena->nodes[cur].left;
        u128 lspan = arena->nodes[left].span;
        mz->frames[mz->depth].branch_id = cur;
        mz->frames[mz->depth].in_right = false;
        mz->frames[mz->depth].mid_offset = off + lspan;
        mz->depth++;
        cur = left;
    }
    mz->leaf_id = cur;
    mz->leaf_offset = (uint64_t)off;
    mz->leaf_span = (uint64_t)arena->nodes[cur].span;
}

static bool mul_zipper_step_leaf(DagArena *arena, MulZipper *mz) {
    while (mz->depth > 0 && mz->frames[mz->depth - 1].in_right) {
        mz->depth--;
        arena->stats.mul_zipper_ops++;
    }
    if (mz->depth == 0) {
        return false;
    }
    MulFrame *f = &mz->frames[mz->depth - 1];
    f->in_right = true;
    arena->stats.mul_zipper_ops++;
    NodeId right = arena->nodes[f->branch_id].right;
    mul_zipper_descend_leftmost(arena, mz, right, f->mid_offset);
    return true;
}

static void mul_zipper_seek(
    DagArena  *arena,
    MulZipper *mz,
    NodeId     root,
    uint64_t   root_base,
    uint64_t   target_global
) {
    mz->root = root;
    mz->root_base = root_base;
    mz->depth = 0;

    u128 local_target = (u128)(target_global - root_base);
    NodeId cur = root;
    u128 cur_base = 0;

    while (arena->nodes[cur].kind == DAG_NODE_BRANCH) {
        arena->stats.mul_zipper_ops++;
        NodeId left = arena->nodes[cur].left;
        NodeId right = arena->nodes[cur].right;
        u128 lspan = arena->nodes[left].span;
        u128 mid = cur_base + lspan;

        mz->frames[mz->depth].branch_id = cur;
        mz->frames[mz->depth].mid_offset = mid;
        if (local_target < mid) {
            mz->frames[mz->depth].in_right = false;
            mz->depth++;
            cur = left;
        } else {
            mz->frames[mz->depth].in_right = true;
            mz->depth++;
            cur_base = mid;
            cur = right;
        }
    }

    mz->leaf_id = cur;
    mz->leaf_offset = (uint64_t)cur_base;
    mz->leaf_span = (uint64_t)arena->nodes[cur].span;
}

/* ---------------- Dynamic Buffers inside SieveCursor ---------------- */

static DagStatus sc_record_disc_prime(SieveCursor *sc, uint64_t p) {
    if (sc->disc_count >= sc->disc_cap) {
        size_t ncap = sc->disc_cap == 0 ? 64 : sc->disc_cap * 2;
        uint64_t *np = (uint64_t *)dag_malloc(sc->arena, ncap * sizeof(uint64_t));
        if (np == NULL) {
            return DAG_ERR_OOM;
        }
        if (sc->disc_count > 0) {
            memcpy(np, sc->disc_primes, sc->disc_count * sizeof(uint64_t));
        }
        dag_free_mem(sc->disc_primes);
        sc->disc_primes = np;
        sc->disc_cap = ncap;
    }
    sc->disc_primes[sc->disc_count++] = p;
    return DAG_OK;
}

static DagStatus sc_alloc_promise(SieveCursor *sc, uint64_t prime, u128 first_hit, PromiseId *out_pid) {
    if (sc->promise_count + 1 >= sc->promise_cap) {
        size_t ncap = sc->promise_cap == 0 ? 64 : sc->promise_cap * 2;
        SievePromise *np = (SievePromise *)dag_malloc(sc->arena, ncap * sizeof(SievePromise));
        if (np == NULL) {
            return DAG_ERR_OOM;
        }
        if (sc->promise_cap > 0) {
            memcpy(np, sc->promises, (sc->promise_count + 1) * sizeof(SievePromise));
        } else {
            memset(&np[0], 0, sizeof(SievePromise));
        }
        dag_free_mem(sc->promises);
        sc->promises = np;
        sc->promise_cap = ncap;
    }
    PromiseId pid = (PromiseId)(++sc->promise_count);
    SievePromise *pr = &sc->promises[pid];
    memset(pr, 0, sizeof(*pr));
    pr->prime = prime;
    pr->next_hit = first_hit;
    pr->is_template_prime = false;
    pr->mul_mode = MUL_SIEVE_SEALED;
    pr->next_link = PROMISE_NONE;
    *out_pid = pid;
    return DAG_OK;
}

static bool sc_find_sealed_sieve_segment(
    const SieveCursor *sc,
    uint64_t           pos,
    NodeId            *out_seg_root,
    uint64_t          *out_seg_base
) {
    for (size_t d = 0; d < sc->depth; d++) {
        const ZipFrame *f = &sc->frames[d];
        if (f->in_right && (u128)pos >= f->start && (u128)pos < f->mid) {
            *out_seg_root = f->done_left_sieve;
            *out_seg_base = (uint64_t)f->start;
            return true;
        }
    }
    return false;
}

/* Lazily builds/updates the persistent pre-p DAG D_{<p} over [0 .. limit_n / p]
 * when an intermediate prime p <= n^{1/3} reaches multiplier m = p^2. */
static DagStatus sc_prepare_pre_p_dag(SieveCursor *sc, uint64_t p, NodeId *out_root) {
    u128 need_len = (u128)(sc->limit_n / p) + (u128)1;

    if (sc->pre_dag_root == DAG_EMPTY_ID) {
        size_t widx = sc->wheel_count - 1;
        NodeId wroot = sc->wheel_roots[widx];
        u128 wper = sc->wheel_periods[widx];
        uint64_t wprime = sc->wheel_primes[widx];

        uint64_t reps = (uint64_t)((need_len + wper - (u128)1) / wper);
        if (reps == 0) reps = 1;

        NodeId rep = DAG_EMPTY_ID;
        DagStatus st = dag_repeat(sc->arena, wroot, reps, &rep);
        if (st != DAG_OK) {
            return st;
        }
        st = dag_crop_prefix(sc->arena, rep, need_len, &sc->pre_dag_root);
        if (st != DAG_OK) {
            return st;
        }
        sc->pre_dag_disc_idx = 0;
        while (sc->pre_dag_disc_idx < sc->disc_count &&
               sc->disc_primes[sc->pre_dag_disc_idx] <= wprime) {
            sc->pre_dag_disc_idx++;
        }
    } else {
        DagStatus st = dag_crop_prefix(sc->arena, sc->pre_dag_root, need_len, &sc->pre_dag_root);
        if (st != DAG_OK) {
            return st;
        }
    }

    while (sc->pre_dag_disc_idx < sc->disc_count &&
           sc->disc_primes[sc->pre_dag_disc_idx] < p) {
        uint64_t q = sc->disc_primes[sc->pre_dag_disc_idx];
        NodeId updated = DAG_EMPTY_ID;
        DagStatus st = dag_apply_periodic_promise(
            sc->arena, sc->pre_dag_root, q, (u128)0, &updated, NULL);
        if (st != DAG_OK) {
            return st;
        }
        sc->pre_dag_root = updated;
        sc->pre_dag_disc_idx++;
    }

    *out_root = sc->pre_dag_root;
    return DAG_OK;
}

static DagStatus sc_switch_promise_to_wheel(SieveCursor *sc, PromiseId pid, NodeId wheel_root, u128 wheel_period) {
    SievePromise *pr = &sc->promises[pid];
    uint64_t p = pr->prime;
    uint64_t target_m = (uint64_t)(pr->next_hit / (u128)p);
    uint64_t wp64 = (uint64_t)wheel_period;
    uint64_t cycle_base = (target_m / wp64) * wp64;

    pr->mul_mode = MUL_WHEEL_PERIODIC;
    mul_zipper_seek(sc->arena, &pr->mz, wheel_root, cycle_base, target_m);
    if (pr->mz.leaf_id != DAG_ZERO_ID) {
        while (true) {
            if (!mul_zipper_step_leaf(sc->arena, &pr->mz)) {
                pr->mz.root_base += wp64;
                if (sc->arena->faults.fault_phase_wrap_off_by_one) {
                    pr->mz.root_base += 1;
                }
                mul_zipper_seek(sc->arena, &pr->mz, wheel_root, pr->mz.root_base, pr->mz.root_base);
            }
            if (pr->mz.leaf_id == DAG_ZERO_ID) {
                break;
            }
        }
    }
    u128 m = (u128)pr->mz.root_base + (u128)pr->mz.leaf_offset;
    pr->next_hit = (u128)p * m;
    return DAG_OK;
}

/* Advances promise `pid` past `min_val` exclusively through unmarked 0 multipliers in the DAG. */
static DagStatus sc_advance_promise(SieveCursor *sc, PromiseId pid, u128 min_val) {
    SievePromise *pr = &sc->promises[pid];
    uint64_t p = pr->prime;

    while (pr->next_hit <= min_val) {
        if (pr->mul_mode == MUL_WHEEL_PERIODIC) {
            uint64_t wp64 = (uint64_t)sc->arena->nodes[pr->mz.root].span;
            while (true) {
                if (!mul_zipper_step_leaf(sc->arena, &pr->mz)) {
                    pr->mz.root_base += wp64;
                    if (sc->arena->faults.fault_phase_wrap_off_by_one) {
                        pr->mz.root_base += 1;
                    }
                    mul_zipper_seek(sc->arena, &pr->mz, pr->mz.root, pr->mz.root_base, pr->mz.root_base);
                }
                if (pr->mz.leaf_id == DAG_ZERO_ID) {
                    break;
                }
            }
            u128 m = (u128)pr->mz.root_base + (u128)pr->mz.leaf_offset;
            pr->next_hit = (u128)p * m;
        } else if (pr->mul_mode == MUL_SIEVE_SEALED) {
            u128 p2 = (u128)p * (u128)p;
            if (pr->mz.root == DAG_EMPTY_ID) {
                NodeId seg_root = DAG_EMPTY_ID;
                uint64_t seg_base = 0;
                if (!sc_find_sealed_sieve_segment(sc, p, &seg_root, &seg_base)) {
                    return DAG_ERR_INVALID;
                }
                mul_zipper_seek(sc->arena, &pr->mz, seg_root, seg_base, p);
            }

            bool switched_to_pre = false;
            while (true) {
                if (!mul_zipper_step_leaf(sc->arena, &pr->mz)) {
                    uint64_t next_pos = pr->mz.root_base + (uint64_t)sc->arena->nodes[pr->mz.root].span;
                    if ((u128)next_pos >= p2) {
                        switched_to_pre = true;
                        break;
                    }
                    NodeId seg_root = DAG_EMPTY_ID;
                    uint64_t seg_base = 0;
                    if (!sc_find_sealed_sieve_segment(sc, next_pos, &seg_root, &seg_base)) {
                        pr->next_hit = (u128)sc->limit_n + (u128)1;
                        return DAG_OK;
                    }
                    mul_zipper_seek(sc->arena, &pr->mz, seg_root, seg_base, next_pos);
                }
                if (pr->mz.leaf_id == DAG_ZERO_ID) {
                    u128 cand_m = (u128)pr->mz.root_base + (u128)pr->mz.leaf_offset;
                    if (cand_m >= p2) {
                        switched_to_pre = true;
                    }
                    break;
                }
            }

            if (switched_to_pre) {
                if (p2 * (u128)p > (u128)sc->limit_n) {
                    pr->next_hit = (u128)sc->limit_n + (u128)1;
                    return DAG_OK;
                }
                NodeId pre_root = DAG_EMPTY_ID;
                DagStatus st = sc_prepare_pre_p_dag(sc, p, &pre_root);
                if (st != DAG_OK) {
                    return st;
                }
                pr->mul_mode = MUL_PRE_P_DAG;
                mul_zipper_seek(sc->arena, &pr->mz, pre_root, 0, (uint64_t)p2);
                while (pr->mz.leaf_id != DAG_ZERO_ID) {
                    if (!mul_zipper_step_leaf(sc->arena, &pr->mz)) {
                        pr->next_hit = (u128)sc->limit_n + (u128)1;
                        return DAG_OK;
                    }
                }
                u128 m = (u128)pr->mz.leaf_offset;
                pr->next_hit = (u128)p * m;
            } else {
                u128 m = (u128)pr->mz.root_base + (u128)pr->mz.leaf_offset;
                pr->next_hit = (u128)p * m;
            }
        } else { /* MUL_PRE_P_DAG */
            while (true) {
                if (!mul_zipper_step_leaf(sc->arena, &pr->mz)) {
                    pr->next_hit = (u128)sc->limit_n + (u128)1;
                    return DAG_OK;
                }
                if (pr->mz.leaf_id == DAG_ZERO_ID) {
                    break;
                }
            }
            u128 m = (u128)pr->mz.leaf_offset;
            pr->next_hit = (u128)p * m;
        }
    }
    return DAG_OK;
}

/* ---------------- Main Zipper Descent & Leaf Evaluation ---------------- */

static PromiseId concat_promise_lists(SieveCursor *sc, PromiseId a, PromiseId b) {
    if (a == PROMISE_NONE) return b;
    if (b == PROMISE_NONE) return a;
    PromiseId cur = a;
    while (sc->promises[cur].next_link != PROMISE_NONE) {
        cur = sc->promises[cur].next_link;
    }
    sc->promises[cur].next_link = b;
    return a;
}

static DagStatus sc_descend_to_leaf(
    SieveCursor *sc,
    NodeId       sub_id,
    u128         c_start,
    PromiseId    incoming
) {
    NodeId cur = sub_id;
    u128 start = c_start;

    while (sc->arena->nodes[cur].kind == DAG_NODE_BRANCH) {
        sc->arena->stats.zipper_steps_down++;
        const DagNode *nd = &sc->arena->nodes[cur];
        NodeId left = nd->left;
        NodeId right = nd->right;
        u128 lspan = sc->arena->nodes[left].span;
        u128 mid = start + lspan;
        u128 end = start + nd->span;

        ZipFrame *f = &sc->frames[sc->depth];
        f->orig_branch = cur;
        f->orig_left = left;
        f->orig_right = right;
        f->start = start;
        f->mid = mid;
        f->end = end;
        f->in_right = false;
        f->right_forced = false;
        f->done_left_sieve = DAG_EMPTY_ID;
        f->done_left_tmpl = DAG_EMPTY_ID;
        f->tmpl_phase_valid = false;
        f->tmpl_entry_phase = 0;
        f->waiting_head = PROMISE_NONE;
        f->rising_head = PROMISE_NONE;

        PromiseId left_in = PROMISE_NONE;
        PromiseId pcur = incoming;
        while (pcur != PROMISE_NONE) {
            sc->arena->stats.promise_frame_ops++;
            SievePromise *pr = &sc->promises[pcur];
            PromiseId nxt = pr->next_link;

            if (sc->building_template && pr->is_template_prime && pr->next_hit >= start) {
                u128 ph = pr->next_hit - start;
                if (ph < (u128)pr->prime) {
                    f->tmpl_phase_valid = true;
                    f->tmpl_entry_phase = ph;
                }
            }

            if (pr->next_hit < mid) {
                pr->next_link = left_in;
                left_in = pcur;
            } else if (pr->next_hit < end) {
                sc->arena->stats.promise_branch_skips++;
                pr->next_link = f->waiting_head;
                f->waiting_head = pcur;
            } else {
                sc->arena->stats.promise_branch_skips++;
                pr->next_link = f->rising_head;
                f->rising_head = pcur;
            }
            pcur = nxt;
        }

        sc->depth++;
        cur = left;
        incoming = left_in;
    }

    const DagNode *lnd = &sc->arena->nodes[cur];
    u128 lspan = lnd->span;
    sc->leaf_start = start;
    sc->leaf_end = start + lspan;
    sc->leaf_done_promises = PROMISE_NONE;

    if (lnd->kind == DAG_NODE_ONE) {
        sc->leaf_sieve = cur;
        sc->leaf_tmpl = cur;
        sc->leaf_is_prime = false;

        PromiseId pcur = incoming;
        while (pcur != PROMISE_NONE) {
            PromiseId nxt = sc->promises[pcur].next_link;
            sc->arena->stats.promise_marked_hits++;
            DagStatus st = sc_advance_promise(sc, pcur, sc->leaf_end - (u128)1);
            if (st != DAG_OK) {
                return st;
            }
            sc->promises[pcur].next_link = sc->leaf_done_promises;
            sc->leaf_done_promises = pcur;
            pcur = nxt;
        }
        return DAG_OK;
    }

    /* DAG_NODE_ZERO (span == 1 at `start`) */
    if (incoming == PROMISE_NONE) {
        sc->leaf_sieve = DAG_ZERO_ID;
        sc->leaf_tmpl = DAG_ZERO_ID;
        sc->leaf_is_prime = true;

        uint64_t p = (uint64_t)start;
        if (p <= sc->limit_n) {
            /* Record prime for wheel queue / pre-p DAG if needed (visits ZERO children) */
            if (p <= 64 || (u128)p * (u128)p * (u128)p <= (u128)sc->limit_n) {
                DagStatus st = sc_record_disc_prime(sc, p);
                if (st != DAG_OK) {
                    return st;
                }
            }
            /* Attach lazy skip-counting promise if p >= 5 and p^2 <= limit_n (visits ZERO children) */
            if (p >= 5 && (u128)p * (u128)p <= (u128)sc->limit_n) {
                PromiseId pid = PROMISE_NONE;
                DagStatus st = sc_alloc_promise(sc, p, (u128)p * (u128)p, &pid);
                if (st != DAG_OK) {
                    return st;
                }
                sc->promises[pid].next_link = sc->leaf_done_promises;
                sc->leaf_done_promises = pid;
            }
        }
        return DAG_OK;
    }

    /* Hit by >= 1 active promise: flip 0 -> 1 */
    sc->arena->stats.zero_to_one_flips++;
    sc->leaf_sieve = DAG_ONE1_ID;
    sc->leaf_is_prime = false;

    bool hit_by_tmpl = false;
    PromiseId pcur = incoming;
    while (pcur != PROMISE_NONE) {
        PromiseId nxt = sc->promises[pcur].next_link;
        if (sc->promises[pcur].is_template_prime || sc->arena->faults.fault_leak_early_squares) {
            hit_by_tmpl = true;
        }
        DagStatus st = sc_advance_promise(sc, pcur, sc->leaf_end - (u128)1);
        if (st != DAG_OK) {
            return st;
        }
        sc->promises[pcur].next_link = sc->leaf_done_promises;
        sc->leaf_done_promises = pcur;
        pcur = nxt;
    }

    sc->leaf_tmpl = (sc->building_template && hit_by_tmpl) ? DAG_ONE1_ID : DAG_ZERO_ID;
    return DAG_OK;
}

static DagStatus sc_resolve_left_tmpl(SieveCursor *sc, NodeId raw_id, NodeId *out_id) {
    if (raw_id != DEFERRED_COPY0_TMPL) {
        *out_id = raw_id;
        return DAG_OK;
    }
    return dag_apply_periodic_promise(
        sc->arena,
        sc->deferred_copy0_wheel,
        sc->deferred_copy0_prime,
        (u128)0,
        out_id,
        NULL
    );
}

/* Extends completed wheel `prev_wheel` (period `M_prev`) across `next_p` copies at x = M_prev,
 * visiting ZERO children inside `prev_wheel`. */
static DagStatus sc_extend_wheel_at_boundary(
    SieveCursor *sc,
    NodeId       prev_wheel,
    u128         m_prev,
    NodeId       done_sieve_prefix,
    PromiseId    rising_promises
) {
    /* Retire previous wheel prime's promise permanently (all its multiples are baked into prev_wheel) */
    PromiseId filtered = PROMISE_NONE;
    PromiseId pcur = rising_promises;
    while (pcur != PROMISE_NONE) {
        PromiseId nxt = sc->promises[pcur].next_link;
        if (pcur != sc->active_wheel_pid) {
            sc->promises[pcur].next_link = filtered;
            filtered = pcur;
        }
        pcur = nxt;
    }
    sc->active_wheel_pid = PROMISE_NONE;

    uint64_t next_p = sc->disc_primes[sc->next_wheel_disc_idx++];
    u128 m_next = m_prev * (u128)next_p;

    sc->building_template = (m_next <= (u128)sc->limit_n);
    sc->active_wheel_prime = next_p;
    sc->deferred_copy0_wheel = prev_wheel;
    sc->deferred_copy0_prime = next_p;

    /* Find `next_p`'s promise (if p^2 <= limit_n) and switch it to MUL_WHEEL_PERIODIC on prev_wheel */
    PromiseId cur_p = filtered;
    while (cur_p != PROMISE_NONE) {
        if (sc->promises[cur_p].prime == next_p) {
            sc->active_wheel_pid = cur_p;
            sc->promises[cur_p].is_template_prime = true;
            DagStatus st = sc_switch_promise_to_wheel(sc, cur_p, prev_wheel, m_prev);
            if (st != DAG_OK) {
                return st;
            }
            break;
        }
        cur_p = sc->promises[cur_p].next_link;
    }

    uint64_t nodes_before = sc->arena->stats.zipper_steps_down;
    NodeId rep_root = DAG_EMPTY_ID;
    DagStatus st = dag_repeat(sc->arena, prev_wheel, next_p, &rep_root);
    if (st != DAG_OK) {
        return st;
    }
    sc->arena->stats.children_visited_on_discover_or_extend +=
        (sc->arena->stats.zipper_steps_down - nodes_before);

    /* Open only the top repetition spine frames down to Copy 0 (0 children of prev_wheel visited) */
    sc->depth = 0;
    NodeId cur = rep_root;
    while (cur != prev_wheel) {
        const DagNode *nd = &sc->arena->nodes[cur];
        if (nd->kind != DAG_NODE_BRANCH || sc->depth >= 127) {
            return DAG_ERR_INVALID;
        }
        ZipFrame *f = &sc->frames[sc->depth++];
        f->orig_branch = cur;
        f->orig_left = nd->left;
        f->orig_right = nd->right;
        f->start = (u128)0;
        f->mid = sc->arena->nodes[nd->left].span;
        f->end = nd->span;
        f->in_right = false;
        f->right_forced = false;
        f->done_left_sieve = DAG_EMPTY_ID;
        f->done_left_tmpl = DAG_EMPTY_ID;
        f->tmpl_phase_valid = false;
        f->tmpl_entry_phase = 0;
        f->waiting_head = PROMISE_NONE;
        f->rising_head = PROMISE_NONE;
        cur = nd->left;
    }

    /* Route active promises (all have next_hit >= m_prev) across the opened left-spine frames */
    PromiseId pass_down = filtered;
    for (size_t d = 0; d + 1 < sc->depth; d++) {
        ZipFrame *f = &sc->frames[d];
        PromiseId next_down = PROMISE_NONE;
        PromiseId it = pass_down;
        while (it != PROMISE_NONE) {
            sc->arena->stats.promise_frame_ops++;
            PromiseId nxt = sc->promises[it].next_link;
            u128 hit = sc->promises[it].next_hit;
            if (hit < f->mid) {
                sc->promises[it].next_link = next_down;
                next_down = it;
            } else if (hit < f->end) {
                sc->arena->stats.promise_branch_skips++;
                sc->promises[it].next_link = f->waiting_head;
                f->waiting_head = it;
            } else {
                sc->arena->stats.promise_branch_skips++;
                sc->promises[it].next_link = f->rising_head;
                f->rising_head = it;
            }
            it = nxt;
        }
        pass_down = next_down;
    }

    /* Bottom spine frame `frames[depth - 1]` has Copy 0 as left child and Copy 1 subtree as right */
    ZipFrame *bot = &sc->frames[sc->depth - 1];
    bot->in_right = true;
    bot->right_forced = true;
    bot->done_left_sieve = done_sieve_prefix;
    bot->done_left_tmpl = sc->building_template ? DEFERRED_COPY0_TMPL : DAG_EMPTY_ID;

    PromiseId right_in = PROMISE_NONE;
    PromiseId it = pass_down;
    while (it != PROMISE_NONE) {
        sc->arena->stats.promise_frame_ops++;
        PromiseId nxt = sc->promises[it].next_link;
        if (sc->promises[it].next_hit < bot->end) {
            sc->promises[it].next_link = right_in;
            right_in = it;
        } else {
            sc->arena->stats.promise_branch_skips++;
            sc->promises[it].next_link = bot->rising_head;
            bot->rising_head = it;
        }
        it = nxt;
    }

    sc->arena->stats.zipper_steps_sideways++;
    return sc_descend_to_leaf(sc, bot->orig_right, bot->mid, right_in);
}

static DagStatus sc_advance_leaf(SieveCursor *sc) {
    /* Bootstrap transition from x = 3 into G_6's Copy 2 (4..5) */
    if (sc->in_bootstrap_2_3 && sc->leaf_start == (u128)3) {
        sc->in_bootstrap_2_3 = false;
        NodeId g2 = sc->wheel_roots[0];
        NodeId one2 = DAG_EMPTY_ID;
        DagStatus st = dag_intern_one(sc->arena, (u128)2, &one2);
        if (st != DAG_OK) return st;
        NodeId z2 = DAG_EMPTY_ID;
        st = dag_seam_join(sc->arena, DAG_ZERO_ID, DAG_ZERO_ID, &z2);
        if (st != DAG_OK) return st;

        /* Build G_2 repeated 3 times (0..5): Branch(Copy0[0..2], Branch(Copy1[2..4], Copy2[4..6])) */
        NodeId rep3 = DAG_EMPTY_ID;
        st = dag_repeat(sc->arena, g2, 3, &rep3);
        if (st != DAG_OK) return st;
        NodeId right_2_6 = sc->arena->nodes[rep3].right;

        sc->building_template = ((u128)6 <= (u128)sc->limit_n);
        sc->active_wheel_prime = 3;
        sc->active_wheel_pid = PROMISE_NONE;

        sc->depth = 2;
        /* Frame 0: [0..6), Copy 0 = [0..2) completed (`one2` in sieve, `g2` in tmpl) */
        sc->frames[0].orig_branch = rep3;
        sc->frames[0].orig_left = g2;
        sc->frames[0].orig_right = right_2_6;
        sc->frames[0].start = 0;
        sc->frames[0].mid = 2;
        sc->frames[0].end = 6;
        sc->frames[0].in_right = true;
        sc->frames[0].right_forced = true;
        sc->frames[0].done_left_sieve = one2;
        sc->frames[0].done_left_tmpl = g2;
        sc->frames[0].tmpl_phase_valid = false;
        sc->frames[0].waiting_head = PROMISE_NONE;
        sc->frames[0].rising_head = PROMISE_NONE;

        /* Frame 1: [2..6), Copy 1 = [2..4) completed (`z2` in sieve, `one2` in tmpl since 3 marked) */
        sc->frames[1].orig_branch = right_2_6;
        sc->frames[1].orig_left = g2;
        sc->frames[1].orig_right = g2;
        sc->frames[1].start = 2;
        sc->frames[1].mid = 4;
        sc->frames[1].end = 6;
        sc->frames[1].in_right = true;
        sc->frames[1].right_forced = true;
        sc->frames[1].done_left_sieve = sc->arena->faults.fault_phase_wrap_off_by_one
                                        ? DAG_EMPTY_ID : z2;
        if (sc->arena->faults.fault_phase_wrap_off_by_one) {
            /* Inject off-by-one wrap across Copy 0 -> Copy 1 boundary */
            NodeId faulty_c1 = DAG_EMPTY_ID;
            st = dag_seam_join(sc->arena, DAG_ONE1_ID, DAG_ZERO_ID, &faulty_c1);
            if (st != DAG_OK) return st;
            sc->frames[1].done_left_tmpl = faulty_c1;
            sc->frames[1].done_left_sieve = z2;
        } else {
            sc->frames[1].done_left_tmpl = one2;
        }
        sc->frames[1].tmpl_phase_valid = false;
        sc->frames[1].waiting_head = PROMISE_NONE;
        sc->frames[1].rising_head = PROMISE_NONE;

        sc->next_wheel_disc_idx = 2; /* index of prime 5 once discovered at x=5 */
        sc->arena->stats.zipper_steps_sideways++;
        return sc_descend_to_leaf(sc, g2, (u128)4, sc->leaf_done_promises);
    }

    NodeId cur_sieve = sc->leaf_sieve;
    NodeId cur_tmpl = sc->leaf_tmpl;
    PromiseId rising = sc->leaf_done_promises;
    sc->leaf_done_promises = PROMISE_NONE;

    while (sc->depth > 0 && sc->frames[sc->depth - 1].in_right) {
        ZipFrame *f = &sc->frames[sc->depth - 1];
        sc->arena->stats.zipper_steps_up++;

        /* Seal sieve branch */
        if (f->done_left_sieve == f->orig_left && cur_sieve == f->orig_right) {
            sc->arena->stats.unmodified_branch_exits++;
            cur_sieve = f->orig_branch;
        } else {
            sc->arena->stats.branch_clones++;
            DagStatus st = dag_seam_join(sc->arena, f->done_left_sieve, cur_sieve, &cur_sieve);
            if (st != DAG_OK) return st;
        }

        /* Seal template branch if active */
        if (sc->building_template) {
            NodeId cached_tmpl = DAG_EMPTY_ID;
            if (!sc->arena->faults.fault_leak_early_squares &&
                f->done_left_tmpl != DEFERRED_COPY0_TMPL &&
                f->tmpl_phase_valid &&
                dag_memo_get(sc->arena, f->orig_branch, sc->active_wheel_prime,
                             (uint64_t)f->tmpl_entry_phase, &cached_tmpl)) {
                cur_tmpl = cached_tmpl;
            } else {
                NodeId left_t = DAG_EMPTY_ID;
                DagStatus st = sc_resolve_left_tmpl(sc, f->done_left_tmpl, &left_t);
                if (st != DAG_OK) return st;

                if (left_t == f->orig_left && cur_tmpl == f->orig_right) {
                    cur_tmpl = f->orig_branch;
                } else {
                    st = dag_seam_join(sc->arena, left_t, cur_tmpl, &cur_tmpl);
                    if (st != DAG_OK) return st;
                }
                if (!sc->arena->faults.fault_leak_early_squares && f->tmpl_phase_valid) {
                    st = dag_memo_put(sc->arena, f->orig_branch, sc->active_wheel_prime,
                                      (uint64_t)f->tmpl_entry_phase, cur_tmpl);
                    if (st != DAG_OK) return st;
                }
            }
        }

        rising = concat_promise_lists(sc, f->rising_head, rising);
        sc->depth--;
    }

    if (sc->depth > 0) {
        /* Step sideways from completed left child into unforced right child */
        ZipFrame *f = &sc->frames[sc->depth - 1];
        sc->arena->stats.zipper_steps_sideways++;
        f->done_left_sieve = cur_sieve;
        f->done_left_tmpl = cur_tmpl;
        f->in_right = true;
        f->right_forced = true;

        PromiseId pool = concat_promise_lists(sc, f->waiting_head, rising);
        f->waiting_head = PROMISE_NONE;

        PromiseId right_in = PROMISE_NONE;
        PromiseId it = pool;
        while (it != PROMISE_NONE) {
            sc->arena->stats.promise_frame_ops++;
            PromiseId nxt = sc->promises[it].next_link;
            if (sc->promises[it].next_hit < f->end) {
                sc->promises[it].next_link = right_in;
                right_in = it;
            } else {
                sc->arena->stats.promise_branch_skips++;
                sc->promises[it].next_link = f->rising_head;
                f->rising_head = it;
            }
            it = nxt;
        }
        return sc_descend_to_leaf(sc, f->orig_right, f->mid, right_in);
    }

    /* depth == 0: Full wheel period M_k completed! */
    u128 completed_period = sc->leaf_end;
    if (sc->building_template && sc->wheel_count < 32) {
        sc->wheel_primes[sc->wheel_count] = sc->active_wheel_prime;
        sc->wheel_periods[sc->wheel_count] = completed_period;
        sc->wheel_roots[sc->wheel_count] = cur_tmpl;
        sc->wheel_count++;
    }

    if (completed_period > (u128)sc->limit_n) {
        sc->finished = true;
        return DAG_OK;
    }

    NodeId latest_wheel = sc->wheel_roots[sc->wheel_count - 1];
    return sc_extend_wheel_at_boundary(sc, latest_wheel, completed_period, cur_sieve, rising);
}

/* ---------------- Public Cursor & Sieve Functions ---------------- */

DagStatus sieve_cursor_init(SieveCursor *sc, DagArena *arena, uint64_t limit_n) {
    memset(sc, 0, sizeof(*sc));
    sc->arena = arena;
    sc->limit_n = limit_n;

    /* Record completed wheel G_2 = Branch(One(1), Zero) over 0..1 */
    NodeId g2 = DAG_EMPTY_ID;
    DagStatus st = dag_seam_join(arena, DAG_ONE1_ID, DAG_ZERO_ID, &g2);
    if (st != DAG_OK) return st;

    sc->wheel_primes[0] = 2;
    sc->wheel_periods[0] = (u128)2;
    sc->wheel_roots[0] = g2;
    sc->wheel_count = 1;

    if (limit_n < 2) {
        sc->finished = true;
        return DAG_OK;
    }

    /* Set up initial frame covering [0..4): left=[0..2) One(2), right=[2..4) Branch(Zero, Zero) */
    NodeId one2 = DAG_EMPTY_ID;
    st = dag_intern_one(arena, (u128)2, &one2);
    if (st != DAG_OK) return st;

    NodeId z2 = DAG_EMPTY_ID;
    st = dag_seam_join(arena, DAG_ZERO_ID, DAG_ZERO_ID, &z2);
    if (st != DAG_OK) return st;

    NodeId root04 = DAG_EMPTY_ID;
    st = dag_seam_join(arena, one2, z2, &root04);
    if (st != DAG_OK) return st;

    sc->depth = 1;
    sc->frames[0].orig_branch = root04;
    sc->frames[0].orig_left = one2;
    sc->frames[0].orig_right = z2;
    sc->frames[0].start = 0;
    sc->frames[0].mid = 2;
    sc->frames[0].end = 4;
    sc->frames[0].in_right = true;
    sc->frames[0].right_forced = true;
    sc->frames[0].done_left_sieve = one2;
    sc->frames[0].done_left_tmpl = g2;
    sc->frames[0].waiting_head = PROMISE_NONE;
    sc->frames[0].rising_head = PROMISE_NONE;

    sc->in_bootstrap_2_3 = true;
    sc->building_template = false;

    /* Descend to x = 2 (leaving x = 3 as an unforced right branch!) */
    return sc_descend_to_leaf(sc, z2, (u128)2, PROMISE_NONE);
}

void sieve_cursor_free(SieveCursor *sc) {
    if (sc == NULL) return;
    dag_free_mem(sc->disc_primes);
    dag_free_mem(sc->promises);
    sc->disc_primes = NULL;
    sc->promises = NULL;
    sc->disc_cap = 0;
    sc->promise_cap = 0;
}

DagStatus sieve_cursor_step_one(
    SieveCursor *sc,
    uint64_t    *out_x,
    bool        *out_is_prime,
    bool        *out_done
) {
    if (sc->finished) {
        *out_done = true;
        return DAG_OK;
    }

    if (!sc->started) {
        sc->started = true;
        sc->step_x = (uint64_t)sc->leaf_start;
    } else {
        if (sc->step_x >= sc->limit_n) {
            sc->finished = true;
            *out_done = true;
            return DAG_OK;
        }
        uint64_t next_x = sc->step_x + 1;
        if ((u128)next_x >= sc->leaf_end) {
            DagStatus st = sc_advance_leaf(sc);
            if (st != DAG_OK) return st;
            if (sc->finished) {
                *out_done = true;
                return DAG_OK;
            }
        }
        sc->step_x = next_x;
    }

    *out_x = sc->step_x;
    *out_is_prime = sc->leaf_is_prime;
    *out_done = false;
    return DAG_OK;
}

DagStatus sieve_cursor_materialize_prefix(SieveCursor *sc, NodeId *out_prefix_root) {
    if (sc->limit_n == 0) {
        *out_prefix_root = DAG_ONE1_ID;
        return DAG_OK;
    }
    if (sc->limit_n == 1 && !sc->started) {
        return dag_intern_one(sc->arena, (u128)2, out_prefix_root);
    }

    u128 target_x = sc->started ? (u128)sc->step_x : (u128)sc->limit_n;
    if (target_x >= sc->leaf_end) {
        target_x = sc->leaf_end - (u128)1;
    }

    NodeId cur = DAG_EMPTY_ID;
    if (sc->leaf_sieve == DAG_ZERO_ID) {
        cur = DAG_ZERO_ID;
    } else {
        u128 cropped_w = target_x - sc->leaf_start + (u128)1;
        DagStatus st = dag_intern_one(sc->arena, cropped_w, &cur);
        if (st != DAG_OK) return st;
    }

    for (size_t d = sc->depth; d > 0; d--) {
        const ZipFrame *f = &sc->frames[d - 1];
        if (f->in_right) {
            DagStatus st = dag_seam_join(sc->arena, f->done_left_sieve, cur, &cur);
            if (st != DAG_OK) return st;
        }
    }

    *out_prefix_root = cur;
    return DAG_OK;
}

void sieve_cursor_audit_right_branches(
    const SieveCursor *sc,
    size_t            *out_unforced_right_frames,
    bool              *out_all_unforced_clean
) {
    size_t count = 0;
    bool clean = true;
    for (size_t d = 0; d < sc->depth; d++) {
        const ZipFrame *f = &sc->frames[d];
        if (!f->in_right) {
            count++;
            if (f->right_forced) {
                clean = false;
            }
            if (sc->arena->nodes[f->orig_branch].right != f->orig_right) {
                clean = false;
            }
        }
    }
    *out_unforced_right_frames = count;
    *out_all_unforced_clean = clean;
}

DagStatus sieve_run(
    DagArena     *arena,
    uint64_t      limit_n,
    SievePrimeFn  on_prime,
    void         *cb_ctx,
    SieveResult  *out_result
) {
    memset(out_result, 0, sizeof(*out_result));
    out_result->fnv1a_hash = oracle_fnv1a_init();

    SieveCursor sc;
    DagStatus st = sieve_cursor_init(&sc, arena, limit_n);
    if (st != DAG_OK) {
        sieve_cursor_free(&sc);
        return st;
    }

    if (limit_n < 2) {
        if (limit_n == 0) {
            out_result->final_sieve_root = DAG_ONE1_ID;
        } else {
            st = dag_intern_one(arena, (u128)2, &out_result->final_sieve_root);
        }
        memcpy(out_result->wheel_roots, sc.wheel_roots, sizeof(sc.wheel_roots));
        memcpy(out_result->wheel_primes, sc.wheel_primes, sizeof(sc.wheel_primes));
        memcpy(out_result->wheel_periods, sc.wheel_periods, sizeof(sc.wheel_periods));
        out_result->wheel_count = sc.wheel_count;
        sieve_cursor_free(&sc);
        return st;
    }

    /* Single continuous left-to-right leaf walk across [2 .. limit_n],
     * skipping merged One(w) composite deserts in O(1) per leaf. */
    while (!sc.finished && sc.leaf_start <= (u128)limit_n) {
        if (sc.leaf_is_prime) {
            uint64_t p = (uint64_t)sc.leaf_start;
            out_result->prime_count++;
            out_result->fnv1a_hash = oracle_fnv1a_step(out_result->fnv1a_hash, p);
            if (on_prime != NULL) {
                on_prime(p, cb_ctx);
            }
        }
        if (sc.leaf_end - (u128)1 >= (u128)limit_n) {
            sc.started = true;
            sc.step_x = limit_n;
            break;
        }
        st = sc_advance_leaf(&sc);
        if (st != DAG_OK) {
            sieve_cursor_free(&sc);
            return st;
        }
    }

    st = sieve_cursor_materialize_prefix(&sc, &out_result->final_sieve_root);
    if (st != DAG_OK) {
        sieve_cursor_free(&sc);
        return st;
    }

    memcpy(out_result->wheel_roots, sc.wheel_roots, sizeof(sc.wheel_roots));
    memcpy(out_result->wheel_primes, sc.wheel_primes, sizeof(sc.wheel_primes));
    memcpy(out_result->wheel_periods, sc.wheel_periods, sizeof(sc.wheel_periods));
    out_result->wheel_count = sc.wheel_count;

    sieve_cursor_free(&sc);
    return DAG_OK;
}
