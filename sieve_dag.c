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

/* ---------------- Unified Multi-Way / Binary ZipFrame Helpers ---------------- */

static inline NodeId zf_orig_child(const DagArena *arena, const ZipFrame *f, uint8_t q) {
    if (f->jump_idx == 0) {
        return (q == 0) ? f->bin_left : f->bin_right;
    }
    return arena->jumps[f->jump_idx].children[q];
}

static inline u128 zf_child_start(const DagArena *arena, const ZipFrame *f, uint8_t q) {
    if (q == 0) {
        return f->start;
    }
    if (f->jump_idx == 0) {
        return f->bin_mid;
    }
    return f->start + arena->jumps[f->jump_idx].cum_end[q - 1];
}

static inline u128 zf_child_end(const DagArena *arena, const ZipFrame *f, uint8_t q) {
    if (f->jump_idx == 0) {
        return (q == 0) ? f->bin_mid : f->end;
    }
    return f->start + arena->jumps[f->jump_idx].cum_end[q];
}

/* O(1) arithmetic child selection across equal-span / compressed upper branches */
static inline uint8_t zf_select_child(DagArena *arena, const ZipFrame *f, u128 hit_pos) {
    arena->stats.promise_frame_ops++;
    if (f->jump_idx == 0) {
        return (hit_pos < f->bin_mid) ? 0u : 1u;
    }
    const DagJumpDesc *jd = &arena->jumps[f->jump_idx];
    u128 local_off = hit_pos - f->start;
    u128 total_sp = f->end - f->start;

    /* Fast native 64-bit hardware division whenever span fits below 2^57 */
    if (total_sp <= (u128)(UINT64_MAX >> 7)) {
        uint64_t lo64 = (uint64_t)local_off;
        if (jd->equal_spans) {
            return (uint8_t)(lo64 / (uint64_t)jd->uniform_child_span);
        }
        uint8_t m = jd->fanout;
        uint64_t sp64 = (uint64_t)total_sp;
        size_t q = (size_t)((lo64 * (uint64_t)m) / sp64);
        if (q >= (size_t)m) {
            q = (size_t)(m - 1);
        }
        while (q + 1 < (size_t)m && lo64 >= (uint64_t)jd->cum_end[q]) {
            arena->stats.promise_frame_ops++;
            q++;
        }
        while (q > 0 && lo64 < (uint64_t)jd->cum_end[q - 1]) {
            arena->stats.promise_frame_ops++;
            q--;
        }
        return (uint8_t)q;
    }

    if (jd->equal_spans) {
        return (uint8_t)(local_off / jd->uniform_child_span);
    }
    uint8_t m = jd->fanout;
    size_t q = (size_t)((local_off * (u128)m) / total_sp);
    if (q >= (size_t)m) {
        q = (size_t)(m - 1);
    }
    while (q + 1 < (size_t)m && local_off >= jd->cum_end[q]) {
        arena->stats.promise_frame_ops++;
        q++;
    }
    while (q > 0 && local_off < jd->cum_end[q - 1]) {
        arena->stats.promise_frame_ops++;
        q--;
    }
    return (uint8_t)q;
}

static inline void zf_push_child_wait(SieveCursor *sc, ZipFrame *f, uint8_t q, PromiseId pid) {
    uint64_t bit = 1ULL << q;
    if ((f->wait_nonempty_mask & bit) == 0ULL) {
        f->child_wait[q] = PROMISE_NONE;
        f->wait_nonempty_mask |= bit;
    }
    sc->promises[pid].next_link = f->child_wait[q];
    f->child_wait[q] = pid;
}

static inline PromiseId zf_pop_child_wait(ZipFrame *f, uint8_t q) {
    uint64_t bit = 1ULL << q;
    if ((f->wait_nonempty_mask & bit) == 0ULL) {
        return PROMISE_NONE;
    }
    f->wait_nonempty_mask &= ~bit;
    return f->child_wait[q];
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
    u128 upos = (u128)pos;
    for (size_t d = 0; d < sc->depth; d++) {
        const ZipFrame *f = &sc->frames[d];
        if (f->cur_idx > 0) {
            u128 done_end = zf_child_end(sc->arena, f, (uint8_t)(f->cur_idx - 1));
            if (upos >= f->start && upos < done_end) {
                uint8_t q = zf_select_child(sc->arena, f, upos);
                *out_seg_root = f->done_sieve[q];
                *out_seg_base = (uint64_t)zf_child_start(sc->arena, f, q);
                return true;
            }
        }
    }
    return false;
}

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
        } else {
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

/* ---------------- Main Zipper Descent & Multi-Way Sealing ---------------- */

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
        if (sc->depth + 1 >= sc->frame_cap) {
            return DAG_ERR_INVALID;
        }

        uint32_t jidx = 0;
        DagStatus st = dag_get_or_build_jump(sc->arena, cur, sc->jump_depth, &jidx);
        if (st != DAG_OK) {
            return st;
        }

        sc->arena->stats.zipper_steps_down++;
        const DagNode *nd = &sc->arena->nodes[cur];
        u128 span = nd->span;

        ZipFrame *f = &sc->frames[sc->depth];
        f->orig_branch = cur;
        f->jump_idx = jidx;
        f->cur_idx = 0;
        f->sieve_modified = false;
        f->tmpl_modified = false;
        f->forced_mask = 1ULL; /* only child 0 is entered now; 1..fanout-1 remain unforced! */
        f->start = start;
        f->end = start + span;
        f->tmpl_phase_valid = false;
        f->tmpl_entry_phase = 0;
        f->wait_nonempty_mask = 0ULL;
        f->rising_head = PROMISE_NONE;

        NodeId first_child = DAG_EMPTY_ID;
        if (jidx == 0) {
            f->fanout = 2;
            f->bin_left = nd->left;
            f->bin_right = nd->right;
            f->bin_mid = start + sc->arena->nodes[nd->left].span;
            first_child = nd->left;
        } else {
            const DagJumpDesc *jd = &sc->arena->jumps[jidx];
            f->fanout = jd->fanout;
            f->bin_left = DAG_EMPTY_ID;
            f->bin_right = DAG_EMPTY_ID;
            f->bin_mid = 0;
            first_child = jd->children[0];
        }

        PromiseId child0_in = PROMISE_NONE;
        PromiseId pcur = incoming;
        while (pcur != PROMISE_NONE) {
            SievePromise *pr = &sc->promises[pcur];
            PromiseId nxt = pr->next_link;

            if (sc->building_template && pr->is_template_prime && pr->next_hit >= start) {
                u128 ph = pr->next_hit - start;
                if (ph < (u128)pr->prime) {
                    f->tmpl_phase_valid = true;
                    f->tmpl_entry_phase = ph;
                }
            }

            if (pr->next_hit >= f->end) {
                sc->arena->stats.promise_frame_ops++;
                sc->arena->stats.promise_branch_skips++;
                pr->next_link = f->rising_head;
                f->rising_head = pcur;
            } else {
                uint8_t q = zf_select_child(sc->arena, f, pr->next_hit);
                if (q == 0) {
                    pr->next_link = child0_in;
                    child0_in = pcur;
                } else {
                    sc->arena->stats.promise_branch_skips++;
                    zf_push_child_wait(sc, f, q, pcur);
                }
            }
            pcur = nxt;
        }

        sc->depth++;
        cur = first_child;
        incoming = child0_in;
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

    if (incoming == PROMISE_NONE) {
        sc->leaf_sieve = DAG_ZERO_ID;
        sc->leaf_tmpl = DAG_ZERO_ID;
        sc->leaf_is_prime = true;

        uint64_t p = (uint64_t)start;
        if (p <= sc->limit_n) {
            if (p <= 64 || (u128)p * (u128)p * (u128)p <= (u128)sc->limit_n) {
                DagStatus st = sc_record_disc_prime(sc, p);
                if (st != DAG_OK) {
                    return st;
                }
            }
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

static DagStatus sc_resolve_tmpl_slot(SieveCursor *sc, NodeId raw_id, NodeId *out_id) {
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

static DagStatus sc_seal_frame_sieve(SieveCursor *sc, const ZipFrame *f, NodeId *out_sieve) {
    if (!f->sieve_modified) {
        sc->arena->stats.unmodified_branch_exits++;
        *out_sieve = f->orig_branch;
        return DAG_OK;
    }
    if (f->jump_idx == 0) {
        sc->arena->stats.branch_clones++;
        return dag_seam_join(sc->arena, f->done_sieve[0], f->done_sieve[1], out_sieve);
    }

    NodeId val[2 * DAG_MAX_FANOUT];
    for (uint8_t j = 0; j < f->fanout; j++) {
        val[j] = f->done_sieve[j];
    }
    uint8_t icnt = sc->arena->jumps[f->jump_idx].internal_count;
    for (uint8_t k = 0; k < icnt; k++) {
        DagJumpInternal in = sc->arena->jumps[f->jump_idx].internals[k];
        NodeId lv = val[in.left_ref];
        NodeId rv = val[in.right_ref];
        if (lv == in.orig_left && rv == in.orig_right) {
            sc->arena->stats.unmodified_branch_exits++;
            val[DAG_MAX_FANOUT + k] = in.orig_branch;
        } else {
            sc->arena->stats.branch_clones++;
            DagStatus st = dag_seam_join(sc->arena, lv, rv, &val[DAG_MAX_FANOUT + k]);
            if (st != DAG_OK) {
                return st;
            }
        }
    }
    *out_sieve = val[DAG_MAX_FANOUT + icnt - 1];
    return DAG_OK;
}

static DagStatus sc_seal_frame_tmpl(SieveCursor *sc, const ZipFrame *f, NodeId *out_tmpl) {
    NodeId cached_tmpl = DAG_EMPTY_ID;
    if (!sc->arena->faults.fault_leak_early_squares &&
        f->done_tmpl[0] != DEFERRED_COPY0_TMPL &&
        f->tmpl_phase_valid &&
        dag_memo_get(sc->arena, f->orig_branch, sc->active_wheel_prime,
                     (uint64_t)f->tmpl_entry_phase, &cached_tmpl)) {
        *out_tmpl = cached_tmpl;
        return DAG_OK;
    }

    NodeId res = DAG_EMPTY_ID;
    if (!f->tmpl_modified && f->done_tmpl[0] != DEFERRED_COPY0_TMPL) {
        res = f->orig_branch;
    } else if (f->jump_idx == 0) {
        NodeId l0 = DAG_EMPTY_ID;
        DagStatus st = sc_resolve_tmpl_slot(sc, f->done_tmpl[0], &l0);
        if (st != DAG_OK) return st;
        NodeId r1 = f->done_tmpl[1];
        if (l0 == f->bin_left && r1 == f->bin_right) {
            res = f->orig_branch;
        } else {
            st = dag_seam_join(sc->arena, l0, r1, &res);
            if (st != DAG_OK) return st;
        }
    } else {
        NodeId val[2 * DAG_MAX_FANOUT];
        for (uint8_t j = 0; j < f->fanout; j++) {
            DagStatus st = sc_resolve_tmpl_slot(sc, f->done_tmpl[j], &val[j]);
            if (st != DAG_OK) return st;
        }
        uint8_t icnt = sc->arena->jumps[f->jump_idx].internal_count;
        for (uint8_t k = 0; k < icnt; k++) {
            DagJumpInternal in = sc->arena->jumps[f->jump_idx].internals[k];
            NodeId lv = val[in.left_ref];
            NodeId rv = val[in.right_ref];
            if (lv == in.orig_left && rv == in.orig_right) {
                val[DAG_MAX_FANOUT + k] = in.orig_branch;
            } else {
                DagStatus st = dag_seam_join(sc->arena, lv, rv, &val[DAG_MAX_FANOUT + k]);
                if (st != DAG_OK) return st;
            }
        }
        res = val[DAG_MAX_FANOUT + icnt - 1];
    }

    if (!sc->arena->faults.fault_leak_early_squares && f->tmpl_phase_valid) {
        DagStatus st = dag_memo_put(sc->arena, f->orig_branch, sc->active_wheel_prime,
                                    (uint64_t)f->tmpl_entry_phase, res);
        if (st != DAG_OK) return st;
    }
    *out_tmpl = res;
    return DAG_OK;
}

static DagStatus sc_extend_wheel_at_boundary(
    SieveCursor *sc,
    NodeId       prev_wheel,
    u128         m_prev,
    NodeId       done_sieve_prefix,
    PromiseId    rising_promises
) {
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
        if (nd->kind != DAG_NODE_BRANCH || sc->depth + 1 >= sc->frame_cap) {
            return DAG_ERR_INVALID;
        }
        ZipFrame *f = &sc->frames[sc->depth++];
        f->orig_branch = cur;
        f->jump_idx = 0;
        f->fanout = 2;
        f->cur_idx = 0;
        f->sieve_modified = false;
        f->tmpl_modified = false;
        f->forced_mask = 1ULL;
        f->bin_left = nd->left;
        f->bin_right = nd->right;
        f->start = (u128)0;
        f->bin_mid = sc->arena->nodes[nd->left].span;
        f->end = nd->span;
        f->tmpl_phase_valid = false;
        f->tmpl_entry_phase = 0;
        f->wait_nonempty_mask = 0ULL;
        f->rising_head = PROMISE_NONE;
        cur = nd->left;
    }

    /* Route active promises across the opened repetition spine */
    PromiseId pass_down = filtered;
    for (size_t d = 0; d + 1 < sc->depth; d++) {
        ZipFrame *f = &sc->frames[d];
        PromiseId next_down = PROMISE_NONE;
        PromiseId it = pass_down;
        while (it != PROMISE_NONE) {
            sc->arena->stats.promise_frame_ops++;
            PromiseId nxt = sc->promises[it].next_link;
            u128 hit = sc->promises[it].next_hit;
            if (hit < f->bin_mid) {
                sc->promises[it].next_link = next_down;
                next_down = it;
            } else if (hit < f->end) {
                sc->arena->stats.promise_branch_skips++;
                zf_push_child_wait(sc, f, 1u, it);
            } else {
                sc->arena->stats.promise_branch_skips++;
                sc->promises[it].next_link = f->rising_head;
                f->rising_head = it;
            }
            it = nxt;
        }
        pass_down = next_down;
    }

    ZipFrame *bot = &sc->frames[sc->depth - 1];
    bot->done_sieve[0] = done_sieve_prefix;
    bot->done_tmpl[0] = sc->building_template ? DEFERRED_COPY0_TMPL : DAG_EMPTY_ID;
    if (done_sieve_prefix != bot->bin_left) {
        bot->sieve_modified = true;
    }
    bot->tmpl_modified = true;
    bot->cur_idx = 1;
    bot->forced_mask |= (1ULL << 1);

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
    return sc_descend_to_leaf(sc, bot->bin_right, bot->bin_mid, right_in);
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

        NodeId rep3 = DAG_EMPTY_ID;
        st = dag_repeat(sc->arena, g2, 3, &rep3);
        if (st != DAG_OK) return st;
        NodeId right_2_6 = sc->arena->nodes[rep3].right;

        sc->building_template = ((u128)6 <= (u128)sc->limit_n);
        sc->active_wheel_prime = 3;
        sc->active_wheel_pid = PROMISE_NONE;

        sc->depth = 2;
        /* Frame 0: [0..6), Copy 0 = [0..2) completed */
        ZipFrame *f0 = &sc->frames[0];
        f0->orig_branch = rep3;
        f0->jump_idx = 0;
        f0->fanout = 2;
        f0->cur_idx = 1;
        f0->sieve_modified = (one2 != g2);
        f0->tmpl_modified = false;
        f0->forced_mask = 3ULL;
        f0->bin_left = g2;
        f0->bin_right = right_2_6;
        f0->start = 0;
        f0->bin_mid = 2;
        f0->end = 6;
        f0->done_sieve[0] = one2;
        f0->done_tmpl[0] = g2;
        f0->tmpl_phase_valid = false;
        f0->wait_nonempty_mask = 0ULL;
        f0->rising_head = PROMISE_NONE;

        /* Frame 1: [2..6), Copy 1 = [2..4) completed */
        ZipFrame *f1 = &sc->frames[1];
        f1->orig_branch = right_2_6;
        f1->jump_idx = 0;
        f1->fanout = 2;
        f1->cur_idx = 1;
        f1->sieve_modified = (z2 != g2);
        f1->tmpl_modified = true;
        f1->forced_mask = 3ULL;
        f1->bin_left = g2;
        f1->bin_right = g2;
        f1->start = 2;
        f1->bin_mid = 4;
        f1->end = 6;
        f1->done_sieve[0] = z2;
        if (sc->arena->faults.fault_phase_wrap_off_by_one) {
            NodeId faulty_c1 = DAG_EMPTY_ID;
            st = dag_seam_join(sc->arena, DAG_ONE1_ID, DAG_ZERO_ID, &faulty_c1);
            if (st != DAG_OK) return st;
            f1->done_tmpl[0] = faulty_c1;
        } else {
            f1->done_tmpl[0] = one2;
        }
        f1->tmpl_phase_valid = false;
        f1->wait_nonempty_mask = 0ULL;
        f1->rising_head = PROMISE_NONE;

        sc->next_wheel_disc_idx = 2;
        sc->arena->stats.zipper_steps_sideways++;
        return sc_descend_to_leaf(sc, g2, (u128)4, sc->leaf_done_promises);
    }

    NodeId cur_sieve = sc->leaf_sieve;
    NodeId cur_tmpl = sc->leaf_tmpl;
    PromiseId rising = sc->leaf_done_promises;
    sc->leaf_done_promises = PROMISE_NONE;

    /* Pop all completed frames (`cur_idx + 1 == fanout`) */
    while (sc->depth > 0) {
        ZipFrame *f = &sc->frames[sc->depth - 1];
        uint8_t idx = f->cur_idx;
        f->done_sieve[idx] = cur_sieve;
        f->done_tmpl[idx] = cur_tmpl;

        NodeId orig_ch = zf_orig_child(sc->arena, f, idx);
        if (cur_sieve != orig_ch) {
            f->sieve_modified = true;
        }
        if (sc->building_template && cur_tmpl != orig_ch) {
            f->tmpl_modified = true;
        }

        if (idx + 1 < f->fanout) {
            break;
        }

        sc->arena->stats.zipper_steps_up++;
        DagStatus st = sc_seal_frame_sieve(sc, f, &cur_sieve);
        if (st != DAG_OK) return st;

        if (sc->building_template) {
            st = sc_seal_frame_tmpl(sc, f, &cur_tmpl);
            if (st != DAG_OK) return st;
        }

        rising = concat_promise_lists(sc, f->rising_head, rising);
        sc->depth--;
    }

    if (sc->depth > 0) {
        /* Step sideways inside `frames[depth - 1]` to `next_idx = cur_idx + 1` */
        ZipFrame *f = &sc->frames[sc->depth - 1];
        uint8_t next_idx = (uint8_t)(f->cur_idx + 1);
        f->cur_idx = next_idx;
        f->forced_mask |= (1ULL << next_idx);
        sc->arena->stats.zipper_steps_sideways++;

        PromiseId child_in = zf_pop_child_wait(f, next_idx);

        /* Route `rising` promises directly up the open compressed ancestor spine to their LCA frame! */
        PromiseId it = rising;
        while (it != PROMISE_NONE) {
            PromiseId nxt = sc->promises[it].next_link;
            u128 hit = sc->promises[it].next_hit;

            /* Find deepest open ancestor frame `a` containing `hit` */
            size_t a = sc->depth;
            bool placed = false;
            while (a > 0) {
                a--;
                sc->arena->stats.promise_frame_ops++;
                ZipFrame *af = &sc->frames[a];
                if (hit < af->end) {
                    uint8_t q = zf_select_child(sc->arena, af, hit);
                    if (a == sc->depth - 1 && q == next_idx) {
                        sc->promises[it].next_link = child_in;
                        child_in = it;
                    } else {
                        sc->arena->stats.promise_branch_skips++;
                        zf_push_child_wait(sc, af, q, it);
                    }
                    placed = true;
                    break;
                }
            }
            if (!placed) {
                /* Lies past root frame `frames[0].end` */
                sc->arena->stats.promise_branch_skips++;
                sc->promises[it].next_link = sc->frames[0].rising_head;
                sc->frames[0].rising_head = it;
            }
            it = nxt;
        }

        NodeId next_child = zf_orig_child(sc->arena, f, next_idx);
        u128 next_start = zf_child_start(sc->arena, f, next_idx);
        return sc_descend_to_leaf(sc, next_child, next_start, child_in);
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
    sc->jump_depth = dag_choose_jump_depth(arena, limit_n);

    sc->frame_cap = 128;
    sc->frames = (ZipFrame *)dag_calloc(arena, sc->frame_cap, sizeof(ZipFrame));
    if (sc->frames == NULL) {
        return DAG_ERR_OOM;
    }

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
    ZipFrame *f0 = &sc->frames[0];
    f0->orig_branch = root04;
    f0->jump_idx = 0;
    f0->fanout = 2;
    f0->cur_idx = 1;
    f0->sieve_modified = false;
    f0->tmpl_modified = false;
    f0->forced_mask = 3ULL;
    f0->bin_left = one2;
    f0->bin_right = z2;
    f0->start = 0;
    f0->bin_mid = 2;
    f0->end = 4;
    f0->done_sieve[0] = one2;
    f0->done_tmpl[0] = g2;
    f0->wait_nonempty_mask = 0ULL;
    f0->rising_head = PROMISE_NONE;

    sc->in_bootstrap_2_3 = true;
    sc->building_template = false;

    return sc_descend_to_leaf(sc, z2, (u128)2, PROMISE_NONE);
}

void sieve_cursor_free(SieveCursor *sc) {
    if (sc == NULL) return;
    dag_free_mem(sc->disc_primes);
    dag_free_mem(sc->promises);
    dag_free_mem(sc->frames);
    sc->disc_primes = NULL;
    sc->promises = NULL;
    sc->frames = NULL;
    sc->disc_cap = 0;
    sc->promise_cap = 0;
    sc->frame_cap = 0;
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
        for (uint8_t j = f->cur_idx; j > 0; j--) {
            DagStatus st = dag_seam_join(sc->arena, f->done_sieve[j - 1], cur, &cur);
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
        if (f->cur_idx + 1 < f->fanout) {
            count += (size_t)(f->fanout - 1 - f->cur_idx);
            for (uint8_t q = (uint8_t)(f->cur_idx + 1); q < f->fanout; q++) {
                if ((f->forced_mask & (1ULL << q)) != 0ULL) {
                    clean = false;
                }
            }
            if (f->jump_idx == 0 && sc->arena->nodes[f->orig_branch].right != f->bin_right) {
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
