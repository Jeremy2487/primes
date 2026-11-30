#include "dag.h"

#include <stdlib.h>
#include <string.h>

static uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static uint64_t hash_one_span(u128 span) {
    uint64_t lo = (uint64_t)span;
    uint64_t hi = (uint64_t)(span >> 64);
    return mix64(0x9e3779b97f4a7c15ULL ^ mix64(lo) ^ (mix64(hi) << 1));
}

static uint64_t hash_branch_pair(NodeId left, NodeId right) {
    uint64_t packed = ((uint64_t)left << 32) | (uint64_t)right;
    return mix64(0x517cc1b727220a95ULL ^ packed);
}

static uint64_t hash_memo_key(NodeId node_id, uint64_t prime, uint64_t phase) {
    uint64_t h = mix64(((uint64_t)node_id << 32) ^ prime);
    return mix64(h ^ mix64(phase + 0x9e3779b97f4a7c15ULL));
}

void *dag_malloc(DagArena *arena, size_t bytes) {
    if (arena != NULL && arena->faults.alloc_limit_enabled) {
        if (arena->faults.alloc_calls >= arena->faults.fail_alloc_after) {
            return NULL;
        }
        arena->faults.alloc_calls++;
    }
    return malloc(bytes == 0 ? 1 : bytes);
}

void *dag_calloc(DagArena *arena, size_t count, size_t elem_size) {
    if (arena != NULL && arena->faults.alloc_limit_enabled) {
        if (arena->faults.alloc_calls >= arena->faults.fail_alloc_after) {
            return NULL;
        }
        arena->faults.alloc_calls++;
    }
    if (count == 0 || elem_size == 0) {
        return calloc(1, 1);
    }
    return calloc(count, elem_size);
}

void dag_free_mem(void *ptr) {
    free(ptr);
}

static size_t next_pow2(size_t n) {
    size_t p = 16;
    while (p < n) {
        p <<= 1;
    }
    return p;
}

uint64_t dag_total_elementary_ops(const DagStats *s) {
    return s->zipper_steps_down
         + s->zipper_steps_up
         + s->zipper_steps_sideways
         + s->promise_frame_ops
         + s->mul_zipper_ops
         + s->hash_probes
         + s->seam_spine_steps
         + s->jump_build_steps;
}

size_t dag_arena_memory_bytes(const DagArena *arena) {
    return arena->node_cap * sizeof(DagNode)
         + arena->bucket_cap * sizeof(NodeId)
         + arena->memo_cap * sizeof(DagMemoEntry)
         + arena->jump_cap * sizeof(DagJumpDesc);
}

/* Chooses word-scale upper jump depth D(n) so B(n) = 2^{D(n)} = Theta(log n):
 *   log2(n) in [0..15]  -> D=3 (B=8)
 *   log2(n) in [16..19] -> D=4 (B=16)
 *   log2(n) in [20..35] -> D=5 (B=32)
 *   log2(n) >= 36       -> D=6 (B=64) */
unsigned dag_choose_jump_depth(const DagArena *arena, uint64_t limit_n) {
    if (arena->upper_jump_depth >= 1 && arena->upper_jump_depth <= 6) {
        return arena->upper_jump_depth;
    }
    unsigned log2_n = 1;
    uint64_t v = limit_n;
    while (v > 1) {
        v >>= 1;
        log2_n++;
    }
    if (log2_n < 16) return 3;
    if (log2_n < 20) return 4;
    if (log2_n < 36) return 5;
    return 6;
}

static uint8_t build_jump_rec(
    DagArena    *arena,
    NodeId       id,
    unsigned     cur_depth,
    unsigned     max_depth,
    u128        *running_off,
    DagJumpDesc *jd
) {
    arena->stats.jump_build_steps++;
    const DagNode *nd = &arena->nodes[id];
    if (cur_depth == max_depth || nd->kind != DAG_NODE_BRANCH) {
        uint8_t cidx = jd->fanout++;
        jd->children[cidx] = id;
        *running_off += nd->span;
        jd->cum_end[cidx] = *running_off;
        return cidx;
    }

    NodeId left = nd->left;
    NodeId right = nd->right;
    uint8_t l_ref = build_jump_rec(arena, left, cur_depth + 1, max_depth, running_off, jd);
    uint8_t r_ref = build_jump_rec(arena, right, cur_depth + 1, max_depth, running_off, jd);

    uint8_t iidx = jd->internal_count++;
    jd->internals[iidx].orig_branch = id;
    jd->internals[iidx].orig_left = left;
    jd->internals[iidx].orig_right = right;
    jd->internals[iidx].left_ref = l_ref;
    jd->internals[iidx].right_ref = r_ref;
    return (uint8_t)(DAG_MAX_FANOUT + iidx);
}

DagStatus dag_get_or_build_jump(
    DagArena *arena,
    NodeId    branch_id,
    unsigned  target_depth,
    uint32_t *out_jump_idx
) {
    if (target_depth <= 1) {
        *out_jump_idx = 0;
        return DAG_OK;
    }
    if (target_depth > 6) {
        target_depth = 6;
    }

    uint64_t min_sp = arena->min_jump_span;
    uint64_t depth_min = (target_depth <= 5) ? 32ULL : 128ULL;
    if (min_sp < depth_min) {
        min_sp = depth_min;
    }

    const DagNode *nd = &arena->nodes[branch_id];
    if (nd->kind != DAG_NODE_BRANCH || nd->span < (u128)min_sp) {
        *out_jump_idx = 0;
        return DAG_OK;
    }
    if (nd->jump_idx != 0 && nd->jump_built_depth == (uint8_t)target_depth) {
        *out_jump_idx = nd->jump_idx;
        return DAG_OK;
    }

    if (arena->jump_count + 1 >= arena->jump_cap) {
        size_t ncap = (arena->jump_cap == 0) ? 256 : (arena->jump_cap * 2);
        DagJumpDesc *nj = (DagJumpDesc *)dag_malloc(arena, ncap * sizeof(DagJumpDesc));
        if (nj == NULL) {
            return DAG_ERR_OOM;
        }
        if (arena->jump_cap > 0) {
            memcpy(nj, arena->jumps, (arena->jump_count + 1) * sizeof(DagJumpDesc));
        } else {
            memset(&nj[0], 0, sizeof(DagJumpDesc));
        }
        dag_free_mem(arena->jumps);
        arena->jumps = nj;
        arena->jump_cap = ncap;
    }

    uint32_t jidx = (uint32_t)(++arena->jump_count);
    DagJumpDesc *jd = &arena->jumps[jidx];
    jd->root_branch = branch_id;
    jd->fanout = 0;
    jd->internal_count = 0;

    u128 running_off = 0;
    (void)build_jump_rec(arena, branch_id, 0, target_depth, &running_off, jd);

    u128 first_span = jd->cum_end[0];
    bool eq = (first_span > 0);
    for (uint8_t j = 1; j < jd->fanout; j++) {
        u128 sp = jd->cum_end[j] - jd->cum_end[j - 1];
        if (sp != first_span) {
            eq = false;
            break;
        }
    }
    jd->equal_spans = eq;
    jd->uniform_child_span = eq ? first_span : (u128)0;

    arena->nodes[branch_id].jump_idx = jidx;
    arena->nodes[branch_id].jump_built_depth = (uint8_t)target_depth;
    arena->stats.jump_descs_built++;

    *out_jump_idx = jidx;
    return DAG_OK;
}

static DagStatus dag_rehash_buckets(DagArena *arena, size_t new_bucket_cap) {
    NodeId *new_buckets = (NodeId *)dag_calloc(arena, new_bucket_cap, sizeof(NodeId));
    if (new_buckets == NULL) {
        return DAG_ERR_OOM;
    }
    size_t mask = new_bucket_cap - 1;
    for (size_t i = 2; i <= arena->node_count; i++) {
        DagNode *nd = &arena->nodes[i];
        uint64_t h = (nd->kind == DAG_NODE_ONE)
                   ? hash_one_span(nd->span)
                   : hash_branch_pair(nd->left, nd->right);
        size_t idx = (size_t)h & mask;
        nd->next_hash = new_buckets[idx];
        new_buckets[idx] = (NodeId)i;
        arena->stats.hash_probes++;
    }
    dag_free_mem(arena->buckets);
    arena->buckets = new_buckets;
    arena->bucket_cap = new_bucket_cap;
    return DAG_OK;
}

static DagStatus dag_ensure_node_space(DagArena *arena) {
    if (arena->node_count + 1 >= arena->node_cap) {
        size_t new_cap = arena->node_cap * 2;
        DagNode *new_nodes = (DagNode *)dag_malloc(arena, new_cap * sizeof(DagNode));
        if (new_nodes == NULL) {
            return DAG_ERR_OOM;
        }
        memcpy(new_nodes, arena->nodes, (arena->node_count + 1) * sizeof(DagNode));
        dag_free_mem(arena->nodes);
        arena->nodes = new_nodes;
        arena->node_cap = new_cap;
    }
    if ((arena->node_count + 1) * 4 >= arena->bucket_cap * 3) {
        DagStatus st = dag_rehash_buckets(arena, arena->bucket_cap * 2);
        if (st != DAG_OK) {
            return st;
        }
    }
    return DAG_OK;
}

static DagStatus dag_rehash_memo(DagArena *arena, size_t new_cap) {
    DagMemoEntry *tab = (DagMemoEntry *)dag_calloc(arena, new_cap, sizeof(DagMemoEntry));
    if (tab == NULL) {
        return DAG_ERR_OOM;
    }
    size_t mask = new_cap - 1;
    for (size_t i = 0; i < arena->memo_cap; i++) {
        if (arena->memo[i].occupied) {
            uint64_t h = hash_memo_key(arena->memo[i].node_id,
                                       arena->memo[i].prime,
                                       arena->memo[i].phase);
            size_t slot = (size_t)h & mask;
            while (tab[slot].occupied) {
                slot = (slot + 1) & mask;
                arena->stats.hash_probes++;
            }
            arena->stats.hash_probes++;
            tab[slot] = arena->memo[i];
        }
    }
    dag_free_mem(arena->memo);
    arena->memo = tab;
    arena->memo_cap = new_cap;
    return DAG_OK;
}

DagStatus dag_arena_init(DagArena *arena, size_t initial_node_cap, const DagFaultConfig *faults) {
    memset(arena, 0, sizeof(*arena));
    if (faults != NULL) {
        arena->faults = *faults;
    }
    arena->upper_jump_depth = 0; /* Auto word-scale B(n) = Theta(log n) */
    arena->min_jump_span = 128;

    size_t ncap = next_pow2(initial_node_cap < 64 ? 64 : initial_node_cap);
    size_t bcap = next_pow2(ncap * 2);
    size_t mcap = 1024;

    arena->nodes = (DagNode *)dag_calloc(arena, ncap, sizeof(DagNode));
    if (arena->nodes == NULL) {
        return DAG_ERR_OOM;
    }
    arena->node_cap = ncap;

    arena->buckets = (NodeId *)dag_calloc(arena, bcap, sizeof(NodeId));
    if (arena->buckets == NULL) {
        dag_arena_free(arena);
        return DAG_ERR_OOM;
    }
    arena->bucket_cap = bcap;

    arena->memo = (DagMemoEntry *)dag_calloc(arena, mcap, sizeof(DagMemoEntry));
    if (arena->memo == NULL) {
        dag_arena_free(arena);
        return DAG_ERR_OOM;
    }
    arena->memo_cap = mcap;

    arena->nodes[DAG_ZERO_ID].kind = DAG_NODE_ZERO;
    arena->nodes[DAG_ZERO_ID].span = (u128)1;
    arena->nodes[DAG_ZERO_ID].starts_one = 0;
    arena->nodes[DAG_ZERO_ID].ends_one = 0;

    arena->nodes[DAG_ONE1_ID].kind = DAG_NODE_ONE;
    arena->nodes[DAG_ONE1_ID].span = (u128)1;
    arena->nodes[DAG_ONE1_ID].starts_one = 1;
    arena->nodes[DAG_ONE1_ID].ends_one = 1;

    arena->node_count = 2;
    arena->stats.nodes_allocated = 2;

    uint64_t h1 = hash_one_span((u128)1);
    size_t bidx = (size_t)h1 & (arena->bucket_cap - 1);
    arena->buckets[bidx] = DAG_ONE1_ID;

    return DAG_OK;
}

void dag_arena_free(DagArena *arena) {
    if (arena == NULL) {
        return;
    }
    dag_free_mem(arena->nodes);
    dag_free_mem(arena->buckets);
    dag_free_mem(arena->memo);
    dag_free_mem(arena->jumps);
    arena->nodes = NULL;
    arena->buckets = NULL;
    arena->memo = NULL;
    arena->jumps = NULL;
    arena->node_cap = 0;
    arena->node_count = 0;
    arena->bucket_cap = 0;
    arena->memo_cap = 0;
    arena->memo_count = 0;
    arena->jump_cap = 0;
    arena->jump_count = 0;
}

DagStatus dag_intern_one(DagArena *arena, u128 span, NodeId *out_id) {
    if (span == 0) {
        return DAG_ERR_INVALID;
    }
    if (span == (u128)1) {
        arena->stats.hash_cons_hits++;
        *out_id = DAG_ONE1_ID;
        return DAG_OK;
    }

    uint64_t h = hash_one_span(span);
    size_t mask = arena->bucket_cap - 1;
    NodeId cur = arena->buckets[(size_t)h & mask];
    while (cur != DAG_EMPTY_ID) {
        arena->stats.hash_probes++;
        const DagNode *nd = &arena->nodes[cur];
        if (nd->kind == DAG_NODE_ONE && nd->span == span) {
            arena->stats.hash_cons_hits++;
            *out_id = cur;
            return DAG_OK;
        }
        cur = nd->next_hash;
    }
    arena->stats.hash_probes++;

    DagStatus st = dag_ensure_node_space(arena);
    if (st != DAG_OK) {
        return st;
    }

    mask = arena->bucket_cap - 1;
    size_t bidx = (size_t)h & mask;
    NodeId id = (NodeId)(++arena->node_count);
    DagNode *nd = &arena->nodes[id];
    nd->kind = DAG_NODE_ONE;
    nd->span = span;
    nd->left = DAG_EMPTY_ID;
    nd->right = DAG_EMPTY_ID;
    nd->jump_idx = 0;
    nd->starts_one = 1;
    nd->ends_one = 1;
    nd->jump_built_depth = 0;
    nd->next_hash = arena->buckets[bidx];
    arena->buckets[bidx] = id;
    arena->stats.nodes_allocated++;

    *out_id = id;
    return DAG_OK;
}

DagStatus dag_intern_branch_raw(DagArena *arena, NodeId left, NodeId right, NodeId *out_id) {
    if (left == DAG_EMPTY_ID) {
        *out_id = right;
        return DAG_OK;
    }
    if (right == DAG_EMPTY_ID) {
        *out_id = left;
        return DAG_OK;
    }

    uint64_t h = hash_branch_pair(left, right);
    size_t mask = arena->bucket_cap - 1;
    NodeId cur = arena->buckets[(size_t)h & mask];
    while (cur != DAG_EMPTY_ID) {
        arena->stats.hash_probes++;
        const DagNode *nd = &arena->nodes[cur];
        if (nd->kind == DAG_NODE_BRANCH && nd->left == left && nd->right == right) {
            arena->stats.hash_cons_hits++;
            *out_id = cur;
            return DAG_OK;
        }
        cur = nd->next_hash;
    }
    arena->stats.hash_probes++;

    DagStatus st = dag_ensure_node_space(arena);
    if (st != DAG_OK) {
        return st;
    }

    mask = arena->bucket_cap - 1;
    size_t bidx = (size_t)h & mask;
    NodeId id = (NodeId)(++arena->node_count);
    const DagNode *ln = &arena->nodes[left];
    const DagNode *rn = &arena->nodes[right];
    u128 lspan = ln->span;
    u128 rspan = rn->span;
    uint8_t s_one = ln->starts_one;
    uint8_t e_one = rn->ends_one;

    DagNode *nd = &arena->nodes[id];
    nd->kind = DAG_NODE_BRANCH;
    nd->span = lspan + rspan;
    nd->left = left;
    nd->right = right;
    nd->jump_idx = 0;
    nd->starts_one = s_one;
    nd->ends_one = e_one;
    nd->jump_built_depth = 0;
    nd->next_hash = arena->buckets[bidx];
    arena->buckets[bidx] = id;
    arena->stats.nodes_allocated++;

    *out_id = id;
    return DAG_OK;
}

static DagStatus dag_peel_left_one(DagArena *arena, NodeId id, u128 *out_width, NodeId *out_rest) {
    arena->stats.seam_spine_steps++;
    const DagNode *nd = &arena->nodes[id];
    if (nd->kind == DAG_NODE_ONE) {
        *out_width = nd->span;
        *out_rest = DAG_EMPTY_ID;
        return DAG_OK;
    }
    NodeId orig_left = nd->left;
    NodeId orig_right = nd->right;
    NodeId left_rest = DAG_EMPTY_ID;
    DagStatus st = dag_peel_left_one(arena, orig_left, out_width, &left_rest);
    if (st != DAG_OK) {
        return st;
    }
    if (left_rest == DAG_EMPTY_ID) {
        *out_rest = orig_right;
        return DAG_OK;
    }
    return dag_intern_branch_raw(arena, left_rest, orig_right, out_rest);
}

static DagStatus dag_add_right_one(DagArena *arena, NodeId id, u128 extra_w, NodeId *out_merged) {
    arena->stats.seam_spine_steps++;
    const DagNode *nd = &arena->nodes[id];
    if (nd->kind == DAG_NODE_ONE) {
        return dag_intern_one(arena, nd->span + extra_w, out_merged);
    }
    NodeId orig_left = nd->left;
    NodeId orig_right = nd->right;
    NodeId new_right = DAG_EMPTY_ID;
    DagStatus st = dag_add_right_one(arena, orig_right, extra_w, &new_right);
    if (st != DAG_OK) {
        return st;
    }
    return dag_intern_branch_raw(arena, orig_left, new_right, out_merged);
}

DagStatus dag_seam_join(DagArena *arena, NodeId left, NodeId right, NodeId *out_id) {
    if (left == DAG_EMPTY_ID) {
        *out_id = right;
        return DAG_OK;
    }
    if (right == DAG_EMPTY_ID) {
        *out_id = left;
        return DAG_OK;
    }

    if (arena->faults.fault_disable_seam_merge) {
        return dag_intern_branch_raw(arena, left, right, out_id);
    }

    const DagNode *ln = &arena->nodes[left];
    const DagNode *rn = &arena->nodes[right];

    if (ln->kind == DAG_NODE_ONE && rn->kind == DAG_NODE_ONE) {
        arena->stats.one_merges++;
        return dag_intern_one(arena, ln->span + rn->span, out_id);
    }

    if (ln->ends_one && rn->starts_one) {
        u128 peeled_w = 0;
        NodeId right_rest = DAG_EMPTY_ID;
        DagStatus st = dag_peel_left_one(arena, right, &peeled_w, &right_rest);
        if (st != DAG_OK) {
            return st;
        }
        NodeId left_merged = DAG_EMPTY_ID;
        st = dag_add_right_one(arena, left, peeled_w, &left_merged);
        if (st != DAG_OK) {
            return st;
        }
        arena->stats.one_merges++;
        if (right_rest == DAG_EMPTY_ID) {
            *out_id = left_merged;
            return DAG_OK;
        }
        return dag_intern_branch_raw(arena, left_merged, right_rest, out_id);
    }

    return dag_intern_branch_raw(arena, left, right, out_id);
}

static DagStatus dag_repeat_rec(
    DagArena *arena,
    NodeId    child,
    uint64_t  count,
    NodeId   *cache_ids,
    uint64_t *cache_counts,
    size_t   *cache_len,
    NodeId   *out_id
) {
    if (count == 1) {
        *out_id = child;
        return DAG_OK;
    }
    for (size_t i = 0; i < *cache_len; i++) {
        if (cache_counts[i] == count) {
            *out_id = cache_ids[i];
            return DAG_OK;
        }
    }

    uint64_t left_cnt = count / 2;
    uint64_t right_cnt = count - left_cnt;

    NodeId left_id = DAG_EMPTY_ID;
    NodeId right_id = DAG_EMPTY_ID;
    DagStatus st = dag_repeat_rec(arena, child, left_cnt, cache_ids, cache_counts, cache_len, &left_id);
    if (st != DAG_OK) {
        return st;
    }
    st = dag_repeat_rec(arena, child, right_cnt, cache_ids, cache_counts, cache_len, &right_id);
    if (st != DAG_OK) {
        return st;
    }

    st = dag_intern_branch_raw(arena, left_id, right_id, out_id);
    if (st != DAG_OK) {
        return st;
    }

    if (*cache_len < 64) {
        cache_counts[*cache_len] = count;
        cache_ids[*cache_len] = *out_id;
        (*cache_len)++;
    }
    return DAG_OK;
}

DagStatus dag_repeat(DagArena *arena, NodeId child, uint64_t count, NodeId *out_id) {
    if (count == 0 || child == DAG_EMPTY_ID) {
        return DAG_ERR_INVALID;
    }
    NodeId cache_ids[64];
    uint64_t cache_counts[64];
    size_t cache_len = 0;
    return dag_repeat_rec(arena, child, count, cache_ids, cache_counts, &cache_len, out_id);
}

DagStatus dag_crop_prefix(DagArena *arena, NodeId root, u128 prefix_len, NodeId *out_id) {
    if (prefix_len == 0) {
        *out_id = DAG_EMPTY_ID;
        return DAG_OK;
    }
    const DagNode *nd = &arena->nodes[root];
    if (prefix_len >= nd->span) {
        *out_id = root;
        return DAG_OK;
    }
    if (nd->kind == DAG_NODE_ONE) {
        return dag_intern_one(arena, prefix_len, out_id);
    }
    NodeId left = nd->left;
    NodeId right = nd->right;
    u128 lspan = arena->nodes[left].span;
    if (prefix_len <= lspan) {
        return dag_crop_prefix(arena, left, prefix_len, out_id);
    }
    NodeId right_cropped = DAG_EMPTY_ID;
    DagStatus st = dag_crop_prefix(arena, right, prefix_len - lspan, &right_cropped);
    if (st != DAG_OK) {
        return st;
    }
    return dag_seam_join(arena, left, right_cropped, out_id);
}

DagStatus dag_point_mark_one(DagArena *arena, NodeId root, u128 offset, NodeId *out_id) {
    const DagNode *nd = &arena->nodes[root];
    if (offset >= nd->span) {
        *out_id = root;
        return DAG_OK;
    }
    if (nd->kind == DAG_NODE_ONE) {
        arena->stats.promise_marked_hits++;
        *out_id = root;
        return DAG_OK;
    }
    if (nd->kind == DAG_NODE_ZERO) {
        arena->stats.zero_to_one_flips++;
        *out_id = DAG_ONE1_ID;
        return DAG_OK;
    }

    NodeId left = nd->left;
    NodeId right = nd->right;
    u128 lspan = arena->nodes[left].span;
    NodeId new_left = left;
    NodeId new_right = right;
    DagStatus st;
    if (offset < lspan) {
        st = dag_point_mark_one(arena, left, offset, &new_left);
    } else {
        st = dag_point_mark_one(arena, right, offset - lspan, &new_right);
    }
    if (st != DAG_OK) {
        return st;
    }
    if (new_left == left && new_right == right) {
        arena->stats.unmodified_branch_exits++;
        *out_id = root;
        return DAG_OK;
    }
    arena->stats.branch_clones++;
    return dag_seam_join(arena, new_left, new_right, out_id);
}

int dag_lookup(const DagArena *arena, NodeId root, u128 offset) {
    NodeId cur = root;
    while (cur != DAG_EMPTY_ID) {
        const DagNode *nd = &arena->nodes[cur];
        if (offset >= nd->span) {
            return -1;
        }
        if (nd->kind == DAG_NODE_ZERO) {
            return 0;
        }
        if (nd->kind == DAG_NODE_ONE) {
            return 1;
        }
        u128 lspan = arena->nodes[nd->left].span;
        if (offset < lspan) {
            cur = nd->left;
        } else {
            offset -= lspan;
            cur = nd->right;
        }
    }
    return -1;
}

bool dag_memo_get(DagArena *arena, NodeId node_id, uint64_t prime, uint64_t phase, NodeId *out_id) {
    uint64_t h = hash_memo_key(node_id, prime, phase);
    size_t mask = arena->memo_cap - 1;
    size_t slot = (size_t)h & mask;
    while (arena->memo[slot].occupied) {
        arena->stats.hash_probes++;
        const DagMemoEntry *e = &arena->memo[slot];
        if (e->node_id == node_id && e->prime == prime && e->phase == phase) {
            arena->stats.memo_hits++;
            *out_id = e->result_id;
            return true;
        }
        slot = (slot + 1) & mask;
    }
    arena->stats.hash_probes++;
    return false;
}

DagStatus dag_memo_put(DagArena *arena, NodeId node_id, uint64_t prime, uint64_t phase, NodeId res_id) {
    if ((arena->memo_count + 1) * 4 >= arena->memo_cap * 3) {
        DagStatus st = dag_rehash_memo(arena, arena->memo_cap * 2);
        if (st != DAG_OK) {
            return st;
        }
    }
    uint64_t h = hash_memo_key(node_id, prime, phase);
    size_t mask = arena->memo_cap - 1;
    size_t slot = (size_t)h & mask;
    while (arena->memo[slot].occupied) {
        arena->stats.hash_probes++;
        DagMemoEntry *e = &arena->memo[slot];
        if (e->node_id == node_id && e->prime == prime && e->phase == phase) {
            e->result_id = res_id;
            return DAG_OK;
        }
        slot = (slot + 1) & mask;
    }
    arena->stats.hash_probes++;
    arena->memo[slot].node_id = node_id;
    arena->memo[slot].prime = prime;
    arena->memo[slot].phase = phase;
    arena->memo[slot].result_id = res_id;
    arena->memo[slot].occupied = 1;
    arena->memo_count++;
    arena->stats.memo_stores++;
    return DAG_OK;
}

static u128 advance_periodic_phase(u128 phase, u128 span, uint64_t prime, bool fault_off_by_one) {
    if (phase >= span) {
        return phase - span;
    }
    u128 rem = span - phase;
    u128 p128 = (u128)prime;
    u128 steps = (rem + p128 - 1) / p128;
    u128 next_p = phase + steps * p128 - span;
    if (fault_off_by_one) {
        next_p = (next_p + 1) % p128;
    }
    return next_p;
}

DagStatus dag_apply_periodic_promise(
    DagArena *arena,
    NodeId    node_id,
    uint64_t  prime,
    u128      phase,
    NodeId   *out_id,
    u128     *out_next_phase
) {
    const DagNode *nd = &arena->nodes[node_id];
    u128 span = nd->span;

    if (phase >= span) {
        arena->stats.promise_branch_skips++;
        *out_id = node_id;
        if (out_next_phase != NULL) {
            u128 np = phase - span;
            if (arena->faults.fault_phase_wrap_off_by_one) {
                np = (np + 1) % (u128)prime;
            }
            *out_next_phase = np;
        }
        return DAG_OK;
    }

    if (nd->kind == DAG_NODE_ONE) {
        arena->stats.promise_marked_hits++;
        *out_id = node_id;
        if (out_next_phase != NULL) {
            *out_next_phase = advance_periodic_phase(
                phase, span, prime, arena->faults.fault_phase_wrap_off_by_one);
        }
        return DAG_OK;
    }

    if (nd->kind == DAG_NODE_ZERO) {
        arena->stats.zero_to_one_flips++;
        *out_id = DAG_ONE1_ID;
        if (out_next_phase != NULL) {
            u128 np = (u128)(prime - 1);
            if (arena->faults.fault_phase_wrap_off_by_one) {
                np = (np + 1) % (u128)prime;
            }
            *out_next_phase = np;
        }
        return DAG_OK;
    }

    bool can_memo = (phase < (u128)prime);
    if (can_memo) {
        NodeId cached = DAG_EMPTY_ID;
        if (dag_memo_get(arena, node_id, prime, (uint64_t)phase, &cached)) {
            *out_id = cached;
            if (out_next_phase != NULL) {
                *out_next_phase = advance_periodic_phase(
                    phase, span, prime, arena->faults.fault_phase_wrap_off_by_one);
            }
            return DAG_OK;
        }
    }

    NodeId left = nd->left;
    NodeId right = nd->right;
    NodeId new_left = DAG_EMPTY_ID;
    NodeId new_right = DAG_EMPTY_ID;
    u128 mid_phase = 0;
    u128 end_phase = 0;

    arena->stats.zipper_steps_down++;
    DagStatus st = dag_apply_periodic_promise(arena, left, prime, phase, &new_left, &mid_phase);
    if (st != DAG_OK) {
        return st;
    }
    arena->stats.zipper_steps_sideways++;
    st = dag_apply_periodic_promise(arena, right, prime, mid_phase, &new_right, &end_phase);
    if (st != DAG_OK) {
        return st;
    }
    arena->stats.zipper_steps_up++;

    NodeId res = node_id;
    if (new_left == left && new_right == right) {
        arena->stats.unmodified_branch_exits++;
    } else {
        arena->stats.branch_clones++;
        st = dag_seam_join(arena, new_left, new_right, &res);
        if (st != DAG_OK) {
            return st;
        }
    }

    if (can_memo) {
        st = dag_memo_put(arena, node_id, prime, (uint64_t)phase, res);
        if (st != DAG_OK) {
            return st;
        }
    }

    *out_id = res;
    if (out_next_phase != NULL) {
        *out_next_phase = end_phase;
    }
    return DAG_OK;
}

typedef struct {
    DagRun *items;
    size_t  len;
    size_t  cap;
} RunVec;

static DagStatus run_vec_push(DagArena *arena, RunVec *v, u128 width, bool is_one) {
    if (v->len >= v->cap) {
        size_t ncap = v->cap == 0 ? 64 : v->cap * 2;
        DagRun *nitems = (DagRun *)dag_malloc(arena, ncap * sizeof(DagRun));
        if (nitems == NULL) {
            return DAG_ERR_OOM;
        }
        if (v->len > 0) {
            memcpy(nitems, v->items, v->len * sizeof(DagRun));
        }
        dag_free_mem(v->items);
        v->items = nitems;
        v->cap = ncap;
    }
    v->items[v->len].width = width;
    v->items[v->len].is_one = is_one;
    v->len++;
    return DAG_OK;
}

static DagStatus collect_runs_rec(DagArena *arena, NodeId id, RunVec *v) {
    const DagNode *nd = &arena->nodes[id];
    if (nd->kind == DAG_NODE_ZERO) {
        return run_vec_push(arena, v, (u128)1, false);
    }
    if (nd->kind == DAG_NODE_ONE) {
        return run_vec_push(arena, v, nd->span, true);
    }
    DagStatus st = collect_runs_rec(arena, nd->left, v);
    if (st != DAG_OK) {
        return st;
    }
    return collect_runs_rec(arena, nd->right, v);
}

DagStatus dag_collect_runs(DagArena *arena, NodeId root, DagRun **out_runs, size_t *out_count) {
    RunVec v = {NULL, 0, 0};
    if (root != DAG_EMPTY_ID) {
        DagStatus st = collect_runs_rec(arena, root, &v);
        if (st != DAG_OK) {
            dag_free_mem(v.items);
            return st;
        }
    }
    *out_runs = v.items;
    *out_count = v.len;
    return DAG_OK;
}

typedef struct {
    u128    zeros;
    size_t  leaves;
    uint8_t visited;
} AuditMemo;

static void audit_dag_rec(
    const DagArena *arena,
    NodeId          id,
    AuditMemo      *memo,
    size_t         *distinct_nodes,
    bool           *has_adj_ones
) {
    if (memo[id].visited) {
        return;
    }
    memo[id].visited = 1;
    (*distinct_nodes)++;

    const DagNode *nd = &arena->nodes[id];
    if (nd->kind == DAG_NODE_ZERO) {
        memo[id].zeros = (u128)1;
        memo[id].leaves = 1;
        return;
    }
    if (nd->kind == DAG_NODE_ONE) {
        memo[id].zeros = (u128)0;
        memo[id].leaves = 1;
        return;
    }

    NodeId l = nd->left;
    NodeId r = nd->right;
    if (arena->nodes[l].ends_one && arena->nodes[r].starts_one) {
        *has_adj_ones = true;
    }
    audit_dag_rec(arena, l, memo, distinct_nodes, has_adj_ones);
    audit_dag_rec(arena, r, memo, distinct_nodes, has_adj_ones);
    memo[id].zeros = memo[l].zeros + memo[r].zeros;
    memo[id].leaves = memo[l].leaves + memo[r].leaves;
}

DagStatus dag_audit_wheel(
    DagArena *arena,
    NodeId    root,
    u128     *out_zero_count,
    size_t   *out_distinct_nodes,
    size_t   *out_tree_leaves,
    bool     *out_has_adjacent_ones,
    bool     *out_is_palindromic
) {
    AuditMemo *memo = (AuditMemo *)dag_calloc(arena, arena->node_count + 1, sizeof(AuditMemo));
    if (memo == NULL) {
        return DAG_ERR_OOM;
    }

    size_t distinct = 0;
    bool adj_ones = false;
    audit_dag_rec(arena, root, memo, &distinct, &adj_ones);

    u128 zeros = memo[root].zeros;
    size_t leaves = memo[root].leaves;
    dag_free_mem(memo);

    DagRun *runs = NULL;
    size_t run_count = 0;
    DagStatus st = dag_collect_runs(arena, root, &runs, &run_count);
    if (st != DAG_OK) {
        return st;
    }

    for (size_t i = 0; i + 1 < run_count; i++) {
        if (runs[i].is_one && runs[i + 1].is_one) {
            adj_ones = true;
        }
    }

    bool pal = false;
    if (run_count >= 2 && runs[0].is_one && runs[0].width == (u128)1) {
        pal = true;
        size_t body_len = run_count - 1;
        for (size_t i = 0; i < body_len / 2; i++) {
            DagRun a = runs[1 + i];
            DagRun b = runs[run_count - 1 - i];
            if (a.is_one != b.is_one || a.width != b.width) {
                pal = false;
                break;
            }
        }
    }
    dag_free_mem(runs);

    if (out_zero_count != NULL) *out_zero_count = zeros;
    if (out_distinct_nodes != NULL) *out_distinct_nodes = distinct;
    if (out_tree_leaves != NULL) *out_tree_leaves = leaves;
    if (out_has_adjacent_ones != NULL) *out_has_adjacent_ones = adj_ones;
    if (out_is_palindromic != NULL) *out_is_palindromic = pal;
    return DAG_OK;
}

DagStatus lazy_wheel_init(LazyWheel *lw, DagArena *arena) {
    memset(lw, 0, sizeof(*lw));
    lw->arena = arena;
    NodeId g2 = DAG_EMPTY_ID;
    DagStatus st = dag_seam_join(arena, DAG_ONE1_ID, DAG_ZERO_ID, &g2);
    if (st != DAG_OK) {
        return st;
    }
    lw->base_root = g2;
    lw->period = (u128)2;
    return DAG_OK;
}

DagStatus lazy_wheel_extend(LazyWheel *lw, uint64_t prime) {
    if (lw->stage_count >= 64 || prime < 3) {
        return DAG_ERR_INVALID;
    }
    NodeId prev_root = (lw->stage_count == 0)
                     ? lw->base_root
                     : lw->stage_roots[lw->stage_count - 1];
    NodeId next_root = DAG_EMPTY_ID;
    DagStatus st = dag_repeat(lw->arena, prev_root, prime, &next_root);
    if (st != DAG_OK) {
        return st;
    }
    lw->primes[lw->stage_count] = prime;
    lw->stage_roots[lw->stage_count] = next_root;
    lw->stage_count++;
    lw->period *= (u128)prime;
    return DAG_OK;
}

DagStatus lazy_wheel_query(LazyWheel *lw, u128 position, int *out_is_marked) {
    u128 offset = position % lw->period;
    NodeId cur = (lw->stage_count == 0)
               ? lw->base_root
               : lw->stage_roots[lw->stage_count - 1];

    u128 local_off = offset;
    bool promised_hit = false;
    for (size_t s = lw->stage_count; s > 0; s--) {
        uint64_t p = lw->primes[s - 1];
        if ((local_off % (u128)p) == 0) {
            promised_hit = true;
        }
        NodeId target_child = (s >= 2) ? lw->stage_roots[s - 2] : lw->base_root;
        while (cur != target_child) {
            const DagNode *nd = &lw->arena->nodes[cur];
            if (nd->kind != DAG_NODE_BRANCH) {
                break;
            }
            lw->arena->stats.zipper_steps_down++;
            u128 lspan = lw->arena->nodes[nd->left].span;
            if (local_off < lspan) {
                cur = nd->left;
            } else {
                local_off -= lspan;
                cur = nd->right;
            }
        }
    }

    int base_val = dag_lookup(lw->arena, cur, local_off);
    if (base_val < 0) {
        return DAG_ERR_INVALID;
    }
    *out_is_marked = (base_val == 1 || promised_hit) ? 1 : 0;
    return DAG_OK;
}
