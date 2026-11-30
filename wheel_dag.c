#include "wheel_dag.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>

static bool ensure_node_cap(WheelDag *dag, uint32_t extra) {
    if (dag->node_len + extra <= dag->node_cap) {
        return true;
    }
    uint32_t new_cap = dag->node_cap ? dag->node_cap : 256U;
    while (new_cap < dag->node_len + extra) {
        if (new_cap > UINT32_MAX / 2U) {
            return false;
        }
        new_cap *= 2U;
    }
    WheelNode *next_buf = (WheelNode *)realloc(dag->nodes, (size_t)new_cap * sizeof(WheelNode));
    if (!next_buf) {
        return false;
    }
    dag->dag_alloc_ops += dag->node_len;
    dag->nodes = next_buf;
    dag->node_cap = new_cap;
    return true;
}

static uint32_t alloc_node(WheelDag *dag, WheelNode n) {
    if (!ensure_node_cap(dag, 1U)) {
        abort();
    }
    uint32_t id = dag->node_len++;
    dag->nodes[id] = n;
    dag->dag_alloc_ops += 1ULL;
    return id;
}

static bool memo_reset(WheelDag *dag, uint32_t min_cap) {
    uint32_t cap = 1024U;
    while (cap < min_cap) {
        cap <<= 1U;
    }
    if (cap > dag->memo_cap) {
        free(dag->memo);
        dag->memo = (WheelMemoEntry *)calloc((size_t)cap, sizeof(WheelMemoEntry));
        if (!dag->memo) {
            dag->memo_cap = 0U;
            return false;
        }
        dag->memo_cap = cap;
        dag->dag_alloc_ops += cap;
    } else if (dag->memo_used > 0U) {
        memset(dag->memo, 0, (size_t)dag->memo_cap * sizeof(WheelMemoEntry));
        dag->dag_alloc_ops += dag->memo_cap;
    }
    dag->memo_used = 0U;
    return true;
}

static inline uint64_t mix64(uint64_t k) {
    k ^= k >> 33U;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33U;
    return k;
}

static uint32_t memo_lookup(WheelDag *dag, uint64_t key) {
    uint32_t mask = dag->memo_cap - 1U;
    uint32_t idx = (uint32_t)mix64(key) & mask;
    for (;;) {
        dag->dag_strike_visits += 1ULL;
        WheelMemoEntry e = dag->memo[idx];
        if (e.result_id == 0U) {
            return 0U;
        }
        if (e.key == key) {
            dag->dag_memo_hits += 1ULL;
            return e.result_id;
        }
        idx = (idx + 1U) & mask;
    }
}

static void memo_insert(WheelDag *dag, uint64_t key, uint32_t result_id) {
    if ((uint64_t)(dag->memo_used + 1U) * 2ULL >= (uint64_t)dag->memo_cap) {
        uint32_t old_cap = dag->memo_cap;
        WheelMemoEntry *old = dag->memo;
        uint32_t new_cap = old_cap << 1U;
        WheelMemoEntry *fresh = (WheelMemoEntry *)calloc((size_t)new_cap, sizeof(WheelMemoEntry));
        if (!fresh) {
            abort();
        }
        dag->memo = fresh;
        dag->memo_cap = new_cap;
        dag->memo_used = 0U;
        dag->dag_alloc_ops += new_cap;
        uint32_t mask = new_cap - 1U;
        for (uint32_t i = 0U; i < old_cap; i++) {
            if (old[i].result_id != 0U) {
                uint32_t slot = (uint32_t)mix64(old[i].key) & mask;
                while (dag->memo[slot].result_id != 0U) {
                    slot = (slot + 1U) & mask;
                }
                dag->memo[slot] = old[i];
                dag->memo_used++;
                dag->dag_alloc_ops += 1ULL;
            }
        }
        free(old);
    }
    uint32_t mask = dag->memo_cap - 1U;
    uint32_t idx = (uint32_t)mix64(key) & mask;
    while (dag->memo[idx].result_id != 0U) {
        if (dag->memo[idx].key == key) {
            dag->memo[idx].result_id = result_id;
            return;
        }
        idx = (idx + 1U) & mask;
        dag->dag_strike_visits += 1ULL;
    }
    dag->memo[idx].key = key;
    dag->memo[idx].result_id = result_id;
    dag->memo_used++;
    dag->dag_alloc_ops += 1ULL;
}

bool wheel_dag_init(WheelDag *dag, uint32_t initial_node_cap) {
    memset(dag, 0, sizeof(*dag));
    if (initial_node_cap < 64U) {
        initial_node_cap = 64U;
    }
    if (!ensure_node_cap(dag, initial_node_cap)) {
        return false;
    }
    (void)alloc_node(dag, (WheelNode){0});
    dag->open_leaf_id = alloc_node(dag, (WheelNode){
        .extent     = 1ULL,
        .open_count = 1ULL,
        .left       = 0U,
        .right      = 0U,
        .kind       = (uint8_t)WDAG_OPEN,
        .all_gap    = 0U,
        .reserved   = 0U
    });
    return true;
}

void wheel_dag_free(WheelDag *dag) {
    if (!dag) {
        return;
    }
    free(dag->nodes);
    free(dag->memo);
    memset(dag, 0, sizeof(*dag));
}

uint32_t wheel_dag_make_gap(WheelDag *dag, uint64_t extent) {
    assert(extent > 0ULL);
    return alloc_node(dag, (WheelNode){
        .extent     = extent,
        .open_count = 0ULL,
        .left       = 0U,
        .right      = 0U,
        .kind       = (uint8_t)WDAG_GAP,
        .all_gap    = 1U,
        .reserved   = 0U
    });
}

static bool subtree_starts_with_gap(const WheelDag *dag, uint32_t id) {
    while (dag->nodes[id].kind == (uint8_t)WDAG_CONCAT) {
        id = dag->nodes[id].left;
    }
    return dag->nodes[id].kind == (uint8_t)WDAG_GAP;
}

static bool subtree_ends_with_gap(const WheelDag *dag, uint32_t id) {
    while (dag->nodes[id].kind == (uint8_t)WDAG_CONCAT) {
        id = dag->nodes[id].right;
    }
    return dag->nodes[id].kind == (uint8_t)WDAG_GAP;
}

static uint32_t pop_trailing_gap(WheelDag *dag, uint32_t id, uint64_t *gap_out) {
    dag->dag_coalesce_ops += 1ULL;
    WheelNode cur = dag->nodes[id];
    assert(cur.kind == (uint8_t)WDAG_CONCAT);
    if (dag->nodes[cur.right].all_gap) {
        *gap_out = dag->nodes[cur.right].extent;
        return cur.left;
    }
    uint32_t new_right = pop_trailing_gap(dag, cur.right, gap_out);
    WheelNode ln = dag->nodes[cur.left];
    WheelNode rn = dag->nodes[new_right];
    return alloc_node(dag, (WheelNode){
        .extent     = ln.extent + rn.extent,
        .open_count = ln.open_count + rn.open_count,
        .left       = cur.left,
        .right      = new_right,
        .kind       = (uint8_t)WDAG_CONCAT,
        .all_gap    = 0U,
        .reserved   = 0U
    });
}

static uint32_t pop_leading_gap(WheelDag *dag, uint32_t id, uint64_t *gap_out) {
    dag->dag_coalesce_ops += 1ULL;
    WheelNode cur = dag->nodes[id];
    assert(cur.kind == (uint8_t)WDAG_CONCAT);
    if (dag->nodes[cur.left].all_gap) {
        *gap_out = dag->nodes[cur.left].extent;
        return cur.right;
    }
    uint32_t new_left = pop_leading_gap(dag, cur.left, gap_out);
    WheelNode ln = dag->nodes[new_left];
    WheelNode rn = dag->nodes[cur.right];
    return alloc_node(dag, (WheelNode){
        .extent     = ln.extent + rn.extent,
        .open_count = ln.open_count + rn.open_count,
        .left       = new_left,
        .right      = cur.right,
        .kind       = (uint8_t)WDAG_CONCAT,
        .all_gap    = 0U,
        .reserved   = 0U
    });
}

uint32_t wheel_dag_make_concat(WheelDag *dag, uint32_t left_id, uint32_t right_id) {
    dag->dag_coalesce_ops += 1ULL;
    WheelNode ln = dag->nodes[left_id];
    WheelNode rn = dag->nodes[right_id];

    if (ln.all_gap && rn.all_gap) {
        return wheel_dag_make_gap(dag, ln.extent + rn.extent);
    }

    if (subtree_ends_with_gap(dag, left_id) && subtree_starts_with_gap(dag, right_id)) {
        if (ln.all_gap) {
            uint64_t rg = 0ULL;
            uint32_t r_core = pop_leading_gap(dag, right_id, &rg);
            uint32_t merged_gap = wheel_dag_make_gap(dag, ln.extent + rg);
            ln = dag->nodes[merged_gap];
            rn = dag->nodes[r_core];
            return alloc_node(dag, (WheelNode){
                .extent     = ln.extent + rn.extent,
                .open_count = rn.open_count,
                .left       = merged_gap,
                .right      = r_core,
                .kind       = (uint8_t)WDAG_CONCAT,
                .all_gap    = 0U,
                .reserved   = 0U
            });
        }
        if (rn.all_gap) {
            uint64_t lg = 0ULL;
            uint32_t l_core = pop_trailing_gap(dag, left_id, &lg);
            uint32_t merged_gap = wheel_dag_make_gap(dag, lg + rn.extent);
            ln = dag->nodes[l_core];
            rn = dag->nodes[merged_gap];
            return alloc_node(dag, (WheelNode){
                .extent     = ln.extent + rn.extent,
                .open_count = ln.open_count,
                .left       = l_core,
                .right      = merged_gap,
                .kind       = (uint8_t)WDAG_CONCAT,
                .all_gap    = 0U,
                .reserved   = 0U
            });
        }
        uint64_t lg = 0ULL;
        uint64_t rg = 0ULL;
        uint32_t l_core = pop_trailing_gap(dag, left_id, &lg);
        uint32_t r_core = pop_leading_gap(dag, right_id, &rg);
        uint32_t mid_gap = wheel_dag_make_gap(dag, lg + rg);
        WheelNode lcn = dag->nodes[l_core];
        WheelNode mgn = dag->nodes[mid_gap];
        uint32_t left_with_mid = alloc_node(dag, (WheelNode){
            .extent     = lcn.extent + mgn.extent,
            .open_count = lcn.open_count,
            .left       = l_core,
            .right      = mid_gap,
            .kind       = (uint8_t)WDAG_CONCAT,
            .all_gap    = 0U,
            .reserved   = 0U
        });
        ln = dag->nodes[left_with_mid];
        rn = dag->nodes[r_core];
        return alloc_node(dag, (WheelNode){
            .extent     = ln.extent + rn.extent,
            .open_count = ln.open_count + rn.open_count,
            .left       = left_with_mid,
            .right      = r_core,
            .kind       = (uint8_t)WDAG_CONCAT,
            .all_gap    = 0U,
            .reserved   = 0U
        });
    }

    return alloc_node(dag, (WheelNode){
        .extent     = ln.extent + rn.extent,
        .open_count = ln.open_count + rn.open_count,
        .left       = left_id,
        .right      = right_id,
        .kind       = (uint8_t)WDAG_CONCAT,
        .all_gap    = 0U,
        .reserved   = 0U
    });
}

uint32_t wheel_dag_make_repeat(WheelDag *dag, uint32_t count, uint32_t child_id) {
    assert(count >= 1U);
    if (count == 1U) {
        return child_id;
    }
    WheelNode cn = dag->nodes[child_id];
    if (cn.all_gap) {
        return wheel_dag_make_gap(dag, cn.extent * (uint64_t)count);
    }
    return alloc_node(dag, (WheelNode){
        .extent     = cn.extent * (uint64_t)count,
        .open_count = cn.open_count * (uint64_t)count,
        .left       = child_id,
        .right      = count,
        .kind       = (uint8_t)WDAG_REPEAT,
        .all_gap    = 0U,
        .reserved   = 0U
    });
}

uint32_t wheel_dag_build_w2(WheelDag *dag) {
    uint32_t g1 = wheel_dag_make_gap(dag, 1ULL);
    return wheel_dag_make_concat(dag, g1, dag->open_leaf_id);
}

uint64_t wheel_dag_kth_open(WheelDag *dag, uint32_t root_id, uint64_t k) {
    uint64_t offset = 0ULL;
    uint32_t cur_id = root_id;
    for (;;) {
        dag->dag_strike_visits += 1ULL;
        WheelNode n = dag->nodes[cur_id];
        assert(k < n.open_count);
        if (n.kind == (uint8_t)WDAG_OPEN) {
            return offset;
        }
        if (n.kind == (uint8_t)WDAG_CONCAT) {
            WheelNode ln = dag->nodes[n.left];
            if (k < ln.open_count) {
                cur_id = n.left;
            } else {
                offset += ln.extent;
                k -= ln.open_count;
                cur_id = n.right;
            }
        } else if (n.kind == (uint8_t)WDAG_REPEAT) {
            WheelNode cn = dag->nodes[n.left];
            uint64_t copy_idx = k / cn.open_count;
            offset += copy_idx * cn.extent;
            k %= cn.open_count;
            cur_id = n.left;
        } else {
            abort();
        }
    }
}

static uint32_t strike_rec(WheelDag *dag, uint32_t node_id, uint32_t prime, uint32_t phase);

static uint32_t strike_repeat_balanced(
    WheelDag *dag, uint32_t child_id, uint32_t count, uint32_t prime, uint32_t phase
) {
    dag->dag_strike_visits += 1ULL;
    uint64_t total_ext = dag->nodes[child_id].extent * (uint64_t)count;
    if ((uint64_t)phase >= total_ext) {
        if (count == 1U) {
            return child_id;
        }
        uint32_t c_left = count / 2U;
        uint32_t c_right = count - c_left;
        uint32_t l_id = strike_repeat_balanced(dag, child_id, c_left, prime, prime);
        uint32_t r_id = strike_repeat_balanced(dag, child_id, c_right, prime, prime);
        return wheel_dag_make_concat(dag, l_id, r_id);
    }
    if (count == 1U) {
        return strike_rec(dag, child_id, prime, phase);
    }
    uint32_t c_left = count / 2U;
    uint32_t c_right = count - c_left;
    uint64_t left_ext = dag->nodes[child_id].extent * (uint64_t)c_left;
    uint32_t rem = (uint32_t)(left_ext % (uint64_t)prime);
    uint32_t right_phase = (phase >= rem) ? (phase - rem) : (phase + prime - rem);

    uint32_t l_id = strike_repeat_balanced(dag, child_id, c_left, prime, phase);
    uint32_t r_id = strike_repeat_balanced(dag, child_id, c_right, prime, right_phase);
    return wheel_dag_make_concat(dag, l_id, r_id);
}

static uint32_t strike_rec(WheelDag *dag, uint32_t node_id, uint32_t prime, uint32_t phase) {
    dag->dag_strike_visits += 1ULL;
    WheelNode n = dag->nodes[node_id];

    if (n.all_gap || (uint64_t)phase >= n.extent) {
        return node_id;
    }
    if (n.kind == (uint8_t)WDAG_OPEN) {
        assert(phase == 0U);
        return wheel_dag_make_gap(dag, 1ULL);
    }

    uint64_t key = ((uint64_t)node_id << 32U) | (uint64_t)phase;
    uint32_t cached = memo_lookup(dag, key);
    if (cached != 0U) {
        return cached;
    }

    uint32_t res = node_id;
    if (n.kind == (uint8_t)WDAG_CONCAT) {
        uint32_t left_id = n.left;
        uint32_t right_id = n.right;
        uint64_t left_ext = dag->nodes[left_id].extent;
        uint32_t rem = (uint32_t)(left_ext % (uint64_t)prime);
        uint32_t right_phase = (phase >= rem) ? (phase - rem) : (phase + prime - rem);

        uint32_t new_left = strike_rec(dag, left_id, prime, phase);
        uint32_t new_right = strike_rec(dag, right_id, prime, right_phase);
        if (new_left != left_id || new_right != right_id) {
            res = wheel_dag_make_concat(dag, new_left, new_right);
        }
    } else if (n.kind == (uint8_t)WDAG_REPEAT) {
        res = strike_repeat_balanced(dag, n.left, n.right, prime, phase);
    } else {
        abort();
    }

    memo_insert(dag, key, res);
    return res;
}

uint32_t wheel_dag_strike(WheelDag *dag, uint32_t root_id, uint32_t prime, uint32_t phase) {
    assert(prime >= 2U);
    phase %= prime;
    if (!memo_reset(dag, 1024U)) {
        abort();
    }
    return strike_rec(dag, root_id, prime, phase);
}

static void flatten_rec(
    WheelDag *dag,
    uint32_t node_id,
    uint64_t *cursor,
    uint32_t *spokes_out,
    size_t *out_len,
    size_t cap
) {
    dag->dag_flatten_ops += 1ULL;
    WheelNode n = dag->nodes[node_id];
    if (n.all_gap) {
        *cursor += n.extent;
        return;
    }
    if (n.kind == (uint8_t)WDAG_OPEN) {
        if (*out_len >= cap) {
            abort();
        }
        spokes_out[(*out_len)++] = (uint32_t)(*cursor);
        *cursor += 1ULL;
        return;
    }
    if (n.kind == (uint8_t)WDAG_CONCAT) {
        flatten_rec(dag, n.left, cursor, spokes_out, out_len, cap);
        flatten_rec(dag, n.right, cursor, spokes_out, out_len, cap);
        return;
    }
    if (n.kind == (uint8_t)WDAG_REPEAT) {
        for (uint32_t i = 0U; i < n.right; i++) {
            flatten_rec(dag, n.left, cursor, spokes_out, out_len, cap);
        }
        return;
    }
    abort();
}

size_t wheel_dag_flatten(WheelDag *dag, uint32_t root_id, uint32_t *spokes_out, size_t cap) {
    uint64_t cursor = 0ULL;
    size_t out_len = 0U;
    flatten_rec(dag, root_id, &cursor, spokes_out, &out_len, cap);
    if (cursor != dag->nodes[root_id].extent || out_len != (size_t)dag->nodes[root_id].open_count) {
        abort();
    }
    return out_len;
}

bool wheel_compile_dynamic(uint64_t max_period, CompiledWheel *out_wheel, WheelDag *opt_keep_dag) {
    memset(out_wheel, 0, sizeof(*out_wheel));
    if (max_period < 2ULL) {
        max_period = 2ULL;
    }
    if (max_period > 223092870ULL) {
        max_period = 223092870ULL;
    }

    WheelDag local_dag;
    WheelDag *dag = opt_keep_dag ? opt_keep_dag : &local_dag;
    if (!wheel_dag_init(dag, 512U)) {
        return false;
    }

    uint32_t root = wheel_dag_build_w2(dag);
    out_wheel->base_primes[0] = 2U;
    out_wheel->num_base_primes = 1U;
    out_wheel->p_b = 2U;

    for (;;) {
        WheelNode rn = dag->nodes[root];
        uint64_t next_p = (rn.open_count >= 2ULL)
            ? wheel_dag_kth_open(dag, root, 1ULL)
            : (1ULL + rn.extent);
        if (rn.extent > max_period / next_p) {
            break;
        }
        assert(out_wheel->num_base_primes < 16U);
        uint32_t p = (uint32_t)next_p;
        uint32_t rep = wheel_dag_make_repeat(dag, p, root);
        root = wheel_dag_strike(dag, rep, p, 0U);
        out_wheel->base_primes[out_wheel->num_base_primes++] = p;
        out_wheel->p_b = p;
    }

    WheelNode final_n = dag->nodes[root];
    out_wheel->B = (uint32_t)final_n.extent;
    out_wheel->phi_B = (uint32_t)final_n.open_count;
    out_wheel->root_id = root;
    out_wheel->spokes = (uint32_t *)malloc((size_t)out_wheel->phi_B * sizeof(uint32_t));
    if (!out_wheel->spokes) {
        if (!opt_keep_dag) {
            wheel_dag_free(dag);
        }
        return false;
    }

    size_t n_spokes = wheel_dag_flatten(dag, root, out_wheel->spokes, (size_t)out_wheel->phi_B);
    if (n_spokes != (size_t)out_wheel->phi_B) {
        abort();
    }

    out_wheel->build_elem_ops =
        dag->dag_alloc_ops +
        dag->dag_strike_visits +
        dag->dag_coalesce_ops +
        dag->dag_flatten_ops;

    if (!opt_keep_dag) {
        wheel_dag_free(dag);
    }
    return true;
}

void wheel_compiled_free(CompiledWheel *wheel) {
    if (!wheel) {
        return;
    }
    free(wheel->spokes);
    memset(wheel, 0, sizeof(*wheel));
}
