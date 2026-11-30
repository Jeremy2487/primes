#include "eager_oracle.h"

#include <stdlib.h>
#include <string.h>

DagStatus eager_oracle_extend_wheel(
    DagArena *arena,
    NodeId    prev_wheel,
    uint64_t  prime,
    bool      naive_point_by_point,
    NodeId   *out_wheel
) {
    NodeId expanded = DAG_EMPTY_ID;
    DagStatus st = dag_repeat(arena, prev_wheel, prime, &expanded);
    if (st != DAG_OK) {
        return st;
    }

    if (naive_point_by_point) {
        u128 period = arena->nodes[expanded].span;
        NodeId cur = expanded;
        for (u128 mult = 0; mult < period; mult += (u128)prime) {
            NodeId next = DAG_EMPTY_ID;
            st = dag_point_mark_one(arena, cur, mult, &next);
            if (st != DAG_OK) {
                return st;
            }
            cur = next;
        }
        *out_wheel = cur;
        return DAG_OK;
    }

    return dag_apply_periodic_promise(arena, expanded, prime, (u128)0, out_wheel, NULL);
}

DagStatus eager_oracle_build_wheel_primes(
    DagArena       *arena,
    const uint64_t *primes,
    size_t          prime_count,
    bool            naive_point_by_point,
    NodeId         *out_wheel
) {
    NodeId cur = DAG_ZERO_ID;
    for (size_t i = 0; i < prime_count; i++) {
        NodeId next = DAG_EMPTY_ID;
        DagStatus st = eager_oracle_extend_wheel(arena, cur, primes[i], naive_point_by_point, &next);
        if (st != DAG_OK) {
            return st;
        }
        cur = next;
    }
    *out_wheel = cur;
    return DAG_OK;
}

DagStatus eager_oracle_build_sieve_prefix(
    DagArena *arena,
    uint64_t  limit,
    NodeId   *out_prefix_root
) {
    NodeId cur = DAG_EMPTY_ID;
    DagStatus st = dag_repeat(arena, DAG_ZERO_ID, limit + 1, &cur);
    if (st != DAG_OK) {
        return st;
    }

    /* Mark 0 and 1 as non-prime (1) */
    st = dag_point_mark_one(arena, cur, (u128)0, &cur);
    if (st != DAG_OK) {
        return st;
    }
    if (limit >= 1) {
        st = dag_point_mark_one(arena, cur, (u128)1, &cur);
        if (st != DAG_OK) {
            return st;
        }
    }

    for (uint64_t p = 2; p * p <= limit; p++) {
        if (dag_lookup(arena, cur, (u128)p) == 0) {
            for (uint64_t m = p * p; m <= limit; m += p) {
                st = dag_point_mark_one(arena, cur, (u128)m, &cur);
                if (st != DAG_OK) {
                    return st;
                }
            }
        }
    }

    *out_prefix_root = cur;
    return DAG_OK;
}

uint64_t oracle_fnv1a_init(void) {
    return 14695981039346656037ULL;
}

uint64_t oracle_fnv1a_step(uint64_t hash, uint64_t prime) {
    for (unsigned b = 0; b < 8; b++) {
        uint8_t byte = (uint8_t)((prime >> (b * 8u)) & 0xffu);
        hash ^= (uint64_t)byte;
        hash *= 1099511628211ULL;
    }
    return hash;
}

static bool is_prime_trial(uint64_t x) {
    if (x < 2) return false;
    if (x == 2) return true;
    if ((x & 1u) == 0) return false;
    for (uint64_t d = 3; d * d <= x; d += 2) {
        if ((x % d) == 0) return false;
    }
    return true;
}

void oracle_trial_division_stream(
    uint64_t  limit,
    uint64_t *out_count,
    uint64_t *out_fnv1a_hash
) {
    uint64_t cnt = 0;
    uint64_t h = oracle_fnv1a_init();
    for (uint64_t x = 2; x <= limit; x++) {
        if (is_prime_trial(x)) {
            cnt++;
            h = oracle_fnv1a_step(h, x);
        }
    }
    *out_count = cnt;
    *out_fnv1a_hash = h;
}

DagStatus oracle_segmented_reference_stream(
    uint64_t  limit,
    uint64_t *out_count,
    uint64_t *out_fnv1a_hash
) {
    uint64_t cnt = 0;
    uint64_t h = oracle_fnv1a_init();
    if (limit < 2) {
        *out_count = 0;
        *out_fnv1a_hash = h;
        return DAG_OK;
    }

    uint64_t root = 1;
    while ((root + 1) * (root + 1) <= limit) {
        root++;
    }

    uint8_t *small_comp = (uint8_t *)calloc((size_t)(root + 1), 1);
    if (small_comp == NULL) {
        return DAG_ERR_OOM;
    }
    uint64_t *base_primes = (uint64_t *)malloc((size_t)(root + 1) * sizeof(uint64_t));
    if (base_primes == NULL) {
        free(small_comp);
        return DAG_ERR_OOM;
    }
    size_t bp_len = 0;
    for (uint64_t p = 2; p <= root; p++) {
        if (!small_comp[p]) {
            base_primes[bp_len++] = p;
            for (uint64_t m = p * p; m <= root; m += p) {
                small_comp[m] = 1;
            }
        }
    }

    const uint64_t seg_size = 65536;
    uint8_t *seg = (uint8_t *)malloc((size_t)seg_size);
    if (seg == NULL) {
        free(base_primes);
        free(small_comp);
        return DAG_ERR_OOM;
    }

    for (uint64_t low = 2; low <= limit; low += seg_size) {
        uint64_t high = low + seg_size - 1;
        if (high > limit) {
            high = limit;
        }
        size_t len = (size_t)(high - low + 1);
        memset(seg, 0, len);

        for (size_t i = 0; i < bp_len; i++) {
            uint64_t p = base_primes[i];
            uint64_t start = p * p;
            if (start > high) {
                break;
            }
            if (start < low) {
                uint64_t rem = low % p;
                start = (rem == 0) ? low : (low + (p - rem));
            }
            for (uint64_t m = start; m <= high; m += p) {
                seg[m - low] = 1;
            }
        }

        for (size_t j = 0; j < len; j++) {
            if (!seg[j]) {
                uint64_t val = low + (uint64_t)j;
                cnt++;
                h = oracle_fnv1a_step(h, val);
            }
        }
    }

    free(seg);
    free(base_primes);
    free(small_comp);
    *out_count = cnt;
    *out_fnv1a_hash = h;
    return DAG_OK;
}
