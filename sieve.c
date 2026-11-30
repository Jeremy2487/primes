#include "sieve.h"
#include "wheel_dag.h"

#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

__extension__ typedef unsigned __int128 u128;

#define SIEVE_SLAB_CAP    4096U
#define DEFAULT_WHEEL_CAP 9699690ULL

/*
 * Compact Bengelloun Dual Multiplier Walk (`wasted_hits == 0`):
 *   - PrimeWalk (`is_prime == 1`, spawned ONLY for p = P[q] <= sqrt(n) at p^2):
 *       walks cur_idx = q, q + 1, ... while P[cur_idx] * p <= n, striking every
 *       p_b-rough semiprime p * P[cur_idx] once and recording spf_idx = q.
 *   - CompositeWalk (`is_prime == 0`, spawned for p_b-rough composite m <= n / P[0]):
 *       walks cur_idx = 0, 1, ..., spf_idx(m) while P[cur_idx] * m <= n, striking
 *       every p_b-rough composite P[cur_idx] * m with Omega >= 3 once and recording
 *       spf_idx = cur_idx.
 */
typedef struct MultWalk {
    uint64_t m;
    uint32_t cur_idx;
    uint32_t meta;           /* bit 31: is_prime; bits 0..30: spf_idx */
    uint32_t spoke_idx;      /* Spoke index in [0, phi_B)             */
    uint32_t next_in_bucket; /* 1-based arena index or 0              */
} MultWalk;

#define WALK_META_PACK(is_p, spf) (((uint32_t)(is_p) << 31U) | ((uint32_t)(spf) & 0x7FFFFFFFU))
#define WALK_META_IS_P(meta)      (((meta) >> 31U) != 0U)
#define WALK_META_SPF(meta)       ((meta) & 0x7FFFFFFFU)

struct sieve {
    uint64_t      out_buf[SIEVE_SLAB_CAP];
    size_t        out_pos;
    size_t        out_len;

    uint64_t      limit;
    uint64_t      sqrt_n;

    CompiledWheel wheel;
    uint32_t     *rem_to_spoke;   /* [0 .. B - 1] -> spoke index in [0, phi_B) */
    uint64_t      B64;
    uint64_t      inv_B;

    /* Compact zero-memset generation stamp over phi(B) open spokes */
    uint64_t     *stamp;          /* [0 .. phi_B - 1]: (gen << 32) | wid       */

    /* 2-Level Repeat Directory over C = floor(n / B) + 1 copies */
    uint64_t      total_copies;
    uint32_t      dir_shift;
    uint32_t      M_1;
    uint32_t      dir_mask;
    uint32_t     *macro_dir;
    uint32_t     *page_pool;
    uint32_t     *page_next_free;
    uint32_t      page_pool_cap;
    uint32_t      fresh_page_top;
    uint32_t      free_page_head;
    uint32_t      active_pages;
    uint32_t      peak_pages;

    /* Discovered p_b-rough primes up to first sentinel prime > n / P[0] */
    uint64_t     *P;
    uint32_t      P_count;
    uint32_t      P_cap;
    uint64_t      P0;
    uint64_t      max_mult;
    bool          sentinel_recorded;

    /* Arena + O(1) free-list of active MultWalks (1-indexed; 0 = null) */
    MultWalk     *arena;
    uint32_t      arena_len;
    uint32_t      arena_cap;
    uint32_t      free_walk_head;
    uint64_t      active_walks;
    uint64_t      peak_walks;

    /* Streaming cursor */
    uint64_t      cur_c;
    uint32_t      cur_spoke;
    uint32_t      gen_epoch_offset;
    bool          copy_entered;
    bool          base_emitted;
    bool          done;

    SieveStats    stats;
};

static uint64_t isqrt64(uint64_t n) {
    if (n < 2ULL) {
        return n;
    }
    uint64_t x = (uint64_t)sqrt((double)n);
    while (x > n / x) {
        x--;
    }
    while ((x + 1ULL) != 0ULL && (x + 1ULL) <= n / (x + 1ULL)) {
        x++;
    }
    return x;
}

static inline void fast_divmod_B(
    uint64_t B64, uint64_t inv_B, uint64_t t, uint64_t *q_out, uint32_t *r_out
) {
    uint64_t q = (uint64_t)(((u128)t * (u128)inv_B) >> 64U);
    uint64_t r = t - q * B64;
    if (r >= B64) {
        r -= B64;
        q += 1ULL;
    }
    *q_out = q;
    *r_out = (uint32_t)r;
}

static uint32_t alloc_micro_page_slow(sieve *s) {
    uint32_t pid = 0U;
    if (s->free_page_head != 0U) {
        pid = s->free_page_head;
        s->free_page_head = s->page_next_free[pid];
        s->stats.dir_manage_ops += 2ULL;
    } else {
        assert(s->fresh_page_top < s->page_pool_cap);
        pid = s->fresh_page_top++;
        memset(&s->page_pool[(size_t)pid * s->M_1], 0, (size_t)s->M_1 * sizeof(uint32_t));
        s->stats.dir_manage_ops += (uint64_t)s->M_1 + 1ULL;
    }
    s->active_pages++;
    if (s->active_pages > s->peak_pages) {
        s->peak_pages = s->active_pages;
    }
    return pid;
}

static inline void recycle_micro_page(sieve *s, uint32_t m1, uint32_t pid) {
    s->macro_dir[m1] = 0U;
    s->page_next_free[pid] = s->free_page_head;
    s->free_page_head = pid;
    assert(s->active_pages > 0U);
    s->active_pages--;
    s->stats.dir_manage_ops += 3ULL;
}

static uint32_t grow_arena_and_alloc(sieve *s) {
    uint32_t new_cap = s->arena_cap * 2U;
    MultWalk *next_arena = (MultWalk *)realloc(s->arena, (size_t)new_cap * sizeof(MultWalk));
    if (!next_arena) {
        abort();
    }
    s->stats.mult_transition_ops += (uint64_t)s->arena_len * 3ULL;
    s->arena = next_arena;
    s->arena_cap = new_cap;
    s->stats.mult_transition_ops += 1ULL;
    return s->arena_len++;
}

static inline uint32_t alloc_walk_fast(sieve *s, uint64_t *mult_ops) {
    uint64_t aw = s->active_walks + 1ULL;
    s->active_walks = aw;
    if (aw > s->peak_walks) {
        s->peak_walks = aw;
    }
    uint32_t fh = s->free_walk_head;
    if (fh != 0U) {
        s->free_walk_head = s->arena[fh].next_in_bucket;
        *mult_ops += 2ULL;
        return fh;
    }
    if (__builtin_expect(s->arena_len == s->arena_cap, 0)) {
        return grow_arena_and_alloc(s);
    }
    *mult_ops += 1ULL;
    return s->arena_len++;
}

static inline void park_walk_fast(
    sieve *s,
    uint32_t wid,
    uint64_t target,
    uint64_t cur_c,
    uint32_t cur_gen,
    uint64_t B64,
    uint64_t inv_B,
    const uint32_t *rem_to_spoke,
    uint32_t dir_shift,
    uint32_t dir_mask,
    uint32_t M_1,
    uint64_t *drain_ops,
    uint64_t *mult_ops
) {
    uint64_t tc = 0ULL;
    uint32_t tr = 0U;
    fast_divmod_B(B64, inv_B, target, &tc, &tr);
    uint32_t sp = rem_to_spoke[tr];
    assert(sp < s->wheel.phi_B);
    *mult_ops += 5ULL;

    if (__builtin_expect(tc == cur_c, 0)) {
        if ((uint32_t)(s->stamp[sp] >> 32U) == cur_gen) {
            s->stats.wasted_hits += 1ULL;
        }
        s->stamp[sp] = ((uint64_t)cur_gen << 32U) | (uint64_t)wid;
        *drain_ops += 3ULL;
        return;
    }

    assert(tc > cur_c && tc < s->total_copies);
    uint32_t m1 = (uint32_t)(tc >> dir_shift);
    uint32_t m2 = (uint32_t)tc & dir_mask;
    uint32_t pid = s->macro_dir[m1];
    if (__builtin_expect(pid == 0U, 0)) {
        pid = alloc_micro_page_slow(s);
        s->macro_dir[m1] = pid;
    }
    uint32_t *bucket_slot = &s->page_pool[(size_t)pid * M_1 + m2];
    MultWalk *w = &s->arena[wid];
    w->spoke_idx = sp;
    w->next_in_bucket = *bucket_slot;
    *bucket_slot = wid;
    *mult_ops += 5ULL;
}

static uint32_t append_prime_P(sieve *s, uint64_t p, uint64_t *emit_ops) {
    if (__builtin_expect(s->P_count == s->P_cap, 0)) {
        uint32_t new_cap = s->P_cap * 2U;
        uint64_t *next_P = (uint64_t *)realloc(s->P, (size_t)new_cap * sizeof(uint64_t));
        if (!next_P) {
            abort();
        }
        *emit_ops += (uint64_t)s->P_count;
        s->P = next_P;
        s->P_cap = new_cap;
    }
    uint32_t q_idx = s->P_count++;
    s->P[q_idx] = p;
    *emit_ops += 1ULL;
    return q_idx;
}

static void sieve_refill(sieve *s) {
    s->out_pos = 0U;
    s->out_len = 0U;
    if (s->done) {
        return;
    }

    if (!s->base_emitted) {
        s->base_emitted = true;
        if (s->limit < 2ULL) {
            s->done = true;
            return;
        }
        for (uint32_t i = 0U; i < s->wheel.num_base_primes; i++) {
            uint64_t bp = (uint64_t)s->wheel.base_primes[i];
            s->stats.prime_emit_ops += 1ULL;
            if (bp > s->limit) {
                s->done = true;
                return;
            }
            s->out_buf[s->out_len++] = bp;
            s->stats.primes_emitted += 1ULL;
            s->stats.prime_emit_ops += 1ULL;
        }
        if (s->limit <= (uint64_t)s->wheel.p_b) {
            s->done = true;
            return;
        }
        s->cur_c = 0ULL;
        s->cur_spoke = 1U; /* Skip spoke 0 (r = 1 -> integer 1) in Copy 0 */
        s->copy_entered = false;
    }

    const uint32_t * restrict spokes = s->wheel.spokes;
    const uint32_t * restrict rem_to_spoke = s->rem_to_spoke;
    const uint32_t phi_B = s->wheel.phi_B;
    uint64_t * restrict stamp = s->stamp;
    uint64_t * restrict out_buf = s->out_buf;
    const uint64_t limit = s->limit;
    const uint64_t sqrt_n = s->sqrt_n;
    const uint64_t last_c = s->total_copies - 1ULL;
    const uint64_t B64 = s->B64;
    const uint64_t inv_B = s->inv_B;
    const uint32_t dir_shift = s->dir_shift;
    const uint32_t dir_mask = s->dir_mask;
    const uint32_t M_1 = s->M_1;

    size_t out_len = s->out_len;
    uint64_t loc_open_checked = 0ULL;
    uint64_t loc_primes = 0ULL;
    uint64_t loc_strikes = 0ULL;
    uint64_t loc_advanced = 0ULL;
    uint64_t loc_retired = 0ULL;
    uint64_t loc_dir_ops = 0ULL;
    uint64_t loc_drain_ops = 0ULL;
    uint64_t loc_sweep_ops = 0ULL;
    uint64_t loc_emit_ops = 0ULL;
    uint64_t loc_mult_ops = 0ULL;

    while (s->cur_c < s->total_copies && out_len < SIEVE_SLAB_CAP) {
        uint64_t c = s->cur_c;
        uint32_t m1 = (uint32_t)(c >> dir_shift);
        uint32_t m2 = (uint32_t)c & dir_mask;

        uint64_t raw_gen = (c - (uint64_t)s->gen_epoch_offset) + 1ULL;
        if (__builtin_expect(raw_gen >= (uint64_t)UINT32_MAX, 0)) {
            memset(stamp, 0, (size_t)phi_B * sizeof(uint64_t));
            s->stats.wheel_build_ops += (uint64_t)phi_B;
            s->gen_epoch_offset = (uint32_t)c;
            raw_gen = 1ULL;
        }
        uint32_t gen = (uint32_t)raw_gen;

        if (!s->copy_entered) {
            s->copy_entered = true;
            loc_dir_ops += 3ULL;
            uint32_t pid = s->macro_dir[m1];
            if (pid != 0U) {
                uint32_t *slot = &s->page_pool[(size_t)pid * M_1 + m2];
                uint32_t wid = *slot;
                *slot = 0U;
                loc_dir_ops += 2ULL;

                MultWalk *arena = s->arena;
                uint64_t drain_steps = 0ULL;
                uint64_t gen_hi = (uint64_t)gen << 32U;
                while (wid != 0U) {
                    MultWalk *w = &arena[wid];
                    uint32_t next_wid = w->next_in_bucket;
                    if (next_wid != 0U) {
                        __builtin_prefetch(&arena[next_wid], 0, 1);
                    }
                    uint32_t sp = w->spoke_idx;
                    if (__builtin_expect((uint32_t)(stamp[sp] >> 32U) == gen, 0)) {
                        s->stats.wasted_hits += 1ULL;
                    }
                    stamp[sp] = gen_hi | (uint64_t)wid;
                    wid = next_wid;
                    drain_steps += 1ULL;
                }
                loc_drain_ops += drain_steps * 4ULL;
            }
        }

        uint64_t c_base = c * B64;
        uint32_t idx = s->cur_spoke;
        bool reached_limit = false;

        while (idx < phi_B && out_len < SIEVE_SLAB_CAP) {
            uint64_t x = c_base + (uint64_t)spokes[idx];
            if (__builtin_expect(c == last_c && x > limit, 0)) {
                reached_limit = true;
                break;
            }
            uint64_t st = stamp[idx];
            idx++;

            loc_open_checked += 1ULL;
            loc_sweep_ops += 4ULL;

            if ((uint32_t)(st >> 32U) != gen) {
                /* x is PRIME */
                out_buf[out_len++] = x;
                loc_primes += 1ULL;
                loc_emit_ops += 2ULL;

                if (__builtin_expect(!s->sentinel_recorded, 0)) {
                    if (__builtin_expect(s->P_count == 0U, 0)) {
                        s->P0 = x;
                        s->max_mult = limit / x;
                        loc_emit_ops += 2ULL;
                    }
                    uint32_t q_idx = append_prime_P(s, x, &loc_emit_ops);
                    if (x > s->max_mult) {
                        s->sentinel_recorded = true;
                    } else if (x <= sqrt_n) {
                        s->stats.prime_walks_spawned += 1ULL;
                        uint32_t wid = alloc_walk_fast(s, &loc_mult_ops);
                        MultWalk *w = &s->arena[wid];
                        w->m = x;
                        w->cur_idx = q_idx;
                        w->meta = WALK_META_PACK(1U, q_idx);
                        park_walk_fast(
                            s, wid, x * x, c, gen, B64, inv_B, rem_to_spoke,
                            dir_shift, dir_mask, M_1, &loc_drain_ops, &loc_mult_ops
                        );
                    }
                }
            } else {
                /* x is COMPOSITE struck uniquely by walk `wid` */
                loc_strikes += 1ULL;
                uint32_t wid = (uint32_t)st;
                MultWalk *w = &s->arena[wid];
                uint64_t wm = w->m;
                uint32_t cur_k = w->cur_idx;
                uint32_t meta = w->meta;
                bool is_p = WALK_META_IS_P(meta);
                uint32_t wspf = WALK_META_SPF(meta);
                uint32_t spf_of_x = is_p ? wspf : cur_k;
                loc_mult_ops += 3ULL;

                if (__builtin_expect(x <= s->max_mult, 0)) {
                    s->stats.comp_walks_spawned += 1ULL;
                    uint32_t child_id = alloc_walk_fast(s, &loc_mult_ops);
                    MultWalk *cw = &s->arena[child_id];
                    cw->m = x;
                    cw->cur_idx = 0U;
                    cw->meta = WALK_META_PACK(0U, spf_of_x);
                    park_walk_fast(
                        s, child_id, s->P0 * x, c, gen, B64, inv_B, rem_to_spoke,
                        dir_shift, dir_mask, M_1, &loc_drain_ops, &loc_mult_ops
                    );
                }

                uint32_t nk = cur_k + 1U;
                bool can_advance = false;
                uint64_t next_target = 0ULL;
                if ((is_p || nk <= wspf) && nk < s->P_count) {
                    u128 prod = (u128)s->P[nk] * (u128)wm;
                    loc_mult_ops += 3ULL;
                    if (prod <= (u128)limit) {
                        can_advance = true;
                        next_target = (uint64_t)prod;
                    }
                }
                if (can_advance) {
                    loc_advanced += 1ULL;
                    s->arena[wid].cur_idx = nk;
                    park_walk_fast(
                        s, wid, next_target, c, gen, B64, inv_B, rem_to_spoke,
                        dir_shift, dir_mask, M_1, &loc_drain_ops, &loc_mult_ops
                    );
                } else {
                    loc_retired += 1ULL;
                    loc_mult_ops += 2ULL;
                    s->arena[wid].next_in_bucket = s->free_walk_head;
                    s->free_walk_head = wid;
                    assert(s->active_walks > 0ULL);
                    s->active_walks -= 1ULL;
                }
            }
        }

        if (reached_limit) {
            uint32_t pid = s->macro_dir[m1];
            if (pid != 0U) {
                recycle_micro_page(s, m1, pid);
            }
            s->done = true;
            break;
        }

        if (idx < phi_B) {
            s->cur_spoke = idx;
            break;
        }

        if (m2 == dir_mask || c == last_c) {
            uint32_t pid = s->macro_dir[m1];
            if (pid != 0U) {
                recycle_micro_page(s, m1, pid);
            }
        }
        s->cur_c = c + 1ULL;
        s->cur_spoke = 0U;
        s->copy_entered = false;
        if (s->cur_c >= s->total_copies) {
            s->done = true;
        }
    }

    s->out_len = out_len;
    s->stats.open_leaves_checked += loc_open_checked;
    s->stats.primes_emitted += loc_primes;
    s->stats.composite_strikes += loc_strikes;
    s->stats.mult_walks_advanced += loc_advanced;
    s->stats.mult_walks_retired += loc_retired;
    s->stats.dir_manage_ops += loc_dir_ops;
    s->stats.bucket_drain_ops += loc_drain_ops;
    s->stats.open_sweep_ops += loc_sweep_ops;
    s->stats.prime_emit_ops += loc_emit_ops;
    s->stats.mult_transition_ops += loc_mult_ops;
}

sieve_status sieve_create_with_max_wheel(uint64_t limit, uint64_t max_wheel_B, sieve **out) {
    if (!out) {
        return SIEVE_ERROR;
    }
    *out = NULL;

    sieve *s = (sieve *)calloc(1U, sizeof(sieve));
    if (!s) {
        return SIEVE_ERROR;
    }
    s->limit = limit;
    s->sqrt_n = isqrt64(limit);
    s->stats.limit = limit;

    uint64_t target_B = (s->sqrt_n > 210ULL) ? s->sqrt_n : 210ULL;
    if (max_wheel_B >= 2ULL && target_B > max_wheel_B) {
        target_B = max_wheel_B;
    }

    if (!wheel_compile_dynamic(target_B, &s->wheel, NULL)) {
        free(s);
        return SIEVE_ERROR;
    }

    s->B64 = (uint64_t)s->wheel.B;
    s->inv_B = UINT64_MAX / s->B64;
    s->stats.wheel_B = s->wheel.B;
    s->stats.wheel_phi = s->wheel.phi_B;
    s->stats.wheel_p_b = s->wheel.p_b;

    s->rem_to_spoke = (uint32_t *)malloc((size_t)s->wheel.B * sizeof(uint32_t));
    s->stamp = (uint64_t *)calloc((size_t)s->wheel.phi_B, sizeof(uint64_t));
    if (!s->rem_to_spoke || !s->stamp) {
        sieve_destroy(s);
        return SIEVE_ERROR;
    }
    memset(s->rem_to_spoke, 0xFF, (size_t)s->wheel.B * sizeof(uint32_t));
    for (uint32_t i = 0U; i < s->wheel.phi_B; i++) {
        s->rem_to_spoke[s->wheel.spokes[i]] = i;
    }
    s->stats.wheel_build_ops =
        s->wheel.build_elem_ops + (uint64_t)s->wheel.B + (uint64_t)s->wheel.phi_B;

    s->total_copies = (limit / s->B64) + 1ULL;
    s->stats.repeat_copies = s->total_copies;

    uint64_t sqrt_C = isqrt64(s->total_copies);
    if (sqrt_C * sqrt_C < s->total_copies) {
        sqrt_C += 1ULL;
    }
    uint32_t shift = 0U;
    while ((1ULL << shift) < sqrt_C) {
        shift++;
    }
    s->dir_shift = shift;
    s->M_1 = 1U << shift;
    s->dir_mask = s->M_1 - 1U;
    s->stats.macro_blocks = s->M_1;

    uint64_t needed_macros = ((s->total_copies + (uint64_t)s->M_1 - 1ULL) >> shift);
    uint32_t macro_len = (uint32_t)((needed_macros > (uint64_t)s->M_1) ? needed_macros : (uint64_t)s->M_1);

    s->macro_dir = (uint32_t *)calloc((size_t)macro_len, sizeof(uint32_t));
    s->page_pool_cap = macro_len + 1U;
    s->page_pool = (uint32_t *)malloc((size_t)s->page_pool_cap * (size_t)s->M_1 * sizeof(uint32_t));
    s->page_next_free = (uint32_t *)calloc((size_t)s->page_pool_cap, sizeof(uint32_t));
    s->fresh_page_top = 1U;
    if (!s->macro_dir || !s->page_pool || !s->page_next_free) {
        sieve_destroy(s);
        return SIEVE_ERROR;
    }
    s->stats.dir_manage_ops += (uint64_t)macro_len;

    uint64_t next_p_est = (uint64_t)s->wheel.p_b + 2ULL;
    uint64_t max_m = limit / next_p_est;
    uint32_t init_P_cap = 64U;
    if (max_m >= 17ULL) {
        double est_pi = 1.28 * (double)max_m / log((double)max_m) + 32.0;
        if (est_pi > (double)init_P_cap && est_pi < (double)(UINT32_MAX / 2U)) {
            init_P_cap = (uint32_t)est_pi;
        }
    }
    s->P_cap = init_P_cap;
    s->P = (uint64_t *)malloc((size_t)s->P_cap * sizeof(uint64_t));

    uint32_t init_arena_cap = 64U;
    if (max_m >= next_p_est) {
        double est_walks = ((double)s->wheel.phi_B / (double)s->wheel.B) * (double)max_m * 0.65 + 64.0;
        if (est_walks > (double)init_arena_cap && est_walks < (double)(UINT32_MAX / 2U)) {
            init_arena_cap = (uint32_t)est_walks;
        }
    }
    s->arena_cap = init_arena_cap;
    s->arena = (MultWalk *)malloc((size_t)s->arena_cap * sizeof(MultWalk));
    s->arena_len = 1U;

    if (!s->P || !s->arena) {
        sieve_destroy(s);
        return SIEVE_ERROR;
    }
    *out = s;
    return SIEVE_OK;
}

sieve_status sieve_create(uint64_t limit, sieve **out) {
    return sieve_create_with_max_wheel(limit, DEFAULT_WHEEL_CAP, out);
}

size_t sieve_next_slab(sieve *it, const uint64_t **primes_out) {
    if (it->out_pos >= it->out_len) {
        sieve_refill(it);
    }
    size_t rem = it->out_len - it->out_pos;
    if (primes_out) {
        *primes_out = &it->out_buf[it->out_pos];
    }
    it->out_pos = it->out_len;
    return rem;
}

sieve_status sieve_next(sieve *it, uint64_t *prime_out) {
    if (__builtin_expect(it->out_pos >= it->out_len, 0)) {
        sieve_refill(it);
        if (it->out_len == 0U) {
            return SIEVE_END;
        }
    }
    *prime_out = it->out_buf[it->out_pos++];
    return SIEVE_OK;
}

SieveStats sieve_get_stats(const sieve *it) {
    SieveStats st = it->stats;
    st.peak_active_pages = it->peak_pages;
    st.active_pages_end = it->active_pages;
    st.peak_active_walks = it->peak_walks;
    st.active_walks_end = it->active_walks;
    st.elem_ops =
        st.wheel_build_ops +
        st.dir_manage_ops +
        st.bucket_drain_ops +
        st.open_sweep_ops +
        st.prime_emit_ops +
        st.mult_transition_ops;
    return st;
}

void sieve_destroy(sieve *it) {
    if (!it) {
        return;
    }
    wheel_compiled_free(&it->wheel);
    free(it->rem_to_spoke);
    free(it->stamp);
    free(it->macro_dir);
    free(it->page_pool);
    free(it->page_next_free);
    free(it->P);
    free(it->arena);
    free(it);
}
