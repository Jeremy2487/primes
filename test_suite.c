#include "dag.h"
#include "eager_oracle.h"
#include "sieve_dag.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void format_u128(u128 v, char *buf, size_t cap) {
    if (v == 0) {
        snprintf(buf, cap, "0");
        return;
    }
    char tmp[64];
    size_t pos = 0;
    while (v > 0 && pos < sizeof(tmp)) {
        tmp[pos++] = (char)('0' + (unsigned)(v % 10u));
        v /= 10u;
    }
    size_t out = 0;
    while (pos > 0 && out + 1 < cap) {
        buf[out++] = tmp[--pos];
    }
    buf[out] = '\0';
}

/* =========================================================================
 * Check 1: Full-Period Canonical Root Identity vs. Eager Oracle
 * ========================================================================= */
static bool run_check1_wheel_identity(const DagFaultConfig *faults, uint64_t max_period, bool verbose) {
    static const uint64_t expected_primes[8]  = {2, 3, 5, 7, 11, 13, 17, 19};
    static const uint64_t expected_periods[8] = {
        2ULL, 6ULL, 30ULL, 210ULL, 2310ULL, 30030ULL, 510510ULL, 9699690ULL
    };
    static const uint64_t expected_phi[8] = {
        1ULL, 2ULL, 8ULL, 48ULL, 480ULL, 5760ULL, 92160ULL, 1658880ULL
    };

    size_t stages = 0;
    while (stages < 8 && expected_periods[stages] <= max_period) {
        stages++;
    }

    DagArena arena;
    if (dag_arena_init(&arena, 4096, faults) != DAG_OK) {
        return false;
    }

    /* Run Lazy Single-Walk DAG up to max_period */
    SieveResult lazy_res;
    if (sieve_run(&arena, max_period, NULL, NULL, &lazy_res) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }

    if (lazy_res.wheel_count < stages) {
        dag_arena_free(&arena);
        return false;
    }

    /* Build Eager DAG Oracle inside the SAME hash-consed arena with clean oracle faults */
    DagFaultConfig saved_faults = arena.faults;
    memset(&arena.faults, 0, sizeof(arena.faults));

    NodeId eager_cur = DAG_ZERO_ID;
    NodeId naive_cur = DAG_ZERO_ID;
    bool ok = true;

    for (size_t i = 0; i < stages; i++) {
        NodeId next_eager = DAG_EMPTY_ID;
        if (eager_oracle_extend_wheel(&arena, eager_cur, expected_primes[i], false, &next_eager) != DAG_OK) {
            ok = false;
            break;
        }
        eager_cur = next_eager;

        if (expected_periods[i] <= 30030ULL) {
            NodeId next_naive = DAG_EMPTY_ID;
            if (eager_oracle_extend_wheel(&arena, naive_cur, expected_primes[i], true, &next_naive) != DAG_OK) {
                ok = false;
                break;
            }
            naive_cur = next_naive;
            if (naive_cur != eager_cur) {
                ok = false;
                break;
            }
        }

        NodeId lazy_root = lazy_res.wheel_roots[i];
        u128 zeros = 0;
        size_t distinct_nodes = 0;
        size_t tree_leaves = 0;
        bool has_adj_ones = false;
        bool is_pal = false;

        if (dag_audit_wheel(&arena, lazy_root, &zeros, &distinct_nodes,
                            &tree_leaves, &has_adj_ones, &is_pal) != DAG_OK) {
            ok = false;
            break;
        }

        if (lazy_root != eager_cur ||
            zeros != (u128)expected_phi[i] ||
            has_adj_ones ||
            !is_pal) {
            ok = false;
            break;
        }

        if (verbose) {
            printf("  [Wheel %2" PRIu64 "# = %9" PRIu64 "] root_id=%6u == eager=%6u | "
                   "phi=%7" PRIu64 " | leaves=%7zu | dag_nodes=%5zu | pal=OK | adj1=0\n",
                   expected_primes[i], expected_periods[i], lazy_root, eager_cur,
                   expected_phi[i], tree_leaves, distinct_nodes);
        }
    }

    arena.faults = saved_faults;
    dag_arena_free(&arena);
    return ok;
}

/* =========================================================================
 * Check 2: Step-by-1 Prefix Equivalence & Unforced Right-Branch Audit
 * ========================================================================= */
static bool run_check2_prefix_step_audit(const DagFaultConfig *faults, uint64_t max_x, bool verbose) {
    DagArena oracle_arena;
    if (dag_arena_init(&oracle_arena, 2048, NULL) != DAG_OK) {
        return false;
    }
    NodeId eager_full = DAG_EMPTY_ID;
    if (eager_oracle_build_sieve_prefix(&oracle_arena, max_x, &eager_full) != DAG_OK) {
        dag_arena_free(&oracle_arena);
        return false;
    }

    DagArena lazy_arena;
    if (dag_arena_init(&lazy_arena, 2048, faults) != DAG_OK) {
        dag_arena_free(&oracle_arena);
        return false;
    }

    SieveCursor sc;
    if (sieve_cursor_init(&sc, &lazy_arena, max_x) != DAG_OK) {
        sieve_cursor_free(&sc);
        dag_arena_free(&lazy_arena);
        dag_arena_free(&oracle_arena);
        return false;
    }

    bool ok = true;
    size_t stops_checked = 0;
    size_t stops_with_unforced_right = 0;
    size_t total_unforced_frames = 0;

    while (true) {
        uint64_t x = 0;
        bool is_p = false;
        bool done = false;
        if (sieve_cursor_step_one(&sc, &x, &is_p, &done) != DAG_OK) {
            ok = false;
            break;
        }
        if (done) {
            break;
        }

        /* 1. Audit open zipper frames ahead of x */
        size_t unforced_cnt = 0;
        bool right_clean = false;
        sieve_cursor_audit_right_branches(&sc, &unforced_cnt, &right_clean);
        if (!right_clean) {
            ok = false;
            break;
        }
        if (unforced_cnt > 0) {
            stops_with_unforced_right++;
            total_unforced_frames += unforced_cnt;
        }

        /* 2. Materialize lazy prefix [0..x] and compare run-for-run with Eager Oracle [0..x] */
        NodeId lazy_pref = DAG_EMPTY_ID;
        if (sieve_cursor_materialize_prefix(&sc, &lazy_pref) != DAG_OK) {
            ok = false;
            break;
        }
        NodeId eager_pref = DAG_EMPTY_ID;
        if (dag_crop_prefix(&oracle_arena, eager_full, (u128)(x + 1), &eager_pref) != DAG_OK) {
            ok = false;
            break;
        }

        DagRun *l_runs = NULL;
        DagRun *e_runs = NULL;
        size_t l_cnt = 0;
        size_t e_cnt = 0;
        if (dag_collect_runs(&lazy_arena, lazy_pref, &l_runs, &l_cnt) != DAG_OK ||
            dag_collect_runs(&oracle_arena, eager_pref, &e_runs, &e_cnt) != DAG_OK) {
            dag_free_mem(l_runs);
            dag_free_mem(e_runs);
            ok = false;
            break;
        }

        if (l_cnt != e_cnt) {
            dag_free_mem(l_runs);
            dag_free_mem(e_runs);
            ok = false;
            break;
        }

        for (size_t i = 0; i < l_cnt; i++) {
            if (l_runs[i].is_one != e_runs[i].is_one || l_runs[i].width != e_runs[i].width) {
                ok = false;
                break;
            }
            if (i + 1 < l_cnt && l_runs[i].is_one && l_runs[i + 1].is_one) {
                ok = false;
                break;
            }
        }

        dag_free_mem(l_runs);
        dag_free_mem(e_runs);
        if (!ok) {
            break;
        }
        stops_checked++;
    }

    if (ok && (stops_checked != (size_t)(max_x - 1) || stops_with_unforced_right == 0)) {
        ok = false;
    }

    if (ok && verbose) {
        printf("  Verified %zu consecutive 1-step prefixes (x=2..%" PRIu64 "); "
               "unforced right-branch frames audited=%zu across %zu stops (100%% uncloned)\n",
               stops_checked, max_x, total_unforced_frames, stops_with_unforced_right);
    }

    sieve_cursor_free(&sc);
    dag_arena_free(&lazy_arena);
    dag_arena_free(&oracle_arena);
    return ok;
}

/* =========================================================================
 * Check 3: Clojure Sharing, Phase Isolation & 121 < 210 Guard
 * ========================================================================= */
static bool run_check3_sharing_and_121_guard(const DagFaultConfig *faults, bool verbose) {
    DagArena arena;
    if (dag_arena_init(&arena, 2048, faults) != DAG_OK) {
        return false;
    }

    /* Part A: Worked Example 1 — Period-6 root retained while extending by 5 to Period-30 */
    SieveResult res;
    if (sieve_run(&arena, 2310, NULL, NULL, &res) != DAG_OK || res.wheel_count < 5) {
        dag_arena_free(&arena);
        return false;
    }

    NodeId g6  = res.wheel_roots[1]; /* Period 6 */
    NodeId g30 = res.wheel_roots[2]; /* Period 30 */

    /* Verify G_6 runs: 0->One(1), 1->Zero, 2..4->One(3), 5->Zero */
    DagRun *g6_runs = NULL;
    size_t g6_rcnt = 0;
    if (dag_collect_runs(&arena, g6, &g6_runs, &g6_rcnt) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    bool g6_shape_ok = (g6_rcnt == 4 &&
                        g6_runs[0].is_one  && g6_runs[0].width == 1 &&
                        !g6_runs[1].is_one && g6_runs[1].width == 1 &&
                        g6_runs[2].is_one  && g6_runs[2].width == 3 &&
                        !g6_runs[3].is_one && g6_runs[3].width == 1);
    dag_free_mem(g6_runs);
    if (!g6_shape_ok) {
        dag_arena_free(&arena);
        return false;
    }

    /* Verify G_30: position 5 is 1 (fused into 2..6 of width 5 across seam, or 2..5 width 4 inside Copy 0),
     * position 11 stays 0, and Copy 1 inside repeat(G_6, 5) shares G_6 with 0 clones! */
    NodeId copy0_only = DAG_EMPTY_ID;
    u128 next_ph = 0;
    if (dag_apply_periodic_promise(&arena, g6, 5, (u128)0, &copy0_only, &next_ph) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    /* Copy 0 (0..5) must have 2..5 fused into a single One(4) leaf! */
    DagRun *c0_runs = NULL;
    size_t c0_rcnt = 0;
    if (dag_collect_runs(&arena, copy0_only, &c0_runs, &c0_rcnt) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    bool c0_fused_ok = (c0_rcnt == 3 &&
                        c0_runs[0].is_one  && c0_runs[0].width == 1 &&
                        !c0_runs[1].is_one && c0_runs[1].width == 1 &&
                        c0_runs[2].is_one  && c0_runs[2].width == 4);
    dag_free_mem(c0_runs);
    if (!c0_fused_ok) {
        dag_arena_free(&arena);
        return false;
    }

    /* Copy 1 (6..11) enters G_6 with phase (-6) mod 5 = 4 (next_ph) and must return exact NodeId `g6`! */
    uint64_t alloc_before = arena.stats.nodes_allocated;
    NodeId copy1_only = DAG_EMPTY_ID;
    if (dag_apply_periodic_promise(&arena, g6, 5, next_ph, &copy1_only, NULL) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    uint64_t alloc_after = arena.stats.nodes_allocated;
    if (copy1_only != g6 || alloc_after != alloc_before) {
        dag_arena_free(&arena);
        return false;
    }

    if (dag_lookup(&arena, g30, 5) != 1 || dag_lookup(&arena, g30, 11) != 0) {
        dag_arena_free(&arena);
        return false;
    }

    /* Retained G_6 root must still read 1 and 5 as 0 in both forward and reverse lookup order */
    static const int expected_g6_bits[6] = {1, 0, 1, 1, 1, 0};
    for (int i = 0; i < 6; i++) {
        if (dag_lookup(&arena, g6, (u128)i) != expected_g6_bits[i]) {
            dag_arena_free(&arena);
            return false;
        }
    }
    for (int i = 5; i >= 0; i--) {
        if (dag_lookup(&arena, g6, (u128)i) != expected_g6_bits[i]) {
            dag_arena_free(&arena);
            return false;
        }
    }

    /* Part B: Worked Example 2 — Across 210 -> 2,310, 121, 143, 169 are marked composite (1)
     * in Copy 0 of final_sieve_root while 210 + 121 = 331 stays 0 (prime) in Copy 1! */
    NodeId sroot = res.final_sieve_root;
    if (dag_lookup(&arena, sroot, 121) != 1 ||
        dag_lookup(&arena, sroot, 143) != 1 ||
        dag_lookup(&arena, sroot, 169) != 1 ||
        dag_lookup(&arena, sroot, 331) != 0 ||
        dag_lookup(&arena, sroot, 353) != 0 ||
        dag_lookup(&arena, sroot, 379) != 0) {
        dag_arena_free(&arena);
        return false;
    }

    if (verbose) {
        printf("  Retained G_6 (id=%u) untouched forward & reverse; Copy 1 of G_6+5 reused exact NodeId %u (0 clones); "
               "121/143/169=1 in Copy 0 while 331=0 in Copy 1\n",
               g6, copy1_only);
    }

    dag_arena_free(&arena);
    return true;
}

/* =========================================================================
 * Check 4: Just-in-Time Work & Cloning Accounting
 * ========================================================================= */
static bool run_check4_jit_accounting(void) {
    DagArena arena;
    if (dag_arena_init(&arena, 4096, NULL) != DAG_OK) {
        return false;
    }

    /* Build G_6 and verify micro-accounting invariants directly */
    NodeId g6 = DAG_EMPTY_ID;
    static const uint64_t p23[2] = {2, 3};
    if (eager_oracle_build_wheel_primes(&arena, p23, 2, false, &g6) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }

    /* 1. Extending wheel visits 0 children */
    DagStats s0 = arena.stats;
    NodeId rep5 = DAG_EMPTY_ID;
    if (dag_repeat(&arena, g6, 5, &rep5) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    if (arena.stats.zipper_steps_down != s0.zipper_steps_down) {
        dag_arena_free(&arena);
        return false;
    }

    /* 2. Promise miss (phase >= span) allocates 0 clones and visits 0 children */
    s0 = arena.stats;
    NodeId miss_out = DAG_EMPTY_ID;
    if (dag_apply_periodic_promise(&arena, g6, 11, (u128)9, &miss_out, NULL) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    if (miss_out != g6 ||
        arena.stats.nodes_allocated != s0.nodes_allocated ||
        arena.stats.branch_clones != s0.branch_clones ||
        arena.stats.zipper_steps_down != s0.zipper_steps_down ||
        arena.stats.promise_branch_skips != s0.promise_branch_skips + 1) {
        dag_arena_free(&arena);
        return false;
    }

    /* 3. Promise hit on already-marked One(3) leaf + exiting unmodified branch allocates 0 clones */
    s0 = arena.stats;
    NodeId hit_marked_out = DAG_EMPTY_ID;
    if (dag_apply_periodic_promise(&arena, g6, 5, (u128)4, &hit_marked_out, NULL) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    if (hit_marked_out != g6 ||
        arena.stats.nodes_allocated != s0.nodes_allocated ||
        arena.stats.branch_clones != s0.branch_clones ||
        arena.stats.promise_marked_hits <= s0.promise_marked_hits ||
        arena.stats.unmodified_branch_exits <= s0.unmodified_branch_exits) {
        dag_arena_free(&arena);
        return false;
    }

    /* 4. Full sieve_run(100,000) accounting check: 0 children visited on prime discovery / wheel extension */
    DagArena run_arena;
    if (dag_arena_init(&run_arena, 8192, NULL) != DAG_OK) {
        dag_arena_free(&arena);
        return false;
    }
    const uint64_t n = 100000ULL;
    SieveResult res;
    if (sieve_run(&run_arena, n, NULL, NULL, &res) != DAG_OK) {
        dag_arena_free(&run_arena);
        dag_arena_free(&arena);
        return false;
    }
    if (run_arena.stats.children_visited_on_discover_or_extend != 0 || res.prime_count != 9592ULL) {
        dag_arena_free(&run_arena);
        dag_arena_free(&arena);
        return false;
    }

    uint64_t elem_ops = dag_total_elementary_ops(&run_arena.stats);
    printf("  [n=%6" PRIu64 "] discover/extend child visits=%" PRIu64 " | "
           "clones=%" PRIu64 " | shared_reuses=%" PRIu64 " | memo_hits=%" PRIu64 " | "
           "1-merges=%" PRIu64 " | ops/n=%.2f\n",
           n,
           run_arena.stats.children_visited_on_discover_or_extend,
           run_arena.stats.branch_clones,
           run_arena.stats.unmodified_branch_exits + run_arena.stats.hash_cons_hits,
           run_arena.stats.memo_hits,
           run_arena.stats.one_merges,
           (double)elem_ops / (double)n);

    dag_arena_free(&run_arena);
    dag_arena_free(&arena);
    return true;
}

/* =========================================================================
 * Check 5: Large-Period Overflow (> 2^64) & Full Stream Parity
 * ========================================================================= */
static bool is_divisible_up_to_53(u128 x, const uint64_t *primes, size_t count) {
    for (size_t i = 0; i < count; i++) {
        if ((x % (u128)primes[i]) == 0) {
            return true;
        }
    }
    return false;
}

static bool run_check5_overflow_and_stream_parity(void) {
    static const uint64_t primes_to_53[16] = {
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53
    };

    /* Part A: Lazy wheel past 47# into 53# (> 2^64) */
    DagArena w_arena;
    if (dag_arena_init(&w_arena, 256, NULL) != DAG_OK) {
        return false;
    }
    LazyWheel lw;
    if (lazy_wheel_init(&lw, &w_arena) != DAG_OK) {
        dag_arena_free(&w_arena);
        return false;
    }

    u128 p47_primorial = 0;
    uint64_t steps_before_ext = w_arena.stats.zipper_steps_down;
    for (size_t i = 1; i < 16; i++) {
        if (lazy_wheel_extend(&lw, primes_to_53[i]) != DAG_OK) {
            dag_arena_free(&w_arena);
            return false;
        }
        if (primes_to_53[i] == 47) {
            p47_primorial = lw.period;
        }
    }
    if (w_arena.stats.zipper_steps_down != steps_before_ext) {
        dag_arena_free(&w_arena);
        return false;
    }

    /* Verify 47# < 2^64 < 53# */
    u128 u64_max_128 = (u128)UINT64_MAX;
    if (!(p47_primorial <= u64_max_128 && lw.period > u64_max_128)) {
        dag_arena_free(&w_arena);
        return false;
    }

    /* Verify queries across 47# boundary, near UINT64_MAX, and across 53# boundary (> 2^64) */
    const u128 anchors[3] = { p47_primorial, u64_max_128, lw.period };
    for (size_t a = 0; a < 3; a++) {
        u128 base = anchors[a];
        for (int delta = -250; delta <= 250; delta++) {
            if (a == 1 && delta > 0) {
                /* Also test above UINT64_MAX using u128! */
            }
            u128 pos = (delta < 0) ? (base - (u128)(-delta)) : (base + (u128)delta);
            int marked = -1;
            if (lazy_wheel_query(&lw, pos, &marked) != DAG_OK) {
                dag_arena_free(&w_arena);
                return false;
            }
            int expected = is_divisible_up_to_53(pos, primes_to_53, 16) ? 1 : 0;
            if (marked != expected) {
                dag_arena_free(&w_arena);
                return false;
            }
        }
    }

    char p53_str[64];
    format_u128(lw.period, p53_str, sizeof(p53_str));
    printf("  Extended lazy wheel to 53# = %s (> 2^64) in %zu DAG nodes; "
           "1,503 boundary & UINT64_MAX queries exact\n",
           p53_str, w_arena.node_count);
    dag_arena_free(&w_arena);

    /* Part B: Full prime output on EVERY limit 0 .. 1,000 against trial division */
    for (uint64_t lim = 0; lim <= 1000; lim++) {
        DagArena a;
        if (dag_arena_init(&a, 256, NULL) != DAG_OK) {
            return false;
        }
        SieveResult sr;
        if (sieve_run(&a, lim, NULL, NULL, &sr) != DAG_OK) {
            dag_arena_free(&a);
            return false;
        }
        uint64_t exp_cnt = 0;
        uint64_t exp_hash = 0;
        oracle_trial_division_stream(lim, &exp_cnt, &exp_hash);
        dag_arena_free(&a);
        if (sr.prime_count != exp_cnt || sr.fnv1a_hash != exp_hash) {
            return false;
        }
    }
    printf("  Verified all 1,001 limits (0..1,000) exact count + ordered FNV-1a hash vs. trial division\n");

    /* Part C: Full stream parity through 10,000,000 against independent segmented sieve */
    const uint64_t big_limit = 10000000ULL;
    DagArena big_arena;
    if (dag_arena_init(&big_arena, 65536, NULL) != DAG_OK) {
        return false;
    }
    SieveResult big_res;
    if (sieve_run(&big_arena, big_limit, NULL, NULL, &big_res) != DAG_OK) {
        dag_arena_free(&big_arena);
        return false;
    }

    uint64_t ref_cnt = 0;
    uint64_t ref_hash = 0;
    if (oracle_segmented_reference_stream(big_limit, &ref_cnt, &ref_hash) != DAG_OK) {
        dag_arena_free(&big_arena);
        return false;
    }

    if (big_res.prime_count != ref_cnt || big_res.fnv1a_hash != ref_hash || ref_cnt != 664579ULL) {
        dag_arena_free(&big_arena);
        return false;
    }

    printf("  Verified n=10,000,000 stream parity: pi(10^7)=%" PRIu64 ", FNV-1a=0x%016" PRIx64 " (exact match)\n",
           big_res.prime_count, big_res.fnv1a_hash);

    dag_arena_free(&big_arena);
    return true;
}

/* =========================================================================
 * Check 6: Deliberate Fault-Injection Negative Controls & OOM Recovery
 * ========================================================================= */
static bool run_check6_fault_injection_and_oom(void) {
    /* (a) Off-by-one phase wrap */
    DagFaultConfig f_phase;
    memset(&f_phase, 0, sizeof(f_phase));
    f_phase.fault_phase_wrap_off_by_one = true;

    bool p_c1 = run_check1_wheel_identity(&f_phase, 210, false);
    bool p_c2 = run_check2_prefix_step_audit(&f_phase, 60, false);
    bool p_c3 = run_check3_sharing_and_121_guard(&f_phase, false);
    if (p_c1 || p_c2 || p_c3) {
        return false;
    }
    printf("  Fault (a) [off-by-one phase wrap]   -> Check1=FAIL, Check2=FAIL, Check3=FAIL (all caught)\n");

    /* (b) Disabling seam merging of adjacent 1 leaves */
    DagFaultConfig f_seam;
    memset(&f_seam, 0, sizeof(f_seam));
    f_seam.fault_disable_seam_merge = true;

    bool s_c1 = run_check1_wheel_identity(&f_seam, 210, false);
    bool s_c2 = run_check2_prefix_step_audit(&f_seam, 60, false);
    bool s_c3 = run_check3_sharing_and_121_guard(&f_seam, false);
    if (s_c1 || s_c2 || s_c3) {
        return false;
    }
    printf("  Fault (b) [disable 1-seam merging]  -> Check1=FAIL, Check2=FAIL, Check3=FAIL (all caught)\n");

    /* (c) Allowing 121 to leak into reusable 210 template */
    DagFaultConfig f_leak;
    memset(&f_leak, 0, sizeof(f_leak));
    f_leak.fault_leak_early_squares = true;

    bool l_c1 = run_check1_wheel_identity(&f_leak, 210, false);
    bool l_c2 = run_check2_prefix_step_audit(&f_leak, 400, false);
    bool l_c3 = run_check3_sharing_and_121_guard(&f_leak, false);
    if (l_c1 || l_c2 || l_c3) {
        return false;
    }
    printf("  Fault (c) [leak 121 into 210 wheel] -> Check1=FAIL, Check2=FAIL, Check3=FAIL (all caught)\n");

    /* (d) Allocation-failure injection sweep (leak-free error recovery under ASan) */
    size_t oom_caught = 0;
    size_t eventually_succeeded = 0;
    for (uint64_t budget = 0; budget <= 40; budget++) {
        DagFaultConfig f_oom;
        memset(&f_oom, 0, sizeof(f_oom));
        f_oom.alloc_limit_enabled = true;
        f_oom.fail_alloc_after = budget;

        DagArena a;
        DagStatus st = dag_arena_init(&a, 64, &f_oom);
        if (st == DAG_OK) {
            SieveResult sr;
            st = sieve_run(&a, 50000, NULL, NULL, &sr);
        }
        dag_arena_free(&a);

        if (st == DAG_ERR_OOM) {
            oom_caught++;
        } else if (st == DAG_OK) {
            eventually_succeeded++;
        } else {
            return false;
        }
    }
    if (oom_caught == 0 || eventually_succeeded == 0) {
        return false;
    }
    printf("  Fault (d) [OOM injection budgets 0..40] -> %zu clean DAG_ERR_OOM recoveries, %zu full completions (0 leaks)\n",
           oom_caught, eventually_succeeded);

    return true;
}

int main(void) {
    printf("=== Pure Lazy Single-Walk Binary DAG Sieve: 6-Check Verification Suite ===\n\n");

    printf("[Check 1] Full-Period Canonical Root Identity vs. Eager Oracle (2 .. 9,699,690)...\n");
    if (!run_check1_wheel_identity(NULL, 9699690ULL, true)) {
        fprintf(stderr, "FAIL: Check 1\n");
        return 1;
    }
    printf("PASS: Check 1\n\n");

    printf("[Check 2] Step-by-1 Prefix Equivalence & Unforced Right-Branch Audit (x = 2 .. 2,600)...\n");
    if (!run_check2_prefix_step_audit(NULL, 2600ULL, true)) {
        fprintf(stderr, "FAIL: Check 2\n");
        return 1;
    }
    printf("PASS: Check 2\n\n");

    printf("[Check 3] Clojure Sharing, Phase Isolation & 121 < 210 Guard...\n");
    if (!run_check3_sharing_and_121_guard(NULL, true)) {
        fprintf(stderr, "FAIL: Check 3\n");
        return 1;
    }
    printf("PASS: Check 3\n\n");

    printf("[Check 4] Just-in-Time Work & Minimal Cloning Accounting...\n");
    if (!run_check4_jit_accounting()) {
        fprintf(stderr, "FAIL: Check 4\n");
        return 1;
    }
    printf("PASS: Check 4\n\n");

    printf("[Check 5] Large-Period Overflow (> 2^64, 53#) & Full Stream Parity (0..1,000 & 10,000,000)...\n");
    if (!run_check5_overflow_and_stream_parity()) {
        fprintf(stderr, "FAIL: Check 5\n");
        return 1;
    }
    printf("PASS: Check 5\n\n");

    printf("[Check 6] Deliberate Fault-Injection Negative Controls & Leak-Free OOM Recovery...\n");
    if (!run_check6_fault_injection_and_oom()) {
        fprintf(stderr, "FAIL: Check 6\n");
        return 1;
    }
    printf("PASS: Check 6\n\n");

    printf("ALL 6 VERIFICATION & FAULT-INJECTION SUITES PASSED.\n");
    return 0;
}
