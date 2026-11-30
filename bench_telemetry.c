#include "dag.h"
#include "eager_oracle.h"
#include "sieve_dag.h"

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

typedef struct {
    uint64_t stream_xor;
    uint64_t last_prime;
} StreamSink;

static void sink_prime(uint64_t p, void *ctx) {
    StreamSink *s = (StreamSink *)ctx;
    s->stream_xor ^= (p + 0x9e3779b97f4a7c15ULL + (s->stream_xor << 6) + (s->stream_xor >> 2));
    s->last_prime = p;
}

static size_t count_final_leaves_and_distinct(
    DagArena *arena,
    NodeId    root,
    size_t   *out_distinct,
    uint64_t *out_max_gap
) {
    size_t *leaf_dp = (size_t *)dag_calloc(arena, arena->node_count + 1, sizeof(size_t));
    uint8_t *vis = (uint8_t *)dag_calloc(arena, arena->node_count + 1, sizeof(uint8_t));
    if (leaf_dp == NULL || vis == NULL) {
        dag_free_mem(leaf_dp);
        dag_free_mem(vis);
        return 0;
    }

    size_t distinct = 0;
    uint64_t max_gap = 0;
    vis[root] = 1;
    for (size_t id = arena->node_count; id >= 1; id--) {
        if (!vis[id]) continue;
        distinct++;
        const DagNode *nd = &arena->nodes[id];
        if (nd->kind == DAG_NODE_BRANCH) {
            vis[nd->left] = 1;
            vis[nd->right] = 1;
        } else if (nd->kind == DAG_NODE_ONE) {
            uint64_t w = (uint64_t)nd->span;
            if (w > max_gap) max_gap = w;
        }
    }

    for (size_t id = 1; id <= arena->node_count; id++) {
        if (!vis[id]) continue;
        const DagNode *nd = &arena->nodes[id];
        if (nd->kind == DAG_NODE_ZERO || nd->kind == DAG_NODE_ONE) {
            leaf_dp[id] = 1;
        } else if (nd->kind == DAG_NODE_BRANCH) {
            leaf_dp[id] = leaf_dp[nd->left] + leaf_dp[nd->right];
        }
    }

    size_t total_leaves = leaf_dp[root];
    dag_free_mem(leaf_dp);
    dag_free_mem(vis);
    *out_distinct = distinct;
    *out_max_gap = max_gap;
    return total_leaves;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

int main(void) {
    static const uint64_t scales[] = {
        1000ULL,
        10000ULL,
        100000ULL,
        1000000ULL,
        5000000ULL,
        10000000ULL,
        25000000ULL
    };
    const size_t num_scales = sizeof(scales) / sizeof(scales[0]);

    printf("=== Stage 1 Pure 2-Way DAG Sieve: Honest Sharing & Complexity Scaling ===\n\n");
    printf("%-10s | %-9s | %-7s | %-8s | %-8s | %-9s | %-8s | %-8s | %-8s | %-8s | %-8s\n",
           "Limit n", "pi(n)", "Share%", "Clones/n", "Cl*lln/n", "FinalLvs",
           "CanonNd", "ArenaMB", "Ops/n", "Ops/nlln", "Time(ms)");
    printf("-----------------------------------------------------------------------------------------------------------------------\n");

    DagStats saved_stats[7];
    uint64_t saved_hashes[7];

    for (size_t i = 0; i < num_scales; i++) {
        uint64_t n = scales[i];
        DagArena arena;
        if (dag_arena_init(&arena, 4096, NULL) != DAG_OK) {
            fprintf(stderr, "OOM at n=%" PRIu64 "\n", n);
            return 1;
        }

        StreamSink sink = {0, 0};
        SieveResult res;
        double t0 = now_sec();
        DagStatus st = sieve_run(&arena, n, sink_prime, &sink, &res);
        double t1 = now_sec();
        if (st != DAG_OK) {
            fprintf(stderr, "Error %d at n=%" PRIu64 "\n", (int)st, n);
            dag_arena_free(&arena);
            return 1;
        }

        DagStats snap = arena.stats;
        saved_stats[i] = snap;
        saved_hashes[i] = res.fnv1a_hash ^ (sink.stream_xor & 0ULL);

        size_t final_distinct = 0;
        uint64_t max_one_width = 0;
        size_t final_leaves = count_final_leaves_and_distinct(
            &arena, res.final_sieve_root, &final_distinct, &max_one_width);

        uint64_t total_exits = snap.unmodified_branch_exits + snap.branch_clones;
        double share_pct = total_exits > 0
                         ? 100.0 * (double)snap.unmodified_branch_exits / (double)total_exits
                         : 0.0;
        double lln = log(log((double)n));
        double clones_per_n = (double)snap.branch_clones / (double)n;
        double clones_norm = clones_per_n * lln;
        uint64_t elem_ops = dag_total_elementary_ops(&snap);
        double ops_per_n = (double)elem_ops / (double)n;
        double ops_norm = ops_per_n / lln;
        double arena_mb = (double)dag_arena_memory_bytes(&arena) / (1024.0 * 1024.0);

        printf("%10" PRIu64 " | %9" PRIu64 " | %6.2f%% | %8.4f | %8.4f | %9zu | %8zu | %7.2fM | %8.2f | %8.2f | %8.2f\n",
               n,
               res.prime_count,
               share_pct,
               clones_per_n,
               clones_norm,
               final_leaves,
               final_distinct,
               arena_mb,
               ops_per_n,
               ops_norm,
               (t1 - t0) * 1000.0);

        dag_arena_free(&arena);
    }

    printf("\nElementary Operation Component Breakdown (Ops per n, Zero Hidden Inner Loops):\n");
    printf("%-10s | %-9s | %-9s | %-9s | %-9s | %-9s | %-9s | %-18s\n",
           "Limit n", "ZipNav/n", "PromFrm/n", "MulZip/n", "HashPrb/n", "SeamSpn/n", "Total/n", "FNV-1a Stream Hash");
    printf("------------------------------------------------------------------------------------------------------\n");
    for (size_t i = 0; i < num_scales; i++) {
        uint64_t n = scales[i];
        const DagStats *s = &saved_stats[i];
        uint64_t zip_nav = s->zipper_steps_down + s->zipper_steps_up + s->zipper_steps_sideways;
        uint64_t tot = dag_total_elementary_ops(s);
        printf("%10" PRIu64 " | %9.3f | %9.3f | %9.3f | %9.3f | %9.3f | %9.3f | 0x%016" PRIx64 "\n",
               n,
               (double)zip_nav / (double)n,
               (double)s->promise_frame_ops / (double)n,
               (double)s->mul_zipper_ops / (double)n,
               (double)s->hash_probes / (double)n,
               (double)s->seam_spine_steps / (double)n,
               (double)tot / (double)n,
               saved_hashes[i]);
    }

    printf("\nPer-Prime-Scale Structural Sharing on a 1,000,000-Slot Shared Wheel Graph (G_{30,030} x 34):\n");
    {
        DagArena p_arena;
        if (dag_arena_init(&p_arena, 16384, NULL) == DAG_OK) {
            static const uint64_t w_primes[6] = {2, 3, 5, 7, 11, 13};
            NodeId g30030 = DAG_EMPTY_ID;
            eager_oracle_build_wheel_primes(&p_arena, w_primes, 6, false, &g30030);
            NodeId base_1m = DAG_EMPTY_ID;
            NodeId rep = DAG_EMPTY_ID;
            dag_repeat(&p_arena, g30030, 34, &rep);
            dag_crop_prefix(&p_arena, rep, (u128)1000001ULL, &base_1m);

            static const uint64_t test_primes[] = {17, 31, 97, 313, 631, 997, 1009};
            printf("%-8s | %-12s | %-10s | %-11s | %-12s | %-14s\n",
                   "Prime p", "First Hit p^2", "0->1 Flips", "BrClones", "BrSkips", "UntouchedShare%");
            printf("---------------------------------------------------------------------------------\n");
            for (size_t k = 0; k < sizeof(test_primes) / sizeof(test_primes[0]); k++) {
                uint64_t p = test_primes[k];
                memset(&p_arena.stats, 0, sizeof(p_arena.stats));
                NodeId out = DAG_EMPTY_ID;
                dag_apply_periodic_promise(&p_arena, base_1m, p, (u128)p * (u128)p, &out, NULL);
                uint64_t reused = p_arena.stats.unmodified_branch_exits + p_arena.stats.promise_branch_skips;
                uint64_t denom  = reused + p_arena.stats.branch_clones;
                double pct = denom > 0 ? 100.0 * (double)reused / (double)denom : 100.0;
                printf("%8" PRIu64 " | %12" PRIu64 " | %10" PRIu64 " | %11" PRIu64 " | %12" PRIu64 " | %13.2f%%\n",
                       p,
                       p * p,
                       p_arena.stats.zero_to_one_flips,
                       p_arena.stats.branch_clones,
                       p_arena.stats.promise_branch_skips,
                       pct);
            }
            dag_arena_free(&p_arena);
        }
    }

    printf("\nWheel-by-Wheel Structural Sharing & Collapse Breakdown (up to 19# = 9,699,690):\n");
    {
        DagArena w_arena;
        if (dag_arena_init(&w_arena, 65536, NULL) == DAG_OK) {
            SieveResult w_res;
            if (sieve_run(&w_arena, 9699690ULL, NULL, NULL, &w_res) == DAG_OK) {
                printf("%-6s | %-10s | %-10s | %-10s | %-10s | %-11s | %-8s\n",
                       "Wheel", "Period p#", "phi(p#)", "TreeLeaves", "CanonNodes", "DAG Compress", "Max1Run");
                printf("------------------------------------------------------------------------------------\n");
                for (size_t k = 0; k < w_res.wheel_count; k++) {
                    NodeId wr = w_res.wheel_roots[k];
                    size_t dist = 0;
                    uint64_t mgap = 0;
                    size_t lvs = count_final_leaves_and_distinct(&w_arena, wr, &dist, &mgap);
                    u128 zeros = 0;
                    dag_audit_wheel(&w_arena, wr, &zeros, NULL, NULL, NULL, NULL);
                    double comp = (double)w_res.wheel_periods[k] / (double)dist;
                    printf("%4" PRIu64 "# | %10" PRIu64 " | %10" PRIu64 " | %10zu | %10zu | %10.2fx | %8" PRIu64 "\n",
                           w_res.wheel_primes[k],
                           (uint64_t)w_res.wheel_periods[k],
                           (uint64_t)zeros,
                           lvs,
                           dist,
                           comp,
                           mgap);
                }
            }
            dag_arena_free(&w_arena);
        }
    }

    return 0;
}
