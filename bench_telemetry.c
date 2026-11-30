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

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

typedef struct {
    uint64_t prime_count;
    uint64_t fnv1a_hash;
    DagStats stats;
    double   elapsed_ms;
    size_t   arena_bytes;
} BenchRun;

static int run_single(uint64_t n, unsigned jump_depth, uint64_t min_span, BenchRun *out) {
    DagArena arena;
    if (dag_arena_init(&arena, 4096, NULL) != DAG_OK) {
        return -1;
    }
    arena.upper_jump_depth = jump_depth;
    arena.min_jump_span = min_span;

    StreamSink sink = {0, 0};
    SieveResult res;
    double t0 = now_sec();
    DagStatus st = sieve_run(&arena, n, sink_prime, &sink, &res);
    double t1 = now_sec();
    if (st != DAG_OK) {
        dag_arena_free(&arena);
        return -1;
    }

    out->prime_count = res.prime_count;
    out->fnv1a_hash = res.fnv1a_hash ^ (sink.stream_xor & 0ULL);
    out->stats = arena.stats;
    out->elapsed_ms = (t1 - t0) * 1000.0;
    out->arena_bytes = dag_arena_memory_bytes(&arena);
    dag_arena_free(&arena);
    return 0;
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

    printf("=== Stage 1 (2-Way) vs. Stage 2 (Word-Scale B(n)=2^D(n) Upper Jumps) Head-to-Head ===\n\n");
    printf("%-10s | %-6s | %-9s | %-9s | %-9s | %-9s | %-8s | %-9s | %-9s\n",
           "Limit n", "B(n)", "S1 Prom/n", "S2 Prom/n", "S1 Ops/n", "S2 Ops/n",
           "OpSave%", "S1 ms", "S2 ms");
    printf("-----------------------------------------------------------------------------------------------------\n");

    for (size_t i = 0; i < num_scales; i++) {
        uint64_t n = scales[i];
        BenchRun s1, s2;
        if (run_single(n, 1, 128, &s1) != 0 || run_single(n, 0, 32, &s2) != 0) {
            fprintf(stderr, "Benchmark failed at n=%" PRIu64 "\n", n);
            return 1;
        }
        if (s1.prime_count != s2.prime_count || s1.fnv1a_hash != s2.fnv1a_hash) {
            fprintf(stderr, "Hash mismatch between Stage 1 and Stage 2 at n=%" PRIu64 "!\n", n);
            return 1;
        }

        DagArena tmp;
        memset(&tmp, 0, sizeof(tmp));
        unsigned d = dag_choose_jump_depth(&tmp, n);
        unsigned fanout_b = 1u << d;

        double s1_prom = (double)s1.stats.promise_frame_ops / (double)n;
        double s2_prom = (double)s2.stats.promise_frame_ops / (double)n;
        double s1_ops  = (double)dag_total_elementary_ops(&s1.stats) / (double)n;
        double s2_ops  = (double)dag_total_elementary_ops(&s2.stats) / (double)n;
        double save_pct = 100.0 * (s1_ops - s2_ops) / s1_ops;

        printf("%10" PRIu64 " | %5uw | %9.3f | %9.3f | %9.3f | %9.3f | %7.2f%% | %9.2f | %9.2f\n",
               n, fanout_b, s1_prom, s2_prom, s1_ops, s2_ops, save_pct, s1.elapsed_ms, s2.elapsed_ms);
    }

    printf("\n=== Upper Branching Fanout Sweep at n = 10,000,000 (Exact Same Canonical DAG & FNV-1a) ===\n\n");
    printf("%-12s | %-9s | %-9s | %-9s | %-9s | %-9s | %-9s | %-9s\n",
           "Upper Fanout", "ZipNav/n", "PromFrm/n", "MulZip/n", "JmpBld/n", "Total/n", "Time(ms)", "FNV-1a Check");
    printf("------------------------------------------------------------------------------------------------------\n");
    for (unsigned depth = 1; depth <= 6; depth++) {
        BenchRun r;
        if (run_single(10000000ULL, depth, 32, &r) != 0) {
            return 1;
        }
        uint64_t n = 10000000ULL;
        uint64_t zip_nav = r.stats.zipper_steps_down + r.stats.zipper_steps_up + r.stats.zipper_steps_sideways;
        uint64_t tot = dag_total_elementary_ops(&r.stats);
        printf("B = %2u (D=%u) | %9.3f | %9.3f | %9.3f | %9.4f | %9.3f | %9.2f | 0x%016" PRIx64 "\n",
               (1u << depth),
               depth,
               (double)zip_nav / (double)n,
               (double)r.stats.promise_frame_ops / (double)n,
               (double)r.stats.mul_zipper_ops / (double)n,
               (double)r.stats.jump_build_steps / (double)n,
               (double)tot / (double)n,
               r.elapsed_ms,
               r.fnv1a_hash);
    }

    return 0;
}
