#define _POSIX_C_SOURCE 200809L
#include "zipper_sieve.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static uint64_t mono_ns(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + (uint64_t)ts.tv_nsec;
}

static void run_scaling_table(uint64_t max_n)
{
    static const uint64_t kScales[] = {
        UINT64_C(100000),
        UINT64_C(1000000),
        UINT64_C(4000000),
        UINT64_C(16000000),
        UINT64_C(64000000),
        UINT64_C(100000000),
        UINT64_C(250000000),
        UINT64_C(1000000000)
    };

    /* Warm persistent thread pool once before timing */
    (void)zipper_sieve_count_parallel(UINT64_C(600000), 0u, NULL);

    printf("\n=== POC4 Dynamic K(N)=16^D(N) Sublinear Graph Operations & Speed ===\n");
    printf("%11s | %9s | %5s | %7s | %9s | %7s | %7s | %9s | %7s | %7s\n",
           "N", "pi(N)", "W_pb", "K(N)", "strikes/N", "lca/stk", "wcmp/st",
           "tot_ops/N", "1T(ms)", "MT(ms)");

    for (size_t i = 0; i < sizeof(kScales) / sizeof(kScales[0]); ++i) {
        uint64_t n = kScales[i];
        if (n > max_n)
            break;

        ZipperTelemetry t1;
        uint64_t t0 = mono_ns();
        uint64_t pi1 = zipper_sieve_count_parallel(n, 1u, &t1);
        uint64_t dt1 = mono_ns() - t0;

        ZipperTelemetry tmt;
        uint64_t tm0 = mono_ns();
        uint64_t pimt = zipper_sieve_count_parallel(n, 14u, &tmt);
        uint64_t dtmt = mono_ns() - tm0;

        if (pi1 != pimt || t1.wasted_hits != 0u || tmt.wasted_hits != 0u) {
            fprintf(stderr, "ERROR: 1T vs MT mismatch at N=%" PRIu64 "\n", n);
            exit(1);
        }

        double dn = (double)n;
        double dstrk = t1.deferred_strikes ? (double)t1.deferred_strikes : 1.0;
        uint64_t tot_ops = t1.deferred_strikes + t1.lca_probes +
                           t1.wide_cmps + t1.subtree_skips;
        printf("%11" PRIu64 " | %9" PRIu64 " | W_%-3u | %7u | %9.5f | %7.3f | %7.3f | %9.5f | %7.2f | %7.2f\n",
               n, pi1, t1.max_base_prime, t1.super_arity,
               (double)t1.deferred_strikes / dn,
               (double)t1.lca_probes / dstrk,
               (double)t1.wide_cmps / dstrk,
               (double)tot_ops / dn,
               (double)dt1 * 1e-6,
               (double)dtmt * 1e-6);
    }
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 4) {
        fprintf(stderr, "Usage: %s <limit> [--stats | --count [threads] | --scaling]\n", argv[0]);
        return 2;
    }
    char *end = NULL;
    unsigned long long n = strtoull(argv[1], &end, 10);
    if (!*argv[1] || *end)
        return 2;

    if (argc == 3 && strcmp(argv[2], "--scaling") == 0) {
        run_scaling_table((uint64_t)n);
        return 0;
    }

    if (argc >= 3 && strcmp(argv[2], "--count") == 0) {
        uint32_t threads = (argc == 4) ? (uint32_t)strtoul(argv[3], NULL, 10) : 0u;
        if (threads != 1u)
            (void)zipper_sieve_count_parallel(UINT64_C(600000), threads, NULL);
        ZipperTelemetry t;
        uint64_t t0 = mono_ns();
        uint64_t pi = zipper_sieve_count_parallel((uint64_t)n, threads, &t);
        uint64_t dt = mono_ns() - t0;
        uint64_t tot_ops = t.deferred_strikes + t.lca_probes + t.wide_cmps + t.subtree_skips;
        printf("limit=%llu primes=%" PRIu64 " threads=%u base_wheel=W_%u K=%u(D=%u) "
               "wide_cmps=%" PRIu64 " simd_stages=%" PRIu64 " lca_probes=%" PRIu64
               " strikes=%" PRIu64 " skips=%" PRIu64 " wasted_hits=%" PRIu64
               " ops_per_n=%.5f time_ms=%.3f peak_bytes=%zu\n",
               n, pi, t.threads_used, t.max_base_prime, t.super_arity, t.super_depth,
               t.wide_cmps, t.simd_stages, t.lca_probes,
               t.deferred_strikes, t.subtree_skips, t.wasted_hits,
               (double)tot_ops / (double)n, (double)dt * 1e-6, t.peak_memory_bytes);
        return 0;
    }

    bool stats_only = (argc == 3 && strcmp(argv[2], "--stats") == 0);
    ZipperSieve *s = zipper_sieve_open((uint64_t)n, NULL);
    if (!s)
        return 1;
    uint64_t p = 0, count = 0;
    while (zipper_sieve_next(s, (uint64_t)n, &p) == 1) {
        ++count;
        if (!stats_only)
            printf("%" PRIu64 "\n", p);
    }
    if (stats_only) {
        ZipperTelemetry t;
        zipper_sieve_telemetry(s, &t);
        printf("limit=%llu primes=%" PRIu64 " base_wheel=W_%u K=%u(D=%u) wide_cmps=%" PRIu64
               " simd_stages=%" PRIu64 " wasted_hits=%" PRIu64 " lca_probes=%" PRIu64
               " deferred_strikes=%" PRIu64 " subtree_skips=%" PRIu64
               " wide_nodes=%" PRIu64 " peak_bytes=%zu\n",
               n, count, t.max_base_prime, t.super_arity, t.super_depth,
               t.wide_cmps, t.simd_stages, t.wasted_hits,
               t.lca_probes, t.deferred_strikes, t.subtree_skips,
               t.wide_nodes_created, t.peak_memory_bytes);
    }
    zipper_sieve_close(s);
    return ferror(stdout) ? 1 : 0;
}
