#define _POSIX_C_SOURCE 200809L
#include "eager_oracle.h"
#include "sieve.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

typedef struct {
    uint64_t wraps;
    uint64_t discoveries;
    uint64_t strikes;
    uint64_t non_open_strikes;
    uint64_t first_bad_pos;
} AuditLog;

static void on_discover_cb(void *ctx, uint64_t p, const SieveHookView *v)
{
    (void)p;
    (void)v;
    AuditLog *log = ctx;
    ++log->discoveries;
}

static void on_wrap_cb(void *ctx, uint64_t p, uint32_t old_r, uint32_t new_r,
                       const SieveHookView *v)
{
    (void)p;
    (void)old_r;
    (void)new_r;
    (void)v;
    AuditLog *log = ctx;
    ++log->wraps;
}

static void on_strike_cb(void *ctx, uint64_t p, uint64_t pos, uint32_t was_open,
                         uint64_t gap_hint)
{
    (void)p;
    (void)gap_hint;
    AuditLog *log = ctx;
    ++log->strikes;
    if (!was_open) {
        if (log->non_open_strikes == 0)
            log->first_bad_pos = pos;
        ++log->non_open_strikes;
    }
}

static uint64_t now_ns(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + (uint64_t)ts.tv_nsec;
}

static void ref_sieve_stream(uint64_t limit, uint64_t **primes_out,
                             uint64_t *count_out, uint64_t *hash_out)
{
    uint8_t *comp = calloc((size_t)limit + 1u, 1u);
    uint64_t *plist = malloc(((size_t)limit / 8u + 64u) * sizeof(uint64_t));
    if (!comp || !plist)
        abort();
    uint64_t cnt = 0, h = 0;
    for (uint64_t i = 2; i <= limit; ++i) {
        if (!comp[i]) {
            plist[cnt++] = i;
            h = (h ^ i) * UINT64_C(1099511628211);
            if (i * i <= limit) {
                for (uint64_t j = i * i; j <= limit; j += i)
                    comp[j] = 1u;
            }
        }
    }
    free(comp);
    *primes_out = plist;
    *count_out = cnt;
    *hash_out = h;
}

int main(void)
{
    printf("=== 1. Step-by-1 Prefix-to-Cursor Exactness & Unforced Right-Branch Audit ===\n");
    static const uint32_t kStageCaps[8] = { 2, 3, 5, 7, 11, 13, 17, 19 };
    WheelDag oracle_dag;
    if (!wheel_dag_init(&oracle_dag, 262144u))
        return 1;
    uint32_t oracle_wheels[20] = {0};
    for (size_t i = 0; i < 8; ++i)
        oracle_wheels[kStageCaps[i]] = eager_wheel(&oracle_dag, kStageCaps[i]);

    uint64_t verified_stops = 0;
    uint64_t unforced_snapshots = 0;
    for (size_t s = 0; s < 8; ++s) {
        uint32_t cap = kStageCaps[s];
        AuditLog log = {0};
        SieveHooks hooks = {
            .ctx = &log,
            .on_discover_prime = on_discover_cb,
            .on_wrap_repeat = on_wrap_cb,
            .on_deferred_strike = on_strike_cb
        };
        ZipperWheelBuilder wb;
        if (!zipper_wheel_builder_init(&wb, NULL, cap, &hooks))
            return 1;

        for (uint64_t x = 2; x <= 2500; ++x) {
            zipper_wheel_step_to(&wb, x);
            uint32_t lazy_pref = materialize_prefix_to_cursor(&wb);
            uint32_t eager_pref = eager_wheel_crop_prefix(&oracle_dag,
                                                          oracle_wheels[wb.active_prime],
                                                          x + 1u);
            if (!inspect_no_adjacent_gaps(wb.dag, lazy_pref) ||
                !wheel_runs_equal(wb.dag, lazy_pref, &oracle_dag, eager_pref, NULL, NULL)) {
                fprintf(stderr, "FAIL: prefix mismatch at cap=%u x=%" PRIu64 " active=%u\n",
                        cap, x, wb.active_prime);
                return 1;
            }
            uint32_t unforced = 0;
            if (!inspect_right_branches_unforced(&wb, &unforced)) {
                fprintf(stderr, "FAIL: spine partition mismatch at cap=%u x=%" PRIu64 "\n",
                        cap, x);
                return 1;
            }
            if (unforced > 0)
                ++unforced_snapshots;
            ++verified_stops;
        }
        if (wb.wasted_hits != 0 || log.non_open_strikes != 0) {
            fprintf(stderr, "FAIL: wasted hits on cap=%u\n", cap);
            return 1;
        }
        zipper_wheel_builder_destroy(&wb);
    }
    printf("PASS: %llu / %llu prefix stops matched eager_wheel(active_p) run-for-run "
           "(%llu unforced right-spine snapshots, 0 wasted hits)\n\n",
           (unsigned long long)verified_stops, (unsigned long long)verified_stops,
           (unsigned long long)unforced_snapshots);

    printf("=== 2. Full-Period Canonical Root-ID & Palindromic Isomorphism (W_2..W_19) ===\n");
    for (size_t s = 0; s < 8; ++s) {
        uint32_t p = kStageCaps[s];
        WheelDag shared;
        if (!wheel_dag_init(&shared, 262144u))
            return 1;

        uint64_t t0 = now_ns();
        ZipperWheelBuilder wb;
        zipper_wheel_builder_init(&wb, &shared, p, NULL);
        uint32_t lazy_ref = zipper_wheel_finish_period(&wb);
        uint64_t lazy_ns = now_ns() - t0;
        uint32_t unique_nodes = shared.node_count - 1u;
        zipper_wheel_builder_destroy(&wb);

        uint32_t eager_ref = eager_wheel(&shared, p);
        if (lazy_ref != eager_ref) {
            fprintf(stderr, "FAIL: Root-ID mismatch on W_%u (%u vs %u)\n",
                    p, lazy_ref, eager_ref);
            return 1;
        }

        WheelDag pal_dag;
        wheel_dag_init(&pal_dag, 262144u);
        uint64_t pal_strikes = 0;
        uint64_t tp0 = now_ns();
        uint32_t pal_ref = zipper_build_palindromic_wheel(&pal_dag, p, &pal_strikes);
        uint64_t pal_ns = now_ns() - tp0;

        uint64_t opens = 0, runs = 0;
        if (!wheel_runs_equal(&shared, lazy_ref, &pal_dag, pal_ref, &opens, &runs)) {
            fprintf(stderr, "FAIL: Palindromic wheel run mismatch on W_%u\n", p);
            return 1;
        }

        printf("  W_%-2u | period=%9" PRIu64 " | phi=%7" PRIu64 " | runs=%7" PRIu64
               " | nodes=%6u (pal=%6u) | root_eq=YES | lazy=%6.2f ms | pal=%6.2f ms "
               "(pal_strikes=%" PRIu64 ")\n",
               p, wheel_extent(&shared, lazy_ref), opens, runs,
               unique_nodes, pal_dag.node_count - 1u,
               (double)lazy_ns * 1e-6, (double)pal_ns * 1e-6, pal_strikes);
        wheel_dag_destroy(&pal_dag);
        wheel_dag_destroy(&shared);
    }
    wheel_dag_destroy(&oracle_dag);
    printf("\n");

    printf("=== 3. Hook-Separated Fault-Injection Negative Controls ===\n");
    {
        AuditLog log_a = {0};
        SieveHooks hooks_a = { .ctx = &log_a, .on_deferred_strike = on_strike_cb };
        ZipperWheelBuilder wba;
        zipper_wheel_builder_init(&wba, NULL, 5u, &hooks_a);
        wba.bug_off_by_one_wrap = true;
        zipper_wheel_step_to(&wba, 40u);
        if (log_a.non_open_strikes == 0) {
            fprintf(stderr, "FAIL: Control A did not catch off-by-one wrap bug!\n");
            return 1;
        }
        printf("  PASS Control A (off-by-one wrap): caught closed-GAP strike at x=%" PRIu64 "\n",
               log_a.first_bad_pos);
        zipper_wheel_builder_destroy(&wba);

        ZipperWheelBuilder wbb;
        zipper_wheel_builder_init(&wbb, NULL, 5u, NULL);
        wbb.dag->coalesce_seams = false;
        zipper_wheel_step_to(&wbb, 10u);
        uint32_t pref_b = materialize_prefix_to_cursor(&wbb);
        if (inspect_no_adjacent_gaps(wbb.dag, pref_b)) {
            fprintf(stderr, "FAIL: Control B did not detect uncoalesced adjacent GAPs!\n");
            return 1;
        }
        printf("  PASS Control B (uncoalesced seam GAP): caught adjacent GAP leaves in [0..10]\n");
        zipper_wheel_builder_destroy(&wbb);

        AuditLog log_c = {0};
        SieveHooks hooks_c = { .ctx = &log_c, .on_deferred_strike = on_strike_cb };
        ZipperWheelBuilder wbc;
        zipper_wheel_builder_init(&wbc, NULL, 7u, &hooks_c);
        wbc.bug_wrong_source_wheel = true;
        zipper_wheel_step_to(&wbc, 100u);
        if (log_c.non_open_strikes == 0 || log_c.first_bad_pos != 63u) {
            fprintf(stderr, "FAIL: Control C expected catch at x=63, got %" PRIu64 "\n",
                    log_c.first_bad_pos);
            return 1;
        }
        printf("  PASS Control C (wrong source wheel W_2): caught wasted strike at x=%" PRIu64 " (7*9)\n\n",
               log_c.first_bad_pos);
        zipper_wheel_builder_destroy(&wbc);
    }

    printf("=== 4. Streaming ZipperSieve Verification (All-at-Once, Step-by-1, Step-by-7) ===\n");
    {
        const uint64_t limit = UINT64_C(2000000);
        uint64_t *ref_primes = NULL, ref_cnt = 0, ref_hash = 0;
        ref_sieve_stream(limit, &ref_primes, &ref_cnt, &ref_hash);

        ZipperSieve *sa = zipper_sieve_open(limit, NULL);
        uint64_t p = 0, cnt = 0, h = 0;
        while (zipper_sieve_next(sa, limit, &p) == 1) {
            if (cnt >= ref_cnt || p != ref_primes[cnt]) {
                fprintf(stderr, "FAIL: streaming mismatch at idx=%llu (got %llu, expected %llu)\n",
                        (unsigned long long)cnt, (unsigned long long)p,
                        (unsigned long long)(cnt < ref_cnt ? ref_primes[cnt] : 0));
                return 1;
            }
            ++cnt;
            h = (h ^ p) * UINT64_C(1099511628211);
        }
        ZipperTelemetry tel;
        zipper_sieve_telemetry(sa, &tel);
        if (cnt != ref_cnt || h != ref_hash || tel.wasted_hits != 0)
            return 1;
        printf("  PASS All-at-once (N=2,000,000, K=%u): pi=%llu, hash=0x%016llx, wide_cmps=%llu, "
               "lca_probes=%llu, wasted_hits=%llu, peak=%.2f MiB\n",
               tel.super_arity, (unsigned long long)cnt, (unsigned long long)h,
               (unsigned long long)tel.wide_cmps, (unsigned long long)tel.lca_probes,
               (unsigned long long)tel.wasted_hits,
               (double)tel.peak_memory_bytes / (1024.0 * 1024.0));
        zipper_sieve_close(sa);

        ZipperTelemetry tel_c;
        uint64_t cnt_fast = zipper_sieve_count(limit, &tel_c);
        if (cnt_fast != ref_cnt || tel_c.wasted_hits != 0) {
            fprintf(stderr, "FAIL: count mismatch (got %llu vs %llu, wasted=%llu)\n",
                    (unsigned long long)cnt_fast, (unsigned long long)ref_cnt,
                    (unsigned long long)tel_c.wasted_hits);
            return 1;
        }
        printf("  PASS Subtree-Skipping Counter (N=2,000,000, %uT, K=%u): pi=%llu, skips=%llu, wasted_hits=%llu\n",
               tel_c.threads_used, tel_c.super_arity, (unsigned long long)cnt_fast,
               (unsigned long long)tel_c.subtree_skips,
               (unsigned long long)tel_c.wasted_hits);

        const uint64_t step1_lim = UINT64_C(500000);
        ZipperSieve *s1 = zipper_sieve_open(0, NULL);
        uint64_t c1 = 0;
        for (uint64_t step = 0; step <= step1_lim; ++step) {
            while (zipper_sieve_next(s1, step, &p) == 1) {
                if (p != ref_primes[c1])
                    return 1;
                ++c1;
            }
        }
        ZipperTelemetry tel1;
        zipper_sieve_telemetry(s1, &tel1);
        if (tel1.wasted_hits != 0)
            return 1;
        printf("  PASS Unbounded Step-by-1 (500,001 calls): pi=%llu, wasted_hits=%llu\n",
               (unsigned long long)c1, (unsigned long long)tel1.wasted_hits);
        zipper_sieve_close(s1);

        ZipperSieve *s7 = zipper_sieve_open(0, NULL);
        uint64_t c7 = 0, h7 = 0;
        for (uint64_t step = 0; ; step += 7u) {
            uint64_t cur_lim = step > limit ? limit : step;
            while (zipper_sieve_next(s7, cur_lim, &p) == 1) {
                if (p != ref_primes[c7])
                    return 1;
                ++c7;
                h7 = (h7 ^ p) * UINT64_C(1099511628211);
            }
            if (cur_lim == limit)
                break;
        }
        ZipperTelemetry tel7;
        zipper_sieve_telemetry(s7, &tel7);
        if (c7 != ref_cnt || h7 != ref_hash || tel7.wasted_hits != 0)
            return 1;
        printf("  PASS Unbounded Step-by-7 (N=2,000,000): pi=%llu, wasted_hits=%llu\n\n",
               (unsigned long long)c7, (unsigned long long)tel7.wasted_hits);
        zipper_sieve_close(s7);

        printf("=== 5. Parallel Slab Iterator & Multi-Thread Exactness Audit ===\n");
        sieve *pub_it = NULL;
        if (sieve_create(limit, &pub_it) != SIEVE_OK)
            return 1;
        uint64_t pub_cnt = 0, pub_hash = 0;
        while (sieve_next(pub_it, &p) == SIEVE_OK) {
            if (pub_cnt >= ref_cnt || p != ref_primes[pub_cnt])
                return 1;
            ++pub_cnt;
            pub_hash = (pub_hash ^ p) * UINT64_C(1099511628211);
        }
        sieve_destroy(pub_it);
        if (pub_cnt != ref_cnt || pub_hash != ref_hash)
            return 1;

        static const uint32_t kThreadSweep[5] = { 1u, 2u, 4u, 8u, 14u };
        ZipperTelemetry t_base = {0};
        for (size_t ti = 0; ti < 5u; ++ti) {
            ZipperTelemetry tt;
            uint64_t c_par = zipper_sieve_count_parallel(UINT64_C(8000000), kThreadSweep[ti], &tt);
            if (c_par != UINT64_C(539777) || tt.wasted_hits != 0u)
                return 1;
            if (ti == 0)
                t_base = tt;
            else if (tt.deferred_strikes != t_base.deferred_strikes)
                return 1;
        }
        printf("  PASS Public Parallel Slab Iterator (N=2,000,000) & 1/2/4/8/14-Thread Sweep "
               "(N=8,000,000, K=%u, strikes=%llu identical across all thread counts, wasted_hits=0)\n\n",
               t_base.super_arity, (unsigned long long)t_base.deferred_strikes);

        printf("=== 6. POC4 Dynamic Branching Sweep (D=1..5 -> K=16, 256, 4096, 65536, 1048576) ===\n");
        for (uint32_t d = 1u; d <= 5u; ++d) {
            char d_buf[8];
            snprintf(d_buf, sizeof(d_buf), "%u", d);
            setenv("ZIPPER_SUPER_DEPTH", d_buf, 1);

            ZipperTelemetry td1, td8;
            uint64_t cd1 = zipper_sieve_count_parallel(limit, 1u, &td1);
            uint64_t cd8 = zipper_sieve_count_parallel(limit, 8u, &td8);

            sieve *dit = NULL;
            if (sieve_create(limit, &dit) != SIEVE_OK)
                return 1;
            uint64_t d_cnt = 0, d_hash = 0;
            while (sieve_next(dit, &p) == SIEVE_OK) {
                if (d_cnt >= ref_cnt || p != ref_primes[d_cnt])
                    return 1;
                ++d_cnt;
                d_hash = (d_hash ^ p) * UINT64_C(1099511628211);
            }
            sieve_destroy(dit);

            if (cd1 != ref_cnt || cd8 != ref_cnt || d_cnt != ref_cnt ||
                d_hash != ref_hash || td1.wasted_hits != 0u || td8.wasted_hits != 0u) {
                fprintf(stderr, "FAIL: Dynamic depth D=%u mismatch!\n", d);
                return 1;
            }
            printf("  PASS D=%u (K=%7u): pi=%llu, stream_hash=OK, wcmp/strike=%.3f, wasted_hits=0\n",
                   d, td1.super_arity, (unsigned long long)cd1,
                   (double)td1.wide_cmps / (double)td1.deferred_strikes);
        }
        unsetenv("ZIPPER_SUPER_DEPTH");

        /* Verify >2000-bit asymptotic law grows unboundedly without cap */
        uint32_t d64 = wide_dag_super_depth_for_bits(64u);
        uint32_t d256 = wide_dag_super_depth_for_bits(256u);
        uint32_t d2048 = wide_dag_super_depth_for_bits(2048u);
        uint32_t d65536 = wide_dag_super_depth_for_bits(65536u);
        if (!(d64 < d256 && d256 < d2048 && d2048 < d65536)) {
            fprintf(stderr, "FAIL: super_depth_for_bits did not grow strictly!\n");
            return 1;
        }
        printf("  PASS Uncapped >2000-bit Scaling Law: D(2^64)=%u, D(2^256)=%u, D(2^2048)=%u, D(2^65536)=%u\n",
               d64, d256, d2048, d65536);

        free(ref_primes);
    }

    printf("\nALL ZIPPER WHEEL SIEVE CHECKS PASSED.\n");
    return 0;
}
