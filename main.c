#define _POSIX_C_SOURCE 200809L
#include "sieve.h"

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static uint64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + (uint64_t)ts.tv_nsec;
}

static inline uint64_t fnv1a_step(uint64_t h, uint64_t p) {
    return (h ^ p) * UINT64_C(1099511628211);
}

static void run_segmented_1t(uint64_t limit, uint64_t *out_cnt, uint64_t *out_hash, double *out_ms) {
    enum { SEGMENT = 32768 };
    uint64_t t0 = now_ns();
    uint64_t cnt = 0ULL;
    uint64_t h = 0ULL;
    if (limit >= 2ULL) {
        uint64_t base_limit = 1ULL;
        while ((base_limit + 1ULL) <= limit / (base_limit + 1ULL)) {
            base_limit++;
        }
        unsigned char *base = (unsigned char *)calloc((size_t)(base_limit + 1ULL), 1U);
        uint64_t *primes = (uint64_t *)malloc((size_t)(base_limit + 1ULL) * sizeof(uint64_t));
        uint64_t *nexts = (uint64_t *)malloc((size_t)(base_limit + 1ULL) * sizeof(uint64_t));
        unsigned char *marked = (unsigned char *)malloc(SEGMENT);
        if (!base || !primes || !nexts || !marked) {
            abort();
        }
        size_t np = 0U;
        for (uint64_t p = 3ULL; p <= base_limit; p += 2ULL) {
            if (!base[p]) {
                primes[np] = p;
                nexts[np] = p * p;
                np++;
                for (uint64_t x = p * p; x <= base_limit; x += 2ULL * p) {
                    base[x] = 1U;
                }
            }
        }
        cnt++;
        h = fnv1a_step(h, 2ULL);
        for (uint64_t lo = 3ULL; lo <= limit; lo += 2ULL * SEGMENT) {
            uint64_t hi = lo + 2ULL * (SEGMENT - 1U);
            if (hi > limit) {
                hi = limit;
            }
            memset(marked, 0, SEGMENT);
            for (size_t j = 0U; j < np; j++) {
                uint64_t p = primes[j];
                if (p * p > hi) {
                    break;
                }
                uint64_t x = nexts[j];
                for (; x <= hi; x += 2ULL * p) {
                    marked[(x - lo) >> 1U] = 1U;
                }
                nexts[j] = x;
            }
            for (uint64_t x = lo; x <= hi; x += 2ULL) {
                if (!marked[(x - lo) >> 1U]) {
                    cnt++;
                    h = fnv1a_step(h, x);
                }
            }
        }
        free(marked);
        free(nexts);
        free(primes);
        free(base);
    }
    *out_ms = (double)(now_ns() - t0) * 1e-6;
    *out_cnt = cnt;
    *out_hash = h;
}

static SieveStats run_poc5_1t(uint64_t limit, uint64_t *out_cnt, uint64_t *out_hash, double *out_ms) {
    uint64_t t0 = now_ns();
    sieve *it = NULL;
    if (sieve_create(limit, &it) != SIEVE_OK) {
        abort();
    }
    uint64_t cnt = 0ULL;
    uint64_t h = 0ULL;
    const uint64_t *slab = NULL;
    size_t n = 0U;
    while ((n = sieve_next_slab(it, &slab)) > 0U) {
        for (size_t i = 0U; i < n; i++) {
            cnt++;
            h = fnv1a_step(h, slab[i]);
        }
    }
    SieveStats st = sieve_get_stats(it);
    sieve_destroy(it);
    *out_ms = (double)(now_ns() - t0) * 1e-6;
    *out_cnt = cnt;
    *out_hash = h;
    return st;
}

int main(int argc, char **argv) {
    uint64_t max_n = 100000000ULL;
    bool scaling = false;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--scaling") == 0) {
            scaling = true;
        } else {
            max_n = strtoull(argv[i], NULL, 10);
        }
    }

    if (!scaling) {
        uint64_t sc = 0ULL, sh = 0ULL, pc = 0ULL, ph = 0ULL;
        double sms = 0.0, pms = 0.0;
        run_segmented_1t(max_n, &sc, &sh, &sms);
        SieveStats st = run_poc5_1t(max_n, &pc, &ph, &pms);
        if (sc != pc || sh != ph || st.wasted_hits != 0ULL) {
            fprintf(stderr, "Verification failed!\n");
            return EXIT_FAILURE;
        }
        double ll = (max_n >= 16ULL) ? log(log((double)max_n)) : 1.0;
        double ops_per_n = (max_n > 0ULL) ? ((double)st.elem_ops / (double)max_n) : 0.0;
        printf("N                   : %" PRIu64 "\n", max_n);
        printf("Completed Wheel     : W_%" PRIu32 " (B = %" PRIu32 ", phi(B) = %" PRIu32 ")\n",
               st.wheel_p_b, st.wheel_B, st.wheel_phi);
        printf("2-Level Repeat Dir  : C = %" PRIu64 " copies, M_1 = %" PRIu32 ", peak_pages = %" PRIu32 "\n",
               st.repeat_copies, st.macro_blocks, st.peak_active_pages);
        printf("Primes Emitted pi(N): %" PRIu64 " (FNV-1a 0x%016" PRIx64 ")\n", pc, ph);
        printf("Composite Strikes   : %" PRIu64 " (wasted_hits = %" PRIu64 ", peak_walks = %" PRIu64 ")\n",
               st.composite_strikes, st.wasted_hits, st.peak_active_walks);
        printf("Word-RAM elem_ops   : %" PRIu64 " (ops/N = %.4f | ops*ln(ln(N))/N = %.4f)\n",
               st.elem_ops, ops_per_n, ops_per_n * ll);
        printf("1T Wall Time        : poc5 = %.2f ms | segmented = %.2f ms\n", pms, sms);
        return EXIT_SUCCESS;
    }

    static const uint64_t pts[] = {
        100000ULL, 500000ULL, 1000000ULL, 2000000ULL, 5000000ULL,
        10000000ULL, 25000000ULL, 50000000ULL, 100000000ULL, 250000000ULL, 1000000000ULL
    };
    printf("          N |      B |     pi(N) | Ordered FNV-1a     | seg1T ms | poc5 1T ms | wasted | ops / N | ops*ll/N\n");
    for (size_t i = 0U; i < sizeof(pts) / sizeof(pts[0]); i++) {
        if (pts[i] > max_n) {
            break;
        }
        uint64_t sc = 0ULL, sh = 0ULL, pc = 0ULL, ph = 0ULL;
        double sms = 0.0, pms = 0.0;
        run_segmented_1t(pts[i], &sc, &sh, &sms);
        SieveStats st = run_poc5_1t(pts[i], &pc, &ph, &pms);
        if (sc != pc || sh != ph || st.wasted_hits != 0ULL) {
            fprintf(stderr, "FAIL at N=%" PRIu64 "\n", pts[i]);
            return EXIT_FAILURE;
        }
        double ll = log(log((double)pts[i]));
        double opn = (double)st.elem_ops / (double)pts[i];
        printf("%11" PRIu64 " | %6" PRIu32 " | %9" PRIu64 " | 0x%016" PRIx64 " | %8.2f | %10.2f | %6" PRIu64 " | %7.4f | %8.4f\n",
               pts[i], st.wheel_B, pc, ph, sms, pms, st.wasted_hits, opn, opn * ll);
    }
    return EXIT_SUCCESS;
}
