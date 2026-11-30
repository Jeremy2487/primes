#include "sieve.h"
#include "wheel_dag.h"

#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t fnv1a_step(uint64_t h, uint64_t p) {
    return (h ^ p) * UINT64_C(1099511628211);
}

static void segmented_oracle(uint64_t limit, uint64_t *out_cnt, uint64_t *out_hash) {
    enum { SEGMENT = 32768 };
    uint64_t cnt = 0ULL, h = 0ULL;
    if (limit >= 2ULL) {
        uint64_t bl = 1ULL;
        while ((bl + 1ULL) <= limit / (bl + 1ULL)) {
            bl++;
        }
        unsigned char *base = (unsigned char *)calloc((size_t)(bl + 1ULL), 1U);
        uint64_t *pr = (uint64_t *)malloc((size_t)(bl + 1ULL) * sizeof(uint64_t));
        uint64_t *nx = (uint64_t *)malloc((size_t)(bl + 1ULL) * sizeof(uint64_t));
        unsigned char *mk = (unsigned char *)malloc(SEGMENT);
        size_t np = 0U;
        for (uint64_t p = 3ULL; p <= bl; p += 2ULL) {
            if (!base[p]) {
                pr[np] = p;
                nx[np] = p * p;
                np++;
                for (uint64_t x = p * p; x <= bl; x += 2ULL * p) {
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
            memset(mk, 0, SEGMENT);
            for (size_t j = 0U; j < np; j++) {
                uint64_t p = pr[j];
                if (p * p > hi) {
                    break;
                }
                uint64_t x = nx[j];
                for (; x <= hi; x += 2ULL * p) {
                    mk[(x - lo) >> 1U] = 1U;
                }
                nx[j] = x;
            }
            for (uint64_t x = lo; x <= hi; x += 2ULL) {
                if (!mk[(x - lo) >> 1U]) {
                    cnt++;
                    h = fnv1a_step(h, x);
                }
            }
        }
        free(mk);
        free(nx);
        free(pr);
        free(base);
    }
    *out_cnt = cnt;
    *out_hash = h;
}

static void verify_config(uint64_t limit, uint64_t max_B, int32_t max_tpl) {
    uint64_t ref_c = 0ULL, ref_h = 0ULL;
    segmented_oracle(limit, &ref_c, &ref_h);

    sieve *it = NULL;
    if (sieve_create_configured(limit, max_B, max_tpl, &it) != SIEVE_OK) {
        fprintf(stderr, "FAIL: sieve_create_configured(%" PRIu64 ")\n", limit);
        exit(EXIT_FAILURE);
    }
    if (!sieve_verify_gap_hierarchy(it)) {
        fprintf(stderr, "FAIL: L0/L1/L2 gap hierarchy invariant broken at n=%" PRIu64 "\n", limit);
        exit(EXIT_FAILURE);
    }

    uint64_t cnt = 0ULL, h = 0ULL, prev = 0ULL, p = 0ULL;
    sieve_status st;
    while ((st = sieve_next(it, &p)) == SIEVE_OK) {
        if (cnt > 0ULL && p <= prev) {
            fprintf(stderr, "FAIL: ordering violation at n=%" PRIu64 "\n", limit);
            exit(EXIT_FAILURE);
        }
        prev = p;
        cnt++;
        h = fnv1a_step(h, p);
    }
    SieveStats stats = sieve_get_stats(it);
    sieve_destroy(it);

    if (st != SIEVE_END || cnt != ref_c || h != ref_h || stats.wasted_hits != 0ULL) {
        fprintf(stderr, "FAIL: mismatch at n=%" PRIu64 " B=%" PRIu64 " tpl=%d (got %" PRIu64 ", want %" PRIu64 ", wasted=%" PRIu64 ")\n",
                limit, max_B, max_tpl, cnt, ref_c, stats.wasted_hits);
        exit(EXIT_FAILURE);
    }
}

int main(void) {
    for (uint64_t n = 0ULL; n <= 1000ULL; n++) {
        verify_config(n, 0ULL, -1);
        verify_config(n, 210ULL, 3);
    }
    printf("PASS exhaustive boundary limits n = 0 .. 1000 (dynamic + forced templates)\n");

    static const uint64_t wheels[] = { 6ULL, 30ULL, 210ULL, 2310ULL, 30030ULL };
    for (size_t i = 0U; i < sizeof(wheels) / sizeof(wheels[0]); i++) {
        verify_config(150000ULL, wheels[i], 0);
        verify_config(150000ULL, wheels[i], 5);
        verify_config(150000ULL, wheels[i], -1);
    }
    verify_config(1000000ULL, 0ULL, 0);
    verify_config(1000000ULL, 0ULL, -1);
    verify_config(10000000ULL, 0ULL, -1);
    printf("PASS L2->L1->L0 gap-hierarchy invariants, wasted_hits == 0, and FNV-1a stream up to 10,000,000\n");
    return EXIT_SUCCESS;
}
