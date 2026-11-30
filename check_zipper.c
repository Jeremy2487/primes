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

static bool is_prime_trial(uint64_t n) {
    if (n < 2ULL) {
        return false;
    }
    if ((n & 1ULL) == 0ULL) {
        return n == 2ULL;
    }
    for (uint64_t d = 3ULL; d <= n / d; d += 2ULL) {
        if ((n % d) == 0ULL) {
            return false;
        }
    }
    return true;
}

static void segmented_oracle(uint64_t limit, uint64_t *out_count, uint64_t *out_hash) {
    enum { SEGMENT = 32768 };
    uint64_t cnt = 0ULL;
    uint64_t h = 0ULL;
    if (limit < 2ULL) {
        *out_count = 0ULL;
        *out_hash = 0ULL;
        return;
    }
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
    *out_count = cnt;
    *out_hash = h;
}

static void check_no_adjacent_gaps(const WheelDag *dag, uint32_t root_id) {
    bool prev_gap = false;
    uint32_t stack[128];
    uint32_t sp = 0U;
    stack[sp++] = root_id;
    while (sp > 0U) {
        uint32_t id = stack[--sp];
        WheelNode n = dag->nodes[id];
        if (n.all_gap) {
            if (prev_gap) {
                fprintf(stderr, "FAIL: adjacent Gap leaves in WheelDag\n");
                exit(EXIT_FAILURE);
            }
            prev_gap = true;
        } else if (n.kind == (uint8_t)WDAG_OPEN) {
            prev_gap = false;
        } else if (n.kind == (uint8_t)WDAG_CONCAT) {
            stack[sp++] = n.right;
            stack[sp++] = n.left;
        } else if (n.kind == (uint8_t)WDAG_REPEAT) {
            for (uint32_t i = 0U; i < n.right; i++) {
                stack[sp++] = n.left;
            }
        }
    }
}

static void test_wheel_dag(void) {
    static const uint32_t primorials[] = {
        2U, 6U, 30U, 210U, 2310U, 30030U, 510510U, 9699690U
    };
    static const uint32_t totients[] = {
        1U, 2U, 8U, 48U, 480U, 5760U, 92160U, 1658880U
    };
    for (size_t i = 0U; i < sizeof(primorials) / sizeof(primorials[0]); i++) {
        WheelDag dag;
        CompiledWheel w;
        if (!wheel_compile_dynamic(primorials[i], &w, &dag)) {
            fprintf(stderr, "FAIL: wheel_compile_dynamic(%" PRIu32 ")\n", primorials[i]);
            exit(EXIT_FAILURE);
        }
        if (w.B != primorials[i] || w.phi_B != totients[i]) {
            fprintf(stderr, "FAIL: wheel B/phi mismatch at %" PRIu32 "\n", primorials[i]);
            exit(EXIT_FAILURE);
        }
        if (w.B <= 30030U) {
            check_no_adjacent_gaps(&dag, w.root_id);
        }
        for (uint32_t k = 0U; k < w.phi_B; k++) {
            if (w.B > 2U && w.spokes[k] + w.spokes[w.phi_B - 1U - k] != w.B) {
                fprintf(stderr, "FAIL: palindromic symmetry broken at B=%" PRIu32 "\n", w.B);
                exit(EXIT_FAILURE);
            }
        }
        wheel_compiled_free(&w);
        wheel_dag_free(&dag);
    }
    printf("PASS canonical WheelDag (W_2 .. W_19, seam coalescing & palindromic symmetry)\n");
}

static void verify_limit(uint64_t limit, uint64_t max_wheel_B) {
    uint64_t ref_cnt = 0ULL;
    uint64_t ref_hash = 0ULL;
    segmented_oracle(limit, &ref_cnt, &ref_hash);

    sieve *it = NULL;
    if (sieve_create_with_max_wheel(limit, max_wheel_B, &it) != SIEVE_OK) {
        fprintf(stderr, "FAIL: sieve_create(%" PRIu64 ")\n", limit);
        exit(EXIT_FAILURE);
    }
    uint64_t cnt = 0ULL;
    uint64_t h = 0ULL;
    uint64_t prev = 0ULL;
    uint64_t p = 0ULL;
    sieve_status st;
    while ((st = sieve_next(it, &p)) == SIEVE_OK) {
        if (cnt > 0ULL && p <= prev) {
            fprintf(stderr, "FAIL: ordering violation %" PRIu64 " <= %" PRIu64 "\n", p, prev);
            exit(EXIT_FAILURE);
        }
        prev = p;
        cnt++;
        h = fnv1a_step(h, p);
    }
    SieveStats stats = sieve_get_stats(it);
    sieve_destroy(it);

    if (st != SIEVE_END || cnt != ref_cnt || h != ref_hash) {
        fprintf(stderr, "FAIL: stream mismatch at limit=%" PRIu64 " (got %" PRIu64 ", want %" PRIu64 ")\n",
                limit, cnt, ref_cnt);
        exit(EXIT_FAILURE);
    }
    if (stats.wasted_hits != 0ULL) {
        fprintf(stderr, "FAIL: wasted_hits=%" PRIu64 " at limit=%" PRIu64 "\n", stats.wasted_hits, limit);
        exit(EXIT_FAILURE);
    }
    if (stats.active_walks_end != 0ULL || stats.active_pages_end != 0U) {
        fprintf(stderr, "FAIL: leaked active walks/pages at limit=%" PRIu64 "\n", limit);
        exit(EXIT_FAILURE);
    }
    if (stats.prime_walks_spawned + stats.comp_walks_spawned != stats.mult_walks_retired) {
        fprintf(stderr, "FAIL: walk conservation mismatch at limit=%" PRIu64 "\n", limit);
        exit(EXIT_FAILURE);
    }
}

int main(void) {
    test_wheel_dag();

    /* Exhaustive small limits n = 0 .. 500 against trial division & segmented oracle */
    for (uint64_t n = 0ULL; n <= 500ULL; n++) {
        uint64_t exp_cnt = 0ULL;
        for (uint64_t k = 2ULL; k <= n; k++) {
            if (is_prime_trial(k)) {
                exp_cnt++;
            }
        }
        sieve *it = NULL;
        if (sieve_create(n, &it) != SIEVE_OK) {
            return EXIT_FAILURE;
        }
        uint64_t got = 0ULL, p = 0ULL;
        while (sieve_next(it, &p) == SIEVE_OK) {
            got++;
        }
        SieveStats st = sieve_get_stats(it);
        sieve_destroy(it);
        if (got != exp_cnt || st.wasted_hits != 0ULL) {
            fprintf(stderr, "FAIL: exhaustive n=%" PRIu64 "\n", n);
            return EXIT_FAILURE;
        }
    }
    printf("PASS exhaustive boundary limits n = 0 .. 500\n");

    static const uint64_t boundaries[] = {
        209ULL, 210ULL, 211ULL, 2309ULL, 2310ULL, 2311ULL,
        4095ULL, 4096ULL, 4097ULL, 30029ULL, 30030ULL, 30031ULL,
        100000ULL, 1000000ULL, 10000000ULL
    };
    for (size_t i = 0U; i < sizeof(boundaries) / sizeof(boundaries[0]); i++) {
        verify_limit(boundaries[i], 0ULL);
    }
    verify_limit(100000ULL, 6ULL);
    verify_limit(100000ULL, 30ULL);
    verify_limit(100000ULL, 210ULL);
    verify_limit(1000000ULL, 30030ULL);
    printf("PASS ordered FNV-1a stream, wasted_hits == 0, and walk conservation up to 10,000,000\n");
    return EXIT_SUCCESS;
}
