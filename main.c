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

static void run_seg1t(uint64_t limit, uint64_t *cnt, uint64_t *hash, double *ms) {
    enum { SEGMENT = 32768 };
    uint64_t t0 = now_ns();
    uint64_t c = 0ULL, h = 0ULL;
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
        c++;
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
                    c++;
                    h = fnv1a_step(h, x);
                }
            }
        }
        free(mk);
        free(nx);
        free(pr);
        free(base);
    }
    *ms = (double)(now_ns() - t0) * 1e-6;
    *cnt = c;
    *hash = h;
}

static SieveStats run_poc7_cfg(
    uint64_t limit, uint64_t max_B, int32_t max_tpl, uint64_t *cnt, uint64_t *hash, double *ms
) {
    uint64_t t0 = now_ns();
    sieve *it = NULL;
    if (sieve_create_configured(limit, max_B, max_tpl, &it) != SIEVE_OK) {
        abort();
    }
    uint64_t c = 0ULL, h = 0ULL;
    const uint64_t *slab = NULL;
    size_t n = 0U;
    while ((n = sieve_next_slab(it, &slab)) > 0U) {
        for (size_t i = 0U; i < n; i++) {
            c++;
            h = fnv1a_step(h, slab[i]);
        }
    }
    SieveStats st = sieve_get_stats(it);
    sieve_destroy(it);
    *ms = (double)(now_ns() - t0) * 1e-6;
    *cnt = c;
    *hash = h;
    return st;
}

int main(int argc, char **argv) {
    uint64_t max_n = 250000000ULL;
    bool scaling = false;
    bool ablation = false;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--scaling") == 0) {
            scaling = true;
        } else if (strcmp(argv[i], "--ablation") == 0) {
            ablation = true;
        } else {
            max_n = strtoull(argv[i], NULL, 10);
        }
    }

    if (ablation) {
        uint64_t N = 64000000ULL;
        uint64_t rc = 0ULL, rh = 0ULL;
        double sms = 0.0;
        run_seg1t(N, &rc, &rh, &sms);
        printf("poc7 Gap-Purging & Template Copy-Paste Ablation at N = %" PRIu64 " (seg 1T = %.2f ms)\n", N, sms);
        printf("Templates | p_tpl | indiv_purges | L0_collapsed |  RAM MiB |  ops/N | ops*ll/N | poc7 1T ms\n");
        static const int32_t tcaps[] = { 0, 4, 8, 14, 20, -1 };
        for (size_t i = 0U; i < sizeof(tcaps) / sizeof(tcaps[0]); i++) {
            uint64_t pc = 0ULL, ph = 0ULL;
            double pms = 0.0;
            SieveStats st = run_poc7_cfg(N, 0ULL, tcaps[i], &pc, &ph, &pms);
            if (pc != rc || ph != rh || st.wasted_hits != 0ULL) {
                return EXIT_FAILURE;
            }
            double opn = (double)st.elem_ops / (double)N;
            printf("%9d | %5" PRIu32 " | %12" PRIu64 " | %12" PRIu64 " | %8.2f | %6.4f | %8.4f | %10.2f\n",
                   (int)st.template_primes, st.p_template_max, st.individual_purges,
                   st.l0_gaps_collapsed, (double)st.graph_bytes / (1024.0 * 1024.0),
                   opn, opn * log(log((double)N)), pms);
        }
        return EXIT_SUCCESS;
    }

    static const uint64_t pts[] = {
        100000ULL, 500000ULL, 1000000ULL, 2000000ULL, 8000000ULL,
        16000000ULL, 32000000ULL, 64000000ULL, 125000000ULL, 250000000ULL, 1000000000ULL
    };
    printf("          N |      B | Tpl(pM) | indiv_purge | L0_collap | RAM MB |  ops/N | ops*ll/N | seg1T ms | poc7 ms\n");
    for (size_t i = 0U; i < sizeof(pts) / sizeof(pts[0]); i++) {
        uint64_t N = scaling ? pts[i] : max_n;
        if (scaling && N > max_n) {
            break;
        }
        uint64_t rc = 0ULL, rh = 0ULL, pc = 0ULL, ph = 0ULL;
        double sms = 0.0, pms = 0.0;
        run_seg1t(N, &rc, &rh, &sms);
        SieveStats st = run_poc7_cfg(N, 0ULL, -1, &pc, &ph, &pms);
        if (pc != rc || ph != rh || st.wasted_hits != 0ULL) {
            return EXIT_FAILURE;
        }
        double opn = (double)st.elem_ops / (double)N;
        printf("%11" PRIu64 " | %6" PRIu32 " | %2" PRIu32 "(%3" PRIu32 ") | %11" PRIu64 " | %9" PRIu64 " | %6.2f | %6.4f | %8.4f | %8.2f | %7.2f\n",
               N, st.wheel_B, st.template_primes, st.p_template_max,
               st.individual_purges, st.l0_gaps_collapsed,
               (double)st.graph_bytes / (1024.0 * 1024.0),
               opn, opn * log(log((double)N)), sms, pms);
        if (!scaling) {
            break;
        }
    }
    return EXIT_SUCCESS;
}
