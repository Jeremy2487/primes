#include "findprime.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static uint64_t baseline_eratosthenes_count(uint64_t n) {
    if (n < 2ULL) {
        return 0ULL;
    }
    size_t nw = (size_t)((n >> 6) + 1ULL);
    uint64_t *bm = (uint64_t *)malloc(nw * sizeof(uint64_t));
    if (!bm) {
        return 0ULL;
    }
    memset(bm, 0xFF, nw * sizeof(uint64_t));
    bm[0] &= ~3ULL;
    unsigned tail = (unsigned)((n & 63ULL) + 1ULL);
    if (tail < 64U) {
        bm[nw - 1U] &= (1ULL << tail) - 1ULL;
    }
    for (uint64_t p = 2ULL; p * p <= n; p++) {
        if ((bm[p >> 6] >> (p & 63U)) & 1ULL) {
            for (uint64_t c = p * p; c <= n; c += p) {
                bm[c >> 6] &= ~(1ULL << (c & 63U));
            }
        }
    }
    uint64_t cnt = 0;
    for (size_t i = 0; i < nw; i++) {
        cnt += (uint64_t)__builtin_popcountll(bm[i]);
    }
    free(bm);
    return cnt;
}

static void print_segment_primes(
    uint64_t        seg_lo,
    uint64_t        seg_hi,
    const uint64_t *seg_words,
    size_t          num_words,
    void           *user_ctx
) {
    (void)seg_hi;
    (void)user_ctx;
    for (size_t i = 0; i < num_words; i++) {
        uint64_t w = seg_words[i];
        while (w) {
            unsigned b = (unsigned)__builtin_ctzll(w);
            printf("%" PRIu64 "\n", seg_lo + (((uint64_t)i << 6) | (uint64_t)b));
            w &= w - 1ULL;
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <n> [--count | --list | --stream | --stream-list | --bench]\n", argv[0]);
        return 1;
    }

    char *endp = NULL;
    uint64_t n = strtoull(argv[1], &endp, 10);
    if (!endp || *endp != '\0') {
        fprintf(stderr, "Invalid integer n: %s\n", argv[1]);
        return 1;
    }

    const char *mode = (argc >= 3) ? argv[2] : "--count";

    if (strcmp(mode, "--bench") == 0) {
        double t0 = now_sec();
        findprime_bitmap_t bm = findprime(n);
        double t1 = now_sec();
        uint64_t c_fp = bm.prime_count;
        findprime_free(&bm);

        double t2 = now_sec();
        uint64_t c_stream = findprime_stream(n, NULL, NULL);
        double t3 = now_sec();

        double t4 = now_sec();
        uint64_t c_base = baseline_eratosthenes_count(n);
        double t5 = now_sec();

        printf("n = %" PRIu64 "\n", n);
        printf("  findprime (Alg 1a):        pi = %" PRIu64 "   time = %.4f s\n", c_fp, t1 - t0);
        printf("  findprime_stream (Alg 3a): pi = %" PRIu64 "   time = %.4f s\n", c_stream, t3 - t2);
        printf("  plain bit-Eratosthenes:    pi = %" PRIu64 "   time = %.4f s\n", c_base, t5 - t4);
        return (c_fp == c_base && c_stream == c_base) ? 0 : 2;
    } else if (strcmp(mode, "--stream") == 0) {
        uint64_t cnt = findprime_stream(n, NULL, NULL);
        printf("pi(%" PRIu64 ") = %" PRIu64 "\n", n, cnt);
    } else if (strcmp(mode, "--stream-list") == 0) {
        findprime_stream(n, print_segment_primes, NULL);
    } else if (strcmp(mode, "--list") == 0) {
        size_t cnt = 0;
        uint64_t *primes = findprime_list(n, &cnt);
        if (!primes && n >= 2ULL) {
            fprintf(stderr, "Out of memory\n");
            return 1;
        }
        for (size_t i = 0; i < cnt; i++) {
            printf("%" PRIu64 "\n", primes[i]);
        }
        free(primes);
    } else {
        findprime_bitmap_t bm = findprime(n);
        if (!bm.words && n >= 2ULL) {
            fprintf(stderr, "Out of memory\n");
            return 1;
        }
        printf("pi(%" PRIu64 ") = %" PRIu64 "\n", n, bm.prime_count);
        findprime_free(&bm);
    }

    return 0;
}
