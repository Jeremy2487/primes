#define _POSIX_C_SOURCE 200809L
#include "sieve.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { uint64_t count, hash; } output;

static void emit(output *out, uint64_t p)
{
    ++out->count;
    out->hash = (out->hash ^ p) * UINT64_C(1099511628211);
}

#ifdef BENCH_GRAPH_SOURCE
#include BENCH_GRAPH_SOURCE
#else
static output graph(uint64_t limit)
{
    output out = {0};
    sieve *it;
    if (sieve_create(limit, &it) != SIEVE_OK)
        exit(EXIT_FAILURE);
    uint64_t p;
    sieve_status status;
    while ((status = sieve_next(it, &p)) == SIEVE_OK)
        emit(&out, p);
    sieve_destroy(it);
    if (status != SIEVE_END)
        exit(EXIT_FAILURE);
    return out;
}
#endif

typedef struct { uint64_t prime, next; } crossing;

static output segmented(uint64_t limit)
{
    enum { SEGMENT = 32768 };
    output out = {0};
    unsigned base_limit = 1;
    while ((uint64_t)(base_limit + 1) * (base_limit + 1) <= limit)
        ++base_limit;
    unsigned char *base = calloc(base_limit + 1, 1);
    crossing *cross = malloc((base_limit + 1) * sizeof *cross);
    unsigned char *marked = malloc(SEGMENT);
    if (!base || !cross || !marked)
        exit(EXIT_FAILURE);
    size_t count = 0;
    for (uint64_t p = 3; p <= base_limit; p += 2) {
        if (base[p])
            continue;
        cross[count++] = (crossing){p, p*p};
        for (uint64_t n = p*p; n <= base_limit; n += 2*p)
            base[n] = 1;
    }
    if (limit >= 2)
        emit(&out, 2);
    for (uint64_t lo = 3; lo <= limit; lo += 2 * SEGMENT) {
        uint64_t hi = lo + 2 * (SEGMENT - 1);
        if (hi > limit)
            hi = limit;
        memset(marked, 0, SEGMENT);
        for (size_t j = 0; j < count; ++j) {
            uint64_t p = cross[j].prime;
            if (p*p > hi)
                break;
            uint64_t n = cross[j].next;
            for (; n <= hi; n += 2*p)
                marked[(n-lo) >> 1] = 1;
            cross[j].next = n;
        }
        for (uint64_t n = lo; n <= hi; n += 2)
            if (!marked[(n-lo) >> 1])
                emit(&out, n);
    }
    free(marked);
    free(cross);
    free(base);
    return out;
}

static uint64_t nanoseconds(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0)
        exit(EXIT_FAILURE);
    return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec;
}

static int compare_time(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

int main(int argc, char **argv)
{
    char *end = NULL;
    uint64_t limit = argc > 1 ? strtoull(argv[1], &end, 10) : 1000000;
    if (argc > 2 || (argc > 1 && (!*argv[1] || *end)) || limit > UINT32_MAX) {
        fputs("Usage: bench_sieve [limit up to 4294967295]\n", stderr);
        return EXIT_FAILURE;
    }
    enum { RUNS = 9 };
    uint64_t times[2][RUNS];
    output reference = segmented(limit);
    for (unsigned round = 0; round <= RUNS; ++round) {
        for (unsigned j = 0; j < 2; ++j) {
            unsigned which = (round + j) & 1u;
            uint64_t start = nanoseconds();
            output out = which ? segmented(limit) : graph(limit);
            uint64_t elapsed = nanoseconds() - start;
            if (out.count != reference.count || out.hash != reference.hash)
                return EXIT_FAILURE;
            if (round)
                times[which][round-1] = elapsed;
        }
    }
    printf("%" PRIu64 " primes through %" PRIu64 ", ordered output hash %" PRIu64 "\n",
           reference.count, limit, reference.hash);
    for (unsigned j = 0; j < 2; ++j) {
        qsort(times[j], RUNS, sizeof *times[j], compare_time);
        printf("%s median over %u runs: %.6f ms\n", j ? "segmented" : "graph",
               RUNS, (double)times[j][RUNS >> 1] * 1.e-6);
    }
}
