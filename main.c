#include "zipper_sieve.h"

#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3) {
        fprintf(stderr, "Usage: %s <limit> [--stats]\n", argv[0]);
        return 2;
    }
    char *end = NULL;
    unsigned long long n = strtoull(argv[1], &end, 10);
    if (!*argv[1] || *end)
        return 2;
    bool stats_only = (argc == 3 && argv[2][0] == '-');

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
        printf("limit=%llu primes=%" PRIu64 " splits=%" PRIu64 " wasted_hits=%" PRIu64
               " lca_climb=%" PRIu64 " deferred_strikes=%" PRIu64
               " gap_skips=%" PRIu64 " dag_nodes=%" PRIu64 " peak_bytes=%zu\n",
               n, count, t.splits, t.wasted_hits, t.lca_climb_steps,
               t.deferred_strikes, t.gap_subtree_skips,
               t.dag_nodes_created, t.peak_memory_bytes);
    }
    zipper_sieve_close(s);
    return ferror(stdout) ? 1 : 0;
}
