#ifndef SIEVE_H
#define SIEVE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * poc7: Persistent Wheel-DAG + Word-Aligned Copy-Paste + Hierarchical Optimal Gap Purging
 *
 * Keeps optimal gap purging active across the entire [0, n] domain via a 3-level
 * 64-ary coalescing summary graph (L0 64-spoke leaves -> L1 4,096-spoke internal
 * nodes -> L2 262,144-spoke super-blocks):
 *   1. Persistent WheelDag builds W_2 -> ... -> W_{p_b} (B <= floor(sqrt(n))) with
 *      exact seam Gap coalescing.
 *   2. Word-aligned periodic templates copy-paste bulk eliminations for small primes
 *      above p_b across L0 in L1-cache slices while collapsing any emptied L0/L1
 *      subtrees into Gaps immediately.
 *   3. Post-template primes p <= sqrt(n) walk ONLY unpurged Open multipliers m in
 *      [p, floor(n/p)] high-to-low via L2 -> L1 -> L0 (skipping all purged Gaps and
 *      collapsed subtrees in O(1)), purging p * m once (wasted_hits == 0) and
 *      propagating newly emptied L0/L1 subtrees upward into parent Gaps on the spot.
 *   4. Prime emission walks ONLY surviving 1 bits via L2 -> L1 -> L0 ctzll in
 *      O(pi(n)) = O(n / log n) operations with zero visits to dead slots or dead words.
 */

typedef struct sieve sieve;

typedef enum sieve_status {
    SIEVE_OK    = 0,
    SIEVE_END   = 1,
    SIEVE_ERROR = -1
} sieve_status;

typedef struct SieveStats {
    uint64_t limit;
    uint32_t wheel_B;
    uint32_t wheel_phi;
    uint32_t wheel_p_b;
    uint32_t word_unit;            /* W_unit words per word-aligned super-period */
    uint32_t template_primes;      /* Number of periodic word-template primes    */
    uint32_t p_template_max;       /* Highest prime copy-pasted via word template*/

    uint64_t total_spokes;         /* Total W_{p_b} Open spokes in [1, n]        */
    uint64_t l0_words;             /* 64-spoke leaf words                        */
    uint64_t l1_words;             /* 4,096-spoke summary words                  */
    uint64_t l2_words;             /* 262,144-spoke root summary words           */
    size_t   graph_bytes;          /* Total RAM of L0 + L1 + L2 + wheel tables   */

    uint64_t primes_emitted;       /* Total primes <= n emitted                  */
    uint64_t template_strikes_est; /* Composites purged in bulk by templates     */
    uint64_t individual_purges;    /* Exact unique-SPF purges above p_tpl_max    */
    uint64_t wasted_hits;          /* Duplicate strikes on already-purged bit (0)*/
    uint64_t l0_gaps_collapsed;    /* 64-spoke leaves collapsed into all-Gap     */
    uint64_t l1_gaps_collapsed;    /* 4,096-spoke nodes collapsed into all-Gap   */

    /* Honest Word-RAM elementary operation counters */
    uint64_t ops_wheel_build;      /* Persistent WheelDag + lookup table build   */
    uint64_t ops_template_paste;   /* Template build + L1-sliced word copy-paste */
    uint64_t ops_gap_purge;        /* Multiplier tree walk + p*m purge + collapse*/
    uint64_t ops_prime_emit;       /* L2 -> L1 -> L0 gap-skipping prime readout  */
    uint64_t elem_ops;             /* Exact sum of all 4 Word-RAM op counters    */
} SieveStats;

/* Standard streaming API (100% compatible with untouched bench_sieve.c) */
sieve_status sieve_create(uint64_t limit, sieve **out);
sieve_status sieve_next(sieve *it, uint64_t *prime_out);
void         sieve_destroy(sieve *it);

/* Extended configuration (for ablations/tests), slab pull, and invariant checks */
sieve_status sieve_create_configured(
    uint64_t limit, uint64_t max_wheel_B, int32_t max_templates, sieve **out
);
size_t       sieve_next_slab(sieve *it, const uint64_t **primes_out);
SieveStats   sieve_get_stats(const sieve *it);
bool         sieve_verify_gap_hierarchy(const sieve *it);

#ifdef __cplusplus
}
#endif

#endif /* SIEVE_H */
