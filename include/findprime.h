/*
 * findprime.h - Sub-Theta(n / sqrt(log n)) Word-RAM Prime Enumeration Sieve
 *
 * Implements the Segmented Subword-Packed Coded-Transpose & Mairson Sieve
 * (Algorithm 1) and the Sublinear-Space Squaring-Band Streaming Sieve
 * (Algorithm 3) in portable C17.
 *
 * Asymptotic Word-RAM Complexity (w = Theta(log n) bits):
 *   - Uncoded 2-way / bit-transpose subword mode: Theta(n / sqrt(log n)) ops
 *   - Network-coded XOR address-interchange mode: O(n / (sqrt(log n) (log log n)^c)) ops
 *   - Streaming space (findprime_stream):         Theta(n / 2^(sqrt(log_2 n))) bits
 */

#ifndef FINDPRIME_H
#define FINDPRIME_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Packed 64-bit indicator bitmap for [0, max_n].
 * Bit (x & 63) of words[x >> 6] is 1 iff x is prime.
 */
typedef struct {
    uint64_t *words;
    size_t    num_words;
    uint64_t  max_n;
    uint64_t  prime_count;
} findprime_bitmap_t;

/*
 * Callback invoked for each sieved segment [seg_lo, seg_hi] in findprime_stream().
 * Bit (k & 63) of seg_words[k >> 6] is 1 iff (seg_lo + k) is prime,
 * for 0 <= k <= (seg_hi - seg_lo).
 */
typedef void (*findprime_segment_fn)(
    uint64_t        seg_lo,
    uint64_t        seg_hi,
    const uint64_t *seg_words,
    size_t          num_words,
    void           *user_ctx
);

/*
 * Algorithm 1: Enumerate all primes <= n into a packed 64-bit indicator bitmap.
 * Returns a bitmap with words == NULL only on out-of-memory failure.
 */
findprime_bitmap_t findprime(uint64_t n);

/*
 * Free heap memory owned by a findprime_bitmap_t.
 */
void findprime_free(findprime_bitmap_t *bm);

/*
 * O(1) branchless primality lookup inside a computed findprime_bitmap_t.
 */
static inline bool findprime_is_prime(const findprime_bitmap_t *bm, uint64_t x) {
    if (x > bm->max_n) {
        return false;
    }
    return ((bm->words[x >> 6] >> (x & 63U)) & 1ULL) != 0ULL;
}

/*
 * Enumerate all primes <= n as a newly heap-allocated array of uint64_t values.
 * Sets *out_count to pi(n). Caller frees returned pointer with free().
 */
uint64_t *findprime_list(uint64_t n, size_t *out_count);

/*
 * Algorithm 3: Sublinear-space deterministic prime enumeration on [1, n].
 * Uses Theta(n / 2^(sqrt(log_2 n))) bits of working memory via segmented
 * subword sieving + squaring-band rough bitmaps R_{Y_k} (Y_{k+1} = Y_k^2).
 * Returns pi(n), invoking optional callback cb (if non-NULL) on each segment.
 */
uint64_t findprime_stream(uint64_t n, findprime_segment_fn cb, void *user_ctx);

#ifdef __cplusplus
}
#endif

#endif /* FINDPRIME_H */
