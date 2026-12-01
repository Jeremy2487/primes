/*
 * findprime.c - Clean C17 Implementation of the 4-Stage Subword Sieve
 *               (Algorithm 1a: Theta(n / sqrt(log n)) Word-RAM architecture)
 *               and Squaring-Band Sublinear-Space Streaming (Algorithm 3a)
 *
 * Stage Partition (strictly disjoint prime ranges, matching MairsonUniqueness.lean):
 *   Stage 1:      p <= actual_wheel_p            (periodic 64-bit primorial word tiling)
 *   Stage 1->2:   actual_wheel_p < p < 2^j_start (tiny odd-stride bridge, <= 1 octave)
 *   Stages 2 & 3: 2^j_start <= p < 2^j_star      (segmented subword scalar multiply +
 *                                                 3-XOR Columnsort tile pass + packed merge +
 *                                                 single cross-octave root scatter)
 *   Stage 4:      p >= Y = 2^j_star              (canonical Y-rough Mairson elimination
 *                                                 or squaring-band streaming R_{Y_k})
 */

#include "findprime.h"

#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static inline unsigned fp_ctz64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return (unsigned)__builtin_ctzll(x);
#else
    unsigned n = 0;
    while ((x & 1ULL) == 0ULL) {
        x >>= 1;
        n++;
    }
    return n;
#endif
}

static inline uint64_t fp_popcnt64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return (uint64_t)__builtin_popcountll(x);
#else
    x = x - ((x >> 1) & 0x5555555555555555ULL);
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    return (((x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL) * 0x0101010101010101ULL) >> 56;
#endif
}

static uint64_t fp_isqrt64(uint64_t n) {
    if (n < 2ULL) {
        return n;
    }
    uint64_t x = (uint64_t)sqrt((double)n);
    while (x > 0ULL && x > n / x) {
        x--;
    }
    while ((x + 1ULL) <= n / (x + 1ULL)) {
        x++;
    }
    return x;
}

static unsigned fp_ulog2(uint64_t x) {
    unsigned r = 0;
    while (x >>= 1) {
        r++;
    }
    return r;
}

/* Base sieve strictly for small recursion n < 4096 and base primes <= sqrt(n) */
static uint64_t *fp_small_primes(uint64_t limit, size_t *out_cnt) {
    size_t nwords = (size_t)((limit >> 6) + 1ULL);
    uint64_t *bm = (uint64_t *)malloc(nwords * sizeof(uint64_t));
    if (!bm) {
        *out_cnt = 0;
        return NULL;
    }
    memset(bm, 0xFF, nwords * sizeof(uint64_t));
    bm[0] &= ~3ULL;
    unsigned tail_bits = (unsigned)((limit & 63ULL) + 1ULL);
    if (tail_bits < 64U) {
        bm[nwords - 1] &= (1ULL << tail_bits) - 1ULL;
    }
    for (uint64_t p = 2; p * p <= limit; p++) {
        if ((bm[p >> 6] >> (p & 63U)) & 1ULL) {
            for (uint64_t c = p * p; c <= limit; c += p) {
                bm[c >> 6] &= ~(1ULL << (c & 63U));
            }
        }
    }
    size_t cnt = 0;
    for (size_t i = 0; i < nwords; i++) {
        cnt += (size_t)fp_popcnt64(bm[i]);
    }
    uint64_t *primes = (uint64_t *)malloc((cnt ? cnt : 1U) * sizeof(uint64_t));
    if (!primes) {
        free(bm);
        *out_cnt = 0;
        return NULL;
    }
    size_t idx = 0;
    for (size_t i = 0; i < nwords; i++) {
        uint64_t w = bm[i];
        while (w) {
            unsigned b = fp_ctz64(w);
            primes[idx++] = ((uint64_t)i << 6) | (uint64_t)b;
            w &= w - 1ULL;
        }
    }
    free(bm);
    *out_cnt = cnt;
    return primes;
}

/*
 * Compressed Word-Mask Run Stream S_j:
 * Sorted non-empty (word_idx, mask64) runs representing composite bits to clear.
 */
typedef struct {
    uint64_t word_idx;
    uint64_t mask;
} fp_mask_run_t;

typedef struct {
    fp_mask_run_t *data;
    size_t         len;
    size_t         cap;
} fp_stream_t;

static bool fp_stream_init(fp_stream_t *s, size_t init_cap) {
    s->len = 0;
    s->cap = init_cap ? init_cap : 64U;
    s->data = (fp_mask_run_t *)malloc(s->cap * sizeof(fp_mask_run_t));
    return s->data != NULL;
}

static bool fp_stream_push(fp_stream_t *s, uint64_t word_idx, uint64_t mask) {
    if (mask == 0ULL) {
        return true;
    }
    if (s->len > 0U && s->data[s->len - 1U].word_idx == word_idx) {
        s->data[s->len - 1U].mask |= mask;
        return true;
    }
    if (s->len == s->cap) {
        size_t ncap = s->cap * 2U;
        fp_mask_run_t *nd = (fp_mask_run_t *)realloc(s->data, ncap * sizeof(fp_mask_run_t));
        if (!nd) {
            return false;
        }
        s->data = nd;
        s->cap = ncap;
    }
    s->data[s->len].word_idx = word_idx;
    s->data[s->len].mask = mask;
    s->len++;
    return true;
}

static bool fp_stream_merge2(const fp_stream_t *a, const fp_stream_t *b, fp_stream_t *out) {
    if (!fp_stream_init(out, a->len + b->len + 1U)) {
        return false;
    }
    size_t ia = 0, ib = 0;
    while (ia < a->len && ib < b->len) {
        if (a->data[ia].word_idx < b->data[ib].word_idx) {
            out->data[out->len++] = a->data[ia++];
        } else if (b->data[ib].word_idx < a->data[ia].word_idx) {
            out->data[out->len++] = b->data[ib++];
        } else {
            out->data[out->len].word_idx = a->data[ia].word_idx;
            out->data[out->len].mask = a->data[ia].mask | b->data[ib].mask;
            out->len++;
            ia++;
            ib++;
        }
    }
    while (ia < a->len) {
        out->data[out->len++] = a->data[ia++];
    }
    while (ib < b->len) {
        out->data[out->len++] = b->data[ib++];
    }
    return true;
}

/*
 * Four-Russians Subword Packer Table (verified in SubwordScalarMul.lean):
 * Packs 8-bit multiplier chunk offsets (0..7) into beta_bits-wide lanes so
 * `(pack_lo[c] * p) + base_off * lane_ones[cnt]` evaluates all composite
 * coordinates in parallel with zero inter-lane carry.
 */
typedef struct {
    unsigned beta_bits;
    unsigned lanes_per_word;
    uint64_t lane_mask;
    uint64_t lane_ones[9];
    uint8_t  pop8[256];
    uint64_t pack_lo[256];
    uint64_t pack_hi[256];
} fp_subword_table_t;

static void fp_build_subword_table(fp_subword_table_t *tbl, unsigned beta_bits) {
    tbl->beta_bits = beta_bits;
    tbl->lanes_per_word = 64U / beta_bits;
    if (tbl->lanes_per_word == 0U) {
        tbl->lanes_per_word = 1U;
    }
    tbl->lane_mask = (beta_bits >= 64U) ? UINT64_MAX : ((1ULL << beta_bits) - 1ULL);

    for (unsigned t = 0; t <= 8U; t++) {
        uint64_t ones = 0ULL;
        unsigned lim = (t <= tbl->lanes_per_word) ? t : tbl->lanes_per_word;
        for (unsigned l = 0; l < lim; l++) {
            ones |= (1ULL << (l * beta_bits));
        }
        tbl->lane_ones[t] = ones;
    }

    for (unsigned c = 0; c < 256U; c++) {
        unsigned cnt = 0;
        uint64_t lo = 0ULL, hi = 0ULL;
        for (unsigned bit = 0; bit < 8U; bit++) {
            if ((c >> bit) & 1U) {
                if (cnt < tbl->lanes_per_word) {
                    lo |= ((uint64_t)bit) << (cnt * beta_bits);
                } else {
                    unsigned k = cnt - tbl->lanes_per_word;
                    if (k < tbl->lanes_per_word) {
                        hi |= ((uint64_t)bit) << (k * beta_bits);
                    }
                }
                cnt++;
            }
        }
        tbl->pop8[c] = (uint8_t)cnt;
        tbl->pack_lo[c] = lo;
        tbl->pack_hi[c] = hi;
    }
}

/* Reusable per-octave packed subword buffer + merge scratch (zero per-segment malloc churn) */
typedef struct {
    uint64_t *words;
    uint64_t *scratch;
    size_t    num_words;
    size_t    cap_words;
    size_t    total_items;
    unsigned  beta_bits;
    unsigned  lanes;
    uint64_t  cur_word;
    unsigned  cur_lanes;
} fp_packed_buf_t;

static bool fp_packed_buf_init(fp_packed_buf_t *pb, unsigned beta_bits, size_t init_words) {
    unsigned raw_lanes = 64U / beta_bits;
    unsigned p2 = 1U;
    while ((p2 << 1) <= raw_lanes) {
        p2 <<= 1;
    }
    pb->beta_bits = beta_bits;
    pb->lanes = p2;
    pb->num_words = 0;
    pb->cap_words = init_words ? init_words : 128U;
    pb->total_items = 0;
    pb->cur_word = 0ULL;
    pb->cur_lanes = 0;
    pb->words = (uint64_t *)malloc(pb->cap_words * sizeof(uint64_t));
    pb->scratch = (uint64_t *)malloc(pb->cap_words * sizeof(uint64_t));
    if (!pb->words || !pb->scratch) {
        free(pb->words);
        free(pb->scratch);
        pb->words = NULL;
        pb->scratch = NULL;
        return false;
    }
    return true;
}

static void fp_packed_buf_reset(fp_packed_buf_t *pb) {
    pb->num_words = 0;
    pb->total_items = 0;
    pb->cur_word = 0ULL;
    pb->cur_lanes = 0;
}

static void fp_packed_buf_free(fp_packed_buf_t *pb) {
    free(pb->words);
    free(pb->scratch);
    pb->words = NULL;
    pb->scratch = NULL;
    pb->cap_words = 0;
    pb->num_words = 0;
}

static bool fp_packed_buf_grow(fp_packed_buf_t *pb, size_t min_cap) {
    size_t ncap = pb->cap_words * 2U;
    if (ncap < min_cap) {
        ncap = min_cap;
    }
    uint64_t *nw = (uint64_t *)realloc(pb->words, ncap * sizeof(uint64_t));
    if (!nw) {
        return false;
    }
    pb->words = nw;
    uint64_t *ns = (uint64_t *)realloc(pb->scratch, ncap * sizeof(uint64_t));
    if (!ns) {
        return false;
    }
    pb->scratch = ns;
    pb->cap_words = ncap;
    return true;
}

static inline bool fp_packed_buf_push_word_items(
    fp_packed_buf_t *pb,
    uint64_t         packed_vals,
    unsigned         count,
    uint64_t         lane_mask
) {
    for (unsigned i = 0; i < count; i++) {
        uint64_t val = (packed_vals >> (i * pb->beta_bits)) & lane_mask;
        pb->cur_word |= (val << (pb->cur_lanes * pb->beta_bits));
        pb->cur_lanes++;
        pb->total_items++;
        if (pb->cur_lanes == pb->lanes) {
            if (pb->num_words == pb->cap_words && !fp_packed_buf_grow(pb, pb->num_words + 1U)) {
                return false;
            }
            pb->words[pb->num_words++] = pb->cur_word;
            pb->cur_word = 0ULL;
            pb->cur_lanes = 0;
        }
    }
    return true;
}

static bool fp_packed_buf_flush_pad(fp_packed_buf_t *pb, uint64_t sentinel) {
    if (pb->cur_lanes > 0U) {
        while (pb->cur_lanes < pb->lanes) {
            pb->cur_word |= (sentinel << (pb->cur_lanes * pb->beta_bits));
            pb->cur_lanes++;
        }
        if (pb->num_words == pb->cap_words && !fp_packed_buf_grow(pb, pb->num_words + 1U)) {
            return false;
        }
        pb->words[pb->num_words++] = pb->cur_word;
        pb->cur_word = 0ULL;
        pb->cur_lanes = 0;
    }
    return true;
}

/*
 * Linear 3-XOR Subword Matrix Transpose on a B x B block of B packed words
 * (formally verified exact and two-sided involutive in XorTranspose.lean).
 */
static void fp_xor_transpose_block(uint64_t *block, unsigned lanes, unsigned beta_bits) {
    uint64_t single_lane = (beta_bits >= 64U) ? UINT64_MAX : ((1ULL << beta_bits) - 1ULL);
    for (unsigned step = 1U; step < lanes; step <<= 1) {
        unsigned shift = step * beta_bits;
        uint64_t group_mask = 0ULL;
        for (unsigned l = 0; l < lanes; l++) {
            if ((l & step) == 0U) {
                group_mask |= (single_lane << (l * beta_bits));
            }
        }
        for (unsigned i = 0; i < lanes; i++) {
            if ((i & step) == 0U) {
                uint64_t a = block[i];
                uint64_t b = block[i + step];
                uint64_t t = (a ^ (b >> shift)) & group_mask;
                block[i] = a ^ t;
                block[i + step] = b ^ (t << shift);
            }
        }
    }
}

static uint64_t fp_sort_word_lanes(uint64_t w, unsigned lanes, unsigned beta_bits, uint64_t lane_mask) {
    uint64_t arr[16];
    for (unsigned i = 0; i < lanes; i++) {
        arr[i] = (w >> (i * beta_bits)) & lane_mask;
    }
    for (unsigned i = 1; i < lanes; i++) {
        uint64_t key = arr[i];
        unsigned j = i;
        while (j > 0U && arr[j - 1] > key) {
            arr[j] = arr[j - 1];
            j--;
        }
        arr[j] = key;
    }
    uint64_t out = 0ULL;
    for (unsigned i = 0; i < lanes; i++) {
        out |= (arr[i] << (i * beta_bits));
    }
    return out;
}

static void fp_merge_packed_runs(
    const uint64_t *src,
    uint64_t       *dst,
    size_t          left,
    size_t          mid,
    size_t          right,
    unsigned        lanes,
    unsigned        beta_bits,
    uint64_t        lane_mask
) {
    size_t ia = left, ib = mid, out_w = left;
    unsigned la = 0, lb = 0, lout = 0;
    uint64_t wa = (ia < mid) ? src[ia] : 0ULL;
    uint64_t wb = (ib < right) ? src[ib] : 0ULL;
    uint64_t wout = 0ULL;

    while (ia < mid && ib < right) {
        uint64_t va = (wa >> (la * beta_bits)) & lane_mask;
        uint64_t vb = (wb >> (lb * beta_bits)) & lane_mask;
        uint64_t pick;
        if (va <= vb) {
            pick = va;
            la++;
            if (la == lanes) {
                la = 0;
                ia++;
                if (ia < mid) {
                    wa = src[ia];
                }
            }
        } else {
            pick = vb;
            lb++;
            if (lb == lanes) {
                lb = 0;
                ib++;
                if (ib < right) {
                    wb = src[ib];
                }
            }
        }
        wout |= (pick << (lout * beta_bits));
        lout++;
        if (lout == lanes) {
            dst[out_w++] = wout;
            wout = 0ULL;
            lout = 0;
        }
    }
    while (ia < mid) {
        uint64_t va = (wa >> (la * beta_bits)) & lane_mask;
        la++;
        if (la == lanes) {
            la = 0;
            ia++;
            if (ia < mid) {
                wa = src[ia];
            }
        }
        wout |= (va << (lout * beta_bits));
        lout++;
        if (lout == lanes) {
            dst[out_w++] = wout;
            wout = 0ULL;
            lout = 0;
        }
    }
    while (ib < right) {
        uint64_t vb = (wb >> (lb * beta_bits)) & lane_mask;
        lb++;
        if (lb == lanes) {
            lb = 0;
            ib++;
            if (ib < right) {
                wb = src[ib];
            }
        }
        wout |= (vb << (lout * beta_bits));
        lout++;
        if (lout == lanes) {
            dst[out_w++] = wout;
            wout = 0ULL;
            lout = 0;
        }
    }
}

/*
 * Subword Sort (Zero-allocation reuse of pb->scratch):
 * 1. 4-step tile-level Columnsort pass with 3-XOR subword matrix transposition:
 *    sort words -> XOR transpose -> sort columns -> XOR untranspose -> sort words.
 * 2. Bottom-up packed merge across words using reusable pb->scratch.
 */
static void fp_subword_sort(fp_packed_buf_t *pb, uint64_t lane_mask) {
    size_t nw = pb->num_words;
    if (nw == 0U) {
        return;
    }
    unsigned B = pb->lanes;
    unsigned beta = pb->beta_bits;

    if (B >= 2U) {
        for (size_t base = 0; base + B <= nw; base += B) {
            for (unsigned r = 0; r < B; r++) {
                pb->words[base + r] = fp_sort_word_lanes(pb->words[base + r], B, beta, lane_mask);
            }
            fp_xor_transpose_block(&pb->words[base], B, beta);
            for (unsigned r = 0; r < B; r++) {
                pb->words[base + r] = fp_sort_word_lanes(pb->words[base + r], B, beta, lane_mask);
            }
            fp_xor_transpose_block(&pb->words[base], B, beta);
            for (unsigned r = 0; r < B; r++) {
                pb->words[base + r] = fp_sort_word_lanes(pb->words[base + r], B, beta, lane_mask);
            }
        }
        for (size_t i = (nw / B) * B; i < nw; i++) {
            pb->words[i] = fp_sort_word_lanes(pb->words[i], B, beta, lane_mask);
        }
    } else {
        for (size_t i = 0; i < nw; i++) {
            pb->words[i] = fp_sort_word_lanes(pb->words[i], B, beta, lane_mask);
        }
    }

    if (nw == 1U) {
        return;
    }

    uint64_t *src = pb->words;
    uint64_t *dst = pb->scratch;
    for (size_t width = 1U; width < nw; width <<= 1) {
        for (size_t left = 0; left < nw; left += (width << 1)) {
            size_t mid = left + width;
            size_t right = left + (width << 1);
            if (mid >= nw) {
                memcpy(&dst[left], &src[left], (nw - left) * sizeof(uint64_t));
            } else {
                if (right > nw) {
                    right = nw;
                }
                fp_merge_packed_runs(src, dst, left, mid, right, B, beta, lane_mask);
            }
        }
        uint64_t *swap = src;
        src = dst;
        dst = swap;
    }
    if (src != pb->words) {
        memcpy(pb->words, src, nw * sizeof(uint64_t));
    }
}

static void fp_tile_wheel_segment(
    uint64_t       *seg_words,
    size_t          num_words,
    uint64_t        seg_lo,
    uint64_t        seg_hi,
    const uint64_t *small_primes,
    size_t          num_small,
    uint64_t        max_wheel_prime,
    uint64_t       *out_actual_wheel_p
) {
    uint64_t period = 1ULL;
    uint64_t last_p = 2ULL;
    for (size_t i = 0; i < num_small; i++) {
        uint64_t p = small_primes[i];
        if (p == 2ULL) {
            continue;
        }
        if (p > max_wheel_prime || period * p > 1024ULL) {
            break;
        }
        period *= p;
        last_p = p;
    }
    *out_actual_wheel_p = last_p;

    size_t tpl_words = (size_t)(period < (uint64_t)num_words ? period : (uint64_t)num_words);
    if (tpl_words == 0U) {
        return;
    }

    for (size_t w = 0; w < tpl_words; w++) {
        seg_words[w] = 0xAAAAAAAAAAAAAAAAULL;
    }

    uint64_t tpl_bits = (uint64_t)tpl_words * 64ULL;
    for (size_t i = 0; i < num_small; i++) {
        uint64_t p = small_primes[i];
        if (p == 2ULL) {
            continue;
        }
        if (p > last_p) {
            break;
        }
        uint64_t rem = seg_lo % p;
        uint64_t first_off = (rem == 0ULL) ? 0ULL : (p - rem);
        for (uint64_t off = first_off; off < tpl_bits; off += p) {
            seg_words[off >> 6] &= ~(1ULL << (off & 63U));
        }
    }

    size_t filled = tpl_words;
    while (filled < num_words) {
        size_t copy_n = (num_words - filled < filled) ? (num_words - filled) : filled;
        memcpy(&seg_words[filled], &seg_words[0], copy_n * sizeof(uint64_t));
        filled += copy_n;
    }

    if (seg_lo == 0ULL) {
        seg_words[0] &= ~3ULL;
        if (seg_hi >= 2ULL) {
            seg_words[0] |= (1ULL << 2);
        }
    }
    for (size_t i = 0; i < num_small; i++) {
        uint64_t p = small_primes[i];
        if (p > last_p) {
            break;
        }
        if (p >= seg_lo && p <= seg_hi) {
            uint64_t off = p - seg_lo;
            seg_words[off >> 6] |= (1ULL << (off & 63U));
        }
    }

    uint64_t valid_len = seg_hi - seg_lo + 1ULL;
    unsigned rem_bits = (unsigned)(valid_len & 63ULL);
    if (rem_bits != 0U) {
        seg_words[num_words - 1U] &= (1ULL << rem_bits) - 1ULL;
    }
}

static uint64_t *fp_build_rough_bitmap(
    uint64_t        max_r,
    uint64_t        bound,
    const uint64_t *small_primes,
    size_t          num_small
) {
    size_t nw = (size_t)((max_r >> 6) + 1ULL);
    uint64_t *rb = (uint64_t *)malloc(nw * sizeof(uint64_t));
    if (!rb) {
        return NULL;
    }
    if (bound <= 2ULL) {
        memset(rb, 0xFF, nw * sizeof(uint64_t));
        rb[0] &= ~1ULL;
    } else {
        for (size_t w = 0; w < nw; w++) {
            rb[w] = 0xAAAAAAAAAAAAAAAAULL;
        }
        rb[0] &= ~1ULL;
        for (size_t i = 0; i < num_small; i++) {
            uint64_t q = small_primes[i];
            if (q == 2ULL) {
                continue;
            }
            if (q >= bound) {
                break;
            }
            for (uint64_t m = q; m <= max_r; m += (q << 1)) {
                rb[m >> 6] &= ~(1ULL << (m & 63U));
            }
        }
    }
    unsigned tail = (unsigned)((max_r & 63ULL) + 1ULL);
    if (tail < 64U) {
        rb[nw - 1U] &= (1ULL << tail) - 1ULL;
    }
    return rb;
}

static bool fp_sieve_octaves_on_range(
    uint64_t       *block_words,
    uint64_t        block_lo,
    uint64_t        block_hi,
    unsigned        j_start,
    unsigned        j_stop,
    const uint64_t *small_primes,
    size_t          num_small
) {
    if (j_start >= j_stop) {
        return true;
    }

    size_t max_streams = (size_t)(j_stop - j_start);
    fp_stream_t *streams = (fp_stream_t *)calloc(max_streams, sizeof(fp_stream_t));
    if (!streams) {
        return false;
    }
    size_t active_streams = 0;

    for (unsigned j = j_start; j < j_stop; j++) {
        uint64_t lo_p = 1ULL << j;
        uint64_t hi_p = 1ULL << (j + 1U);
        if (lo_p > block_hi / lo_p) {
            break;
        }

        size_t p_begin = 0;
        while (p_begin < num_small && small_primes[p_begin] < lo_p) {
            p_begin++;
        }
        size_t p_end = p_begin;
        while (p_end < num_small && small_primes[p_end] < hi_p &&
               small_primes[p_end] <= block_hi / small_primes[p_end]) {
            p_end++;
        }
        if (p_begin == p_end) {
            continue;
        }

        uint64_t max_r = block_hi / lo_p;
        uint64_t *r_rough = fp_build_rough_bitmap(max_r, lo_p, small_primes, num_small);
        if (!r_rough) {
            goto fail;
        }

        uint64_t S_j = lo_p * 64ULL;
        unsigned beta_j = j + 8U;
        if (beta_j > 32U) {
            beta_j = 32U;
        }

        fp_subword_table_t sub_tbl;
        fp_build_subword_table(&sub_tbl, beta_j);
        uint64_t sentinel = sub_tbl.lane_mask;

        fp_stream_t stream_j;
        if (!fp_stream_init(&stream_j, 256U)) {
            free(r_rough);
            goto fail;
        }

        /* Allocate ONE reusable packed buffer + scratch for all segments in octave j */
        fp_packed_buf_t pbuf;
        if (!fp_packed_buf_init(&pbuf, beta_j, 256U)) {
            free(stream_j.data);
            free(r_rough);
            goto fail;
        }

        for (uint64_t seg_lo = block_lo; seg_lo <= block_hi; ) {
            uint64_t seg_hi = (block_hi - seg_lo >= S_j) ? (seg_lo + S_j - 1ULL) : block_hi;
            fp_packed_buf_reset(&pbuf);

            for (size_t pi = p_begin; pi < p_end; pi++) {
                uint64_t p = small_primes[pi];
                uint64_t r_min = (seg_lo + p - 1ULL) / p;
                if (r_min < p) {
                    r_min = p;
                }
                uint64_t r_max = seg_hi / p;
                if (r_min > r_max) {
                    continue;
                }

                uint64_t len_r = r_max - r_min + 1ULL;
                size_t rw = (size_t)(r_min >> 6);
                unsigned rb_off = (unsigned)(r_min & 63ULL);
                uint64_t win = r_rough[rw] >> rb_off;
                if (rb_off > 0U && (rw + 1U) <= (size_t)(max_r >> 6)) {
                    win |= r_rough[rw + 1U] << (64U - rb_off);
                }
                if (len_r < 64ULL) {
                    win &= (1ULL << len_r) - 1ULL;
                }

                uint64_t r_chunk_base = r_min;
                while (win != 0ULL) {
                    uint8_t byte_mask = (uint8_t)(win & 0xFFU);
                    if (byte_mask != 0U) {
                        unsigned cnt = sub_tbl.pop8[byte_mask];
                        uint64_t base_off = p * r_chunk_base - seg_lo;
                        unsigned cnt_lo = (cnt <= sub_tbl.lanes_per_word) ? cnt : sub_tbl.lanes_per_word;
                        uint64_t coords_lo = (sub_tbl.pack_lo[byte_mask] * p) +
                                             base_off * sub_tbl.lane_ones[cnt_lo];
                        if (!fp_packed_buf_push_word_items(&pbuf, coords_lo, cnt_lo, sub_tbl.lane_mask)) {
                            fp_packed_buf_free(&pbuf);
                            free(stream_j.data);
                            free(r_rough);
                            goto fail;
                        }
                        if (cnt > sub_tbl.lanes_per_word) {
                            unsigned cnt_hi = cnt - sub_tbl.lanes_per_word;
                            uint64_t coords_hi = (sub_tbl.pack_hi[byte_mask] * p) +
                                                 base_off * sub_tbl.lane_ones[cnt_hi];
                            if (!fp_packed_buf_push_word_items(&pbuf, coords_hi, cnt_hi, sub_tbl.lane_mask)) {
                                fp_packed_buf_free(&pbuf);
                                free(stream_j.data);
                                free(r_rough);
                                goto fail;
                            }
                        }
                    }
                    win >>= 8;
                    r_chunk_base += 8ULL;
                }
            }

            if (pbuf.total_items > 0U) {
                if (!fp_packed_buf_flush_pad(&pbuf, sentinel)) {
                    fp_packed_buf_free(&pbuf);
                    free(stream_j.data);
                    free(r_rough);
                    goto fail;
                }
                fp_subword_sort(&pbuf, sub_tbl.lane_mask);

                uint64_t seg_word_base = (seg_lo - block_lo) >> 6;
                uint64_t cur_widx = UINT64_MAX;
                uint64_t cur_mask = 0ULL;

                for (size_t wi = 0; wi < pbuf.num_words; wi++) {
                    uint64_t pw = pbuf.words[wi];
                    for (unsigned l = 0; l < pbuf.lanes; l++) {
                        uint64_t off = (pw >> (l * beta_j)) & sub_tbl.lane_mask;
                        if (off == sentinel) {
                            break;
                        }
                        uint64_t widx = seg_word_base + (off >> 6);
                        uint64_t bit = 1ULL << (off & 63U);
                        if (widx != cur_widx) {
                            if (cur_mask != 0ULL && !fp_stream_push(&stream_j, cur_widx, cur_mask)) {
                                fp_packed_buf_free(&pbuf);
                                free(stream_j.data);
                                free(r_rough);
                                goto fail;
                            }
                            cur_widx = widx;
                            cur_mask = bit;
                        } else {
                            cur_mask |= bit;
                        }
                    }
                }
                if (cur_mask != 0ULL && !fp_stream_push(&stream_j, cur_widx, cur_mask)) {
                    fp_packed_buf_free(&pbuf);
                    free(stream_j.data);
                    free(r_rough);
                    goto fail;
                }
            }

            if (block_hi - seg_lo < S_j) {
                break;
            }
            seg_lo += S_j;
        }

        fp_packed_buf_free(&pbuf);
        free(r_rough);
        streams[active_streams++] = stream_j;
    }

    if (active_streams == 0U) {
        free(streams);
        return true;
    }

    /* Stage 3: Balanced Binary Tournament Merge across octave streams */
    while (active_streams > 1U) {
        size_t next_cnt = 0;
        for (size_t i = 0; i + 1U < active_streams; i += 2U) {
            fp_stream_t merged;
            if (!fp_stream_merge2(&streams[i], &streams[i + 1U], &merged)) {
                goto fail;
            }
            free(streams[i].data);
            free(streams[i + 1U].data);
            streams[next_cnt++] = merged;
        }
        if (active_streams & 1U) {
            streams[next_cnt++] = streams[active_streams - 1U];
        }
        active_streams = next_cnt;
    }

    /* Single lockstep scatter pass over block_words */
    const fp_stream_t *root = &streams[0];
    for (size_t i = 0; i < root->len; i++) {
        block_words[root->data[i].word_idx] &= ~root->data[i].mask;
    }

    free(streams[0].data);
    free(streams);
    return true;

fail:
    for (size_t k = 0; k < active_streams; k++) {
        free(streams[k].data);
    }
    free(streams);
    return false;
}

/* Compute strictly disjoint j_start such that 2^j_start > actual_wheel_p */
static unsigned fp_disjoint_j_start(uint64_t actual_wheel_p) {
    unsigned j = 2U;
    while ((1ULL << j) <= actual_wheel_p) {
        j++;
    }
    return j;
}

findprime_bitmap_t findprime(uint64_t n) {
    findprime_bitmap_t res = {NULL, 0, n, 0};
    size_t num_words = (size_t)((n >> 6) + 1ULL);
    res.words = (uint64_t *)calloc(num_words, sizeof(uint64_t));
    if (!res.words) {
        return res;
    }
    res.num_words = num_words;

    if (n < 2ULL) {
        return res;
    }

    if (n < 4096ULL) {
        size_t cnt = 0;
        uint64_t *ps = fp_small_primes(n, &cnt);
        if (!ps) {
            findprime_free(&res);
            return res;
        }
        for (size_t i = 0; i < cnt; i++) {
            res.words[ps[i] >> 6] |= (1ULL << (ps[i] & 63U));
        }
        res.prime_count = (uint64_t)cnt;
        free(ps);
        return res;
    }

    uint64_t sqrt_n = fp_isqrt64(n);
    size_t num_small = 0;
    uint64_t *small_primes = fp_small_primes(sqrt_n, &num_small);
    if (!small_primes) {
        findprime_free(&res);
        return res;
    }

    /* Stage 1: Periodic wheel tiling (strictly p <= actual_wheel_p) */
    uint64_t actual_wheel_p = 2ULL;
    fp_tile_wheel_segment(res.words, num_words, 0ULL, n, small_primes, num_small, 19ULL, &actual_wheel_p);

    unsigned j_start = fp_disjoint_j_start(actual_wheel_p);
    unsigned lg_n = fp_ulog2(n);
    unsigned j_star = (unsigned)fp_isqrt64((uint64_t)lg_n);
    if (j_star < j_start + 1U) {
        j_star = j_start + 1U;
    }
    if ((1ULL << j_star) > sqrt_n) {
        j_star = fp_ulog2(sqrt_n) + 1U;
    }

    /* Stage 1->2 bridge strictly for actual_wheel_p < p < 2^j_start */
    uint64_t oct_lo = 1ULL << j_start;
    for (size_t i = 0; i < num_small; i++) {
        uint64_t p = small_primes[i];
        if (p <= actual_wheel_p) {
            continue;
        }
        if (p >= oct_lo) {
            break;
        }
        for (uint64_t c = p * p; c <= n; c += (p << 1)) {
            res.words[c >> 6] &= ~(1ULL << (c & 63U));
        }
    }

    /* Stages 2 & 3: strictly 2^j_start <= p < 2^j_star */
    if (!fp_sieve_octaves_on_range(res.words, 0ULL, n, j_start, j_star, small_primes, num_small)) {
        free(small_primes);
        findprime_free(&res);
        return res;
    }

    /* Stage 4: Canonical Y-rough Mairson elimination strictly for p >= Y = 2^j_star */
    uint64_t Y = 1ULL << j_star;
    if (Y <= sqrt_n) {
        uint64_t max_ry = n / Y;
        size_t ry_words = (size_t)((max_ry >> 6) + 1ULL);
        uint64_t *r_y = (uint64_t *)malloc(ry_words * sizeof(uint64_t));
        if (!r_y) {
            free(small_primes);
            findprime_free(&res);
            return res;
        }
        memcpy(r_y, res.words, ry_words * sizeof(uint64_t));
        for (size_t i = 0; i < num_small && small_primes[i] < Y; i++) {
            uint64_t q = small_primes[i];
            if (q <= max_ry) {
                r_y[q >> 6] &= ~(1ULL << (q & 63U));
            }
        }
        unsigned ry_tail = (unsigned)((max_ry & 63ULL) + 1ULL);
        if (ry_tail < 64U) {
            r_y[ry_words - 1U] &= (1ULL << ry_tail) - 1ULL;
        }

        uint64_t *defer_buf = NULL;
        size_t defer_cap = 0;

        for (size_t i = 0; i < num_small; i++) {
            uint64_t p = small_primes[i];
            if (p < Y) {
                continue;
            }
            if (p > n / p) {
                break;
            }
            uint64_t r_end = n / p;
            size_t w_start = (size_t)(p >> 6);
            size_t w_end = (size_t)(r_end >> 6);
            size_t defer_len = 0;

            for (size_t wi = w_start; wi <= w_end; wi++) {
                uint64_t w = r_y[wi];
                if (wi == w_start) {
                    w &= (~0ULL) << (p & 63U);
                }
                if (wi == w_end && ((r_end & 63ULL) < 63ULL)) {
                    w &= (1ULL << ((r_end & 63ULL) + 1ULL)) - 1ULL;
                }
                while (w) {
                    unsigned b = fp_ctz64(w);
                    uint64_t r = ((uint64_t)wi << 6) | (uint64_t)b;
                    uint64_t comp = p * r;
                    res.words[comp >> 6] &= ~(1ULL << (comp & 63U));
                    if (comp <= max_ry) {
                        if (defer_len == defer_cap) {
                            size_t ncap = defer_cap ? (defer_cap * 2U) : 256U;
                            uint64_t *nb = (uint64_t *)realloc(defer_buf, ncap * sizeof(uint64_t));
                            if (!nb) {
                                free(defer_buf);
                                free(r_y);
                                free(small_primes);
                                findprime_free(&res);
                                return res;
                            }
                            defer_buf = nb;
                            defer_cap = ncap;
                        }
                        defer_buf[defer_len++] = comp;
                    }
                    w &= w - 1ULL;
                }
            }
            for (size_t d = 0; d < defer_len; d++) {
                uint64_t c = defer_buf[d];
                r_y[c >> 6] &= ~(1ULL << (c & 63U));
            }
        }
        free(defer_buf);
        free(r_y);
    }

    free(small_primes);

    uint64_t total = 0ULL;
    for (size_t i = 0; i < num_words; i++) {
        total += fp_popcnt64(res.words[i]);
    }
    res.prime_count = total;
    return res;
}

void findprime_free(findprime_bitmap_t *bm) {
    if (bm) {
        free(bm->words);
        bm->words = NULL;
        bm->num_words = 0;
        bm->max_n = 0;
        bm->prime_count = 0;
    }
}

uint64_t *findprime_list(uint64_t n, size_t *out_count) {
    if (!out_count) {
        return NULL;
    }
    *out_count = 0;
    findprime_bitmap_t bm = findprime(n);
    if (!bm.words && n >= 2ULL) {
        return NULL;
    }
    size_t cnt = (size_t)bm.prime_count;
    uint64_t *list = (uint64_t *)malloc((cnt ? cnt : 1U) * sizeof(uint64_t));
    if (!list) {
        findprime_free(&bm);
        return NULL;
    }
    size_t idx = 0;
    for (size_t i = 0; i < bm.num_words; i++) {
        uint64_t w = bm.words[i];
        while (w) {
            unsigned b = fp_ctz64(w);
            list[idx++] = ((uint64_t)i << 6) | (uint64_t)b;
            w &= w - 1ULL;
        }
    }
    findprime_free(&bm);
    *out_count = cnt;
    return list;
}

uint64_t findprime_stream(uint64_t n, findprime_segment_fn cb, void *user_ctx) {
    if (n < 2ULL) {
        if (cb) {
            uint64_t zero = 0ULL;
            cb(0ULL, n, &zero, 1U, user_ctx);
        }
        return 0ULL;
    }
    if (n < 65536ULL) {
        findprime_bitmap_t bm = findprime(n);
        uint64_t cnt = bm.prime_count;
        if (cb && bm.words) {
            cb(0ULL, n, bm.words, bm.num_words, user_ctx);
        }
        findprime_free(&bm);
        return cnt;
    }

    uint64_t sqrt_n = fp_isqrt64(n);
    size_t num_small = 0;
    uint64_t *small_primes = fp_small_primes(sqrt_n, &num_small);
    if (!small_primes) {
        return 0ULL;
    }

    unsigned lg_n = fp_ulog2(n);
    unsigned L_Y = (unsigned)fp_isqrt64((uint64_t)lg_n);
    if (L_Y < 4U) {
        L_Y = 4U;
    }
    if (L_Y > lg_n / 4U && lg_n >= 16U) {
        L_Y = lg_n / 4U;
    }
    uint64_t Y0 = 1ULL << L_Y;

    uint64_t raw_bseg = (n / Y0) + 64ULL;
    uint64_t B_seg = (raw_bseg + 63ULL) & ~63ULL;
    size_t seg_cap_words = (size_t)(B_seg >> 6);

    uint64_t band_lo[8], band_hi[8];
    uint64_t *band_rough[8] = {NULL};
    unsigned num_bands = 0;

    uint64_t cur_y = Y0;
    while (cur_y <= sqrt_n && num_bands < 8U) {
        uint64_t next_y = (cur_y <= UINT32_MAX) ? (cur_y * cur_y) : (sqrt_n + 1ULL);
        if (next_y > sqrt_n + 1ULL) {
            next_y = sqrt_n + 1ULL;
        }
        band_lo[num_bands] = cur_y;
        band_hi[num_bands] = next_y;
        band_rough[num_bands] = fp_build_rough_bitmap(n / cur_y, cur_y, small_primes, num_small);
        if (!band_rough[num_bands]) {
            for (unsigned k = 0; k < num_bands; k++) {
                free(band_rough[k]);
            }
            free(small_primes);
            return 0ULL;
        }
        num_bands++;
        cur_y = next_y;
    }

    uint64_t *seg_words = (uint64_t *)malloc(seg_cap_words * sizeof(uint64_t));
    if (!seg_words) {
        for (unsigned k = 0; k < num_bands; k++) {
            free(band_rough[k]);
        }
        free(small_primes);
        return 0ULL;
    }

    uint64_t total_primes = 0ULL;

    for (uint64_t seg_lo = 0ULL; seg_lo <= n; ) {
        uint64_t seg_hi = (n - seg_lo >= B_seg) ? (seg_lo + B_seg - 1ULL) : n;
        size_t nw = (size_t)(((seg_hi - seg_lo) >> 6) + 1ULL);

        uint64_t actual_wheel_p = 2ULL;
        fp_tile_wheel_segment(seg_words, nw, seg_lo, seg_hi, small_primes, num_small, 19ULL, &actual_wheel_p);

        unsigned j_start = fp_disjoint_j_start(actual_wheel_p);
        uint64_t oct_lo = 1ULL << j_start;
        for (size_t i = 0; i < num_small; i++) {
            uint64_t p = small_primes[i];
            if (p <= actual_wheel_p) {
                continue;
            }
            if (p >= oct_lo) {
                break;
            }
            uint64_t start = ((seg_lo + p - 1ULL) / p) * p;
            if (start < p * p) {
                start = p * p;
            }
            if ((start & 1ULL) == 0ULL) {
                start += p;
            }
            for (uint64_t c = start; c <= seg_hi; c += (p << 1)) {
                uint64_t off = c - seg_lo;
                seg_words[off >> 6] &= ~(1ULL << (off & 63U));
            }
        }

        if (!fp_sieve_octaves_on_range(seg_words, seg_lo, seg_hi, j_start, L_Y, small_primes, num_small)) {
            free(seg_words);
            for (unsigned b = 0; b < num_bands; b++) {
                free(band_rough[b]);
            }
            free(small_primes);
            return 0ULL;
        }

        for (unsigned b = 0; b < num_bands; b++) {
            uint64_t blo = band_lo[b];
            uint64_t bhi = band_hi[b];
            const uint64_t *rb = band_rough[b];

            for (size_t i = 0; i < num_small; i++) {
                uint64_t p = small_primes[i];
                if (p < blo) {
                    continue;
                }
                if (p >= bhi || p > seg_hi / p) {
                    break;
                }
                uint64_t r_min = (seg_lo + p - 1ULL) / p;
                if (r_min < p) {
                    r_min = p;
                }
                uint64_t r_max = seg_hi / p;
                if (r_min > r_max) {
                    continue;
                }
                size_t w_start = (size_t)(r_min >> 6);
                size_t w_end = (size_t)(r_max >> 6);
                for (size_t wi = w_start; wi <= w_end; wi++) {
                    uint64_t w = rb[wi];
                    if (wi == w_start) {
                        w &= (~0ULL) << (r_min & 63U);
                    }
                    if (wi == w_end && ((r_max & 63ULL) < 63ULL)) {
                        w &= (1ULL << ((r_max & 63ULL) + 1ULL)) - 1ULL;
                    }
                    while (w) {
                        unsigned bit = fp_ctz64(w);
                        uint64_t r = ((uint64_t)wi << 6) | (uint64_t)bit;
                        uint64_t off = p * r - seg_lo;
                        seg_words[off >> 6] &= ~(1ULL << (off & 63U));
                        w &= w - 1ULL;
                    }
                }
            }
        }

        for (size_t i = 0; i < nw; i++) {
            total_primes += fp_popcnt64(seg_words[i]);
        }
        if (cb) {
            cb(seg_lo, seg_hi, seg_words, nw, user_ctx);
        }

        if (n - seg_lo < B_seg) {
            break;
        }
        seg_lo += B_seg;
    }

    free(seg_words);
    for (unsigned b = 0; b < num_bands; b++) {
        free(band_rough[b]);
    }
    free(small_primes);
    return total_primes;
}
