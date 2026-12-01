#include "findprime.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint8_t *oracle_sieve(uint64_t n, uint64_t *out_cnt) {
    uint8_t *isp = (uint8_t *)malloc((size_t)(n + 1ULL));
    if (!isp) {
        abort();
    }
    memset(isp, 1, (size_t)(n + 1ULL));
    isp[0] = 0;
    if (n >= 1ULL) {
        isp[1] = 0;
    }
    for (uint64_t p = 2; p * p <= n; p++) {
        if (isp[p]) {
            for (uint64_t c = p * p; c <= n; c += p) {
                isp[c] = 0;
            }
        }
    }
    uint64_t cnt = 0;
    for (uint64_t i = 0; i <= n; i++) {
        cnt += isp[i];
    }
    *out_cnt = cnt;
    return isp;
}

typedef struct {
    const uint8_t *oracle;
    uint64_t       max_n;
} stream_verify_ctx_t;

static void verify_segment_cb(
    uint64_t        seg_lo,
    uint64_t        seg_hi,
    const uint64_t *seg_words,
    size_t          num_words,
    void           *user_ctx
) {
    const stream_verify_ctx_t *ctx = (const stream_verify_ctx_t *)user_ctx;
    (void)num_words;
    for (uint64_t x = seg_lo; x <= seg_hi; x++) {
        uint64_t off = x - seg_lo;
        bool got = ((seg_words[off >> 6] >> (off & 63U)) & 1ULL) != 0ULL;
        bool exp = (ctx->oracle[x] != 0U);
        if (got != exp) {
            fprintf(stderr, "STREAM MISMATCH at n=%" PRIu64 ", x=%" PRIu64 ": got=%d exp=%d\n",
                    ctx->max_n, x, (int)got, (int)exp);
            abort();
        }
    }
}

static void check_exact_n(uint64_t n) {
    uint64_t exp_cnt = 0;
    uint8_t *oracle = oracle_sieve(n, &exp_cnt);

    findprime_bitmap_t bm = findprime(n);
    if (bm.prime_count != exp_cnt) {
        fprintf(stderr, "COUNT MISMATCH at n=%" PRIu64 ": got=%" PRIu64 " exp=%" PRIu64 "\n",
                n, bm.prime_count, exp_cnt);
        abort();
    }
    for (uint64_t x = 0; x <= n; x++) {
        if (findprime_is_prime(&bm, x) != (oracle[x] != 0U)) {
            fprintf(stderr, "BITMAP MISMATCH at n=%" PRIu64 ", x=%" PRIu64 "\n", n, x);
            abort();
        }
    }
    findprime_free(&bm);

    size_t list_cnt = 0;
    uint64_t *plist = findprime_list(n, &list_cnt);
    if ((uint64_t)list_cnt != exp_cnt) {
        fprintf(stderr, "LIST COUNT MISMATCH at n=%" PRIu64 "\n", n);
        abort();
    }
    size_t idx = 0;
    for (uint64_t x = 0; x <= n; x++) {
        if (oracle[x]) {
            if (plist[idx++] != x) {
                fprintf(stderr, "LIST ELEMENT MISMATCH at n=%" PRIu64 "\n", n);
                abort();
            }
        }
    }
    free(plist);

    stream_verify_ctx_t sctx = {oracle, n};
    uint64_t scnt = findprime_stream(n, verify_segment_cb, &sctx);
    if (scnt != exp_cnt) {
        fprintf(stderr, "STREAM COUNT MISMATCH at n=%" PRIu64 ": got=%" PRIu64 " exp=%" PRIu64 "\n",
                n, scnt, exp_cnt);
        abort();
    }

    free(oracle);
}

int main(void) {
    printf("[1/4] Exhaustive bit-for-bit sweep for all n in [0, 2000]...\n");
    for (uint64_t n = 0; n <= 2000ULL; n++) {
        check_exact_n(n);
    }

    printf("[2/4] Word/segment/octave boundary & power-of-two checks...\n");
    const uint64_t boundaries[] = {
        4095ULL, 4096ULL, 4097ULL,
        8191ULL, 8192ULL, 8193ULL,
        16383ULL, 16384ULL, 16385ULL,
        65535ULL, 65536ULL, 65537ULL,
        100000ULL, 131071ULL, 131072ULL, 131073ULL,
        262143ULL, 262144ULL, 262145ULL,
        1000000ULL, 2000000ULL
    };
    for (size_t i = 0; i < sizeof(boundaries) / sizeof(boundaries[0]); i++) {
        check_exact_n(boundaries[i]);
    }

    printf("[3/4] Large-scale exact oracle + known pi(10^7) & pi(5*10^7) verification...\n");
    check_exact_n(10000000ULL);

    findprime_bitmap_t bm50m = findprime(50000000ULL);
    if (bm50m.prime_count != 3001134ULL) {
        fprintf(stderr, "pi(50,000,000) mismatch: got %" PRIu64 "\n", bm50m.prime_count);
        abort();
    }
    findprime_free(&bm50m);

    printf("[4/4] Sublinear-space streaming verification at n = 50,000,000...\n");
    uint64_t stream50m = findprime_stream(50000000ULL, NULL, NULL);
    if (stream50m != 3001134ULL) {
        fprintf(stderr, "stream pi(50,000,000) mismatch: got %" PRIu64 "\n", stream50m);
        abort();
    }

    printf("ALL TESTS PASSED (0..2000 exhaustive, boundary suite, 10^7 bit-for-bit, 5*10^7 bitmap & stream)!\n");
    return 0;
}
