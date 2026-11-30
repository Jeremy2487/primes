#include "sieve.h"
#include "wheel_dag.h"

#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

__extension__ typedef unsigned __int128 u128;

#define SIEVE_SLAB_CAP     4096U
#define DEFAULT_WHEEL_CAP  9699690ULL
#define SLICE_L0_WORDS     4096U   /* 4096 * 8B = 32 KiB L1-resident slice */
#define MAX_TPL_PRIMES     64U

typedef struct WordTemplate {
    uint32_t  prime;
    uint32_t  len_words;   /* W_unit * prime */
    uint32_t  phase;
    uint64_t *words;       /* 1 = keep, 0 = purge multiple of `prime` */
} WordTemplate;

struct sieve {
    uint64_t      out_buf[SIEVE_SLAB_CAP];
    size_t        out_pos;
    size_t        out_len;

    uint64_t      limit;
    uint64_t      sqrt_n;

    CompiledWheel wheel;
    uint64_t      B64;
    uint64_t      inv_B;
    uint32_t     *rem_to_spoke;   /* [0 .. B - 1] -> spoke idx in [0, phi)     */
    uint32_t     *le_spoke_count; /* [0 .. B - 1] -> count of spokes <= r      */

    /* Word-aligned super-period (k_align copies of W_{p_b} = W_unit * 64 spokes) */
    uint32_t      k_align;
    uint32_t      phi_w;          /* k_align * phi_B == 64 * W_unit            */
    uint32_t      W_unit;
    uint64_t      B_w;            /* k_align * B                               */
    uint32_t     *super_spokes;   /* [0 .. phi_w - 1]: offsets in [0, B_w)     */

    /* 3-Level 64-ary Coalescing Gap-Purging Graph */
    uint64_t      total_spokes;
    uint64_t      num_l0_words;
    uint64_t      num_l1_words;
    uint64_t      num_l2_words;
    uint64_t     *l0;             /* 1 = Open, 0 = Purged Gap                  */
    uint64_t     *l1;             /* bit b == 1 iff l0[64*g + b] != 0          */
    uint64_t     *l2;             /* bit b == 1 iff l1[64*top + b] != 0        */

    /* Streaming readout cursor over L2 -> L1 -> L0 */
    bool          base_emitted;
    bool          done;
    uint64_t      emit_top;
    uint64_t      emit_tmask;
    uint64_t      emit_g;
    uint64_t      emit_gmask;

    SieveStats    stats;
};

static uint64_t isqrt64(uint64_t n) {
    if (n < 2ULL) {
        return n;
    }
    uint64_t x = (uint64_t)sqrt((double)n);
    while (x > n / x) {
        x--;
    }
    while ((x + 1ULL) != 0ULL && (x + 1ULL) <= n / (x + 1ULL)) {
        x++;
    }
    return x;
}

static inline void fast_divmod_B(
    uint64_t B64, uint64_t inv_B, uint64_t t, uint64_t *q_out, uint32_t *r_out
) {
    uint64_t q = (uint64_t)(((u128)t * (u128)inv_B) >> 64U);
    uint64_t r = t - q * B64;
    if (r >= B64) {
        r -= B64;
        q += 1ULL;
    }
    *q_out = q;
    *r_out = (uint32_t)r;
}

static bool is_small_prime(uint32_t x) {
    if (x < 2U) {
        return false;
    }
    if ((x & 1U) == 0U) {
        return x == 2U;
    }
    for (uint32_t d = 3U; d <= x / d; d += 2U) {
        if ((x % d) == 0U) {
            return false;
        }
    }
    return true;
}

static uint64_t next_open_spoke(
    const sieve *s, uint64_t s_start, uint64_t *ops_counter
) {
    uint64_t w = s_start >> 6U;
    if (w >= s->num_l0_words) {
        return UINT64_MAX;
    }
    uint32_t b0 = (uint32_t)(s_start & 63ULL);
    uint64_t bits = s->l0[w] & (~0ULL << b0);
    *ops_counter += 2ULL;
    if (bits != 0ULL) {
        return (w << 6U) | (uint64_t)__builtin_ctzll(bits);
    }

    uint64_t w_next = w + 1ULL;
    if (w_next >= s->num_l0_words) {
        return UINT64_MAX;
    }

    uint64_t g0 = w_next >> 6U;
    uint32_t gb0 = (uint32_t)(w_next & 63ULL);
    uint64_t gmask = s->l1[g0] & (~0ULL << gb0);
    *ops_counter += 2ULL;
    if (gmask != 0ULL) {
        uint64_t w_hit = (g0 << 6U) | (uint64_t)__builtin_ctzll(gmask);
        uint64_t lbits = s->l0[w_hit];
        assert(lbits != 0ULL);
        *ops_counter += 2ULL;
        return (w_hit << 6U) | (uint64_t)__builtin_ctzll(lbits);
    }

    uint64_t g_next = g0 + 1ULL;
    if (g_next >= s->num_l1_words) {
        return UINT64_MAX;
    }

    uint64_t top = g_next >> 6U;
    uint32_t tb0 = (uint32_t)(g_next & 63ULL);
    uint64_t tmask = s->l2[top] & (~0ULL << tb0);
    *ops_counter += 2ULL;

    for (;;) {
        if (tmask != 0ULL) {
            uint64_t g_hit = (top << 6U) | (uint64_t)__builtin_ctzll(tmask);
            uint64_t gm = s->l1[g_hit];
            assert(gm != 0ULL);
            uint64_t w_hit = (g_hit << 6U) | (uint64_t)__builtin_ctzll(gm);
            uint64_t lb = s->l0[w_hit];
            assert(lb != 0ULL);
            *ops_counter += 4ULL;
            return (w_hit << 6U) | (uint64_t)__builtin_ctzll(lb);
        }
        top++;
        if (top >= s->num_l2_words) {
            return UINT64_MAX;
        }
        tmask = s->l2[top];
        *ops_counter += 1ULL;
    }
}

static inline uint64_t decode_spoke(const sieve *s, uint64_t s_idx) {
    uint64_t w = s_idx >> 6U;
    uint64_t super_c = w / (uint64_t)s->W_unit;
    uint32_t rem_w = (uint32_t)(w - super_c * (uint64_t)s->W_unit);
    return super_c * s->B_w + (uint64_t)s->super_spokes[(rem_w << 6U) | (uint32_t)(s_idx & 63ULL)];
}

static inline uint64_t encode_rough_int(const sieve *s, uint64_t x) {
    uint64_t c = 0ULL;
    uint32_t r = 0U;
    fast_divmod_B(s->B64, s->inv_B, x, &c, &r);
    uint32_t sp = s->rem_to_spoke[r];
    assert(sp < s->wheel.phi_B);
    return c * (uint64_t)s->wheel.phi_B + (uint64_t)sp;
}

static bool build_and_purge_graph(sieve *s, int32_t max_templates) {
    const uint64_t B64 = s->B64;
    const uint64_t inv_B = s->inv_B;
    const uint32_t phi = s->wheel.phi_B;
    const uint32_t W_unit = s->W_unit;
    const uint32_t phi_w = s->phi_w;
    const uint64_t B_w = s->B_w;
    const uint32_t * restrict rem_to_spoke = s->rem_to_spoke;
    const uint32_t * restrict le_spoke_count = s->le_spoke_count;
    const uint32_t * restrict super_spokes = s->super_spokes;

    WordTemplate tpls[MAX_TPL_PRIMES];
    memset(tpls, 0, sizeof(tpls));
    uint32_t num_tpl = 0U;
    uint32_t p_tpl_max = s->wheel.p_b;

    uint32_t max_allowed = (max_templates < 0)
        ? MAX_TPL_PRIMES
        : ((uint32_t)max_templates < MAX_TPL_PRIMES ? (uint32_t)max_templates : MAX_TPL_PRIMES);

    double density = (double)phi / (double)B64;
    double pre_tpl_density = density;

    for (uint32_t cand = s->wheel.p_b + 2U;
         num_tpl < max_allowed && (uint64_t)cand <= s->sqrt_n;
         cand += 2U) {
        if (!is_small_prime(cand)) {
            continue;
        }
        uint64_t t_words = (uint64_t)W_unit * (uint64_t)cand;
        if (max_templates < 0) {
            if (t_words > 16384ULL || t_words * 4ULL > s->num_l0_words) {
                break;
            }
            double expected_strikes = density * (double)s->limit / (double)cand;
            double saved_ops = 10.5 * expected_strikes;
            double cost_ops = (double)s->num_l0_words * 1.25 + (double)t_words + (double)phi_w * 5.0;
            if (saved_ops <= cost_ops * 1.15) {
                break;
            }
        } else if (t_words > 32768ULL) {
            break;
        }

        uint64_t *tw = (uint64_t *)malloc((size_t)t_words * sizeof(uint64_t));
        if (!tw) {
            for (uint32_t k = 0U; k < num_tpl; k++) {
                free(tpls[k].words);
            }
            return false;
        }
        memset(tw, 0xFF, (size_t)t_words * sizeof(uint64_t));
        s->stats.ops_template_paste += t_words;

        for (uint32_t j = 0U; j < phi_w; j++) {
            uint64_t mult_val = (uint64_t)cand * (uint64_t)super_spokes[j];
            uint64_t tc = 0ULL;
            uint32_t tr = 0U;
            fast_divmod_B(B64, inv_B, mult_val, &tc, &tr);
            uint64_t s_idx = tc * (uint64_t)phi + (uint64_t)rem_to_spoke[tr];
            assert((s_idx >> 6U) < t_words);
            tw[s_idx >> 6U] &= ~(1ULL << (s_idx & 63ULL));
        }
        s->stats.ops_template_paste += (uint64_t)phi_w * 5ULL;

        tpls[num_tpl].prime = cand;
        tpls[num_tpl].len_words = (uint32_t)t_words;
        tpls[num_tpl].phase = 0U;
        tpls[num_tpl].words = tw;
        p_tpl_max = cand;
        num_tpl++;
        density *= (double)(cand - 1U) / (double)cand;
    }

    s->stats.template_primes = num_tpl;
    s->stats.p_template_max = p_tpl_max;
    if (num_tpl > 0U) {
        double bulk_frac = pre_tpl_density - density;
        if (bulk_frac > 0.0) {
            s->stats.template_strikes_est = (uint64_t)(bulk_frac * (double)s->limit);
        }
    }

    uint64_t tpl_prime_spoke[MAX_TPL_PRIMES];
    for (uint32_t i = 0U; i < num_tpl; i++) {
        tpl_prime_spoke[i] = encode_rough_int(s, (uint64_t)tpls[i].prime);
    }

    uint64_t * restrict l0 = s->l0;
    uint64_t * restrict l1 = s->l1;
    uint64_t * restrict l2 = s->l2;
    uint64_t l0_collapsed = 0ULL;
    uint64_t l1_collapsed = 0ULL;
    uint64_t paste_ops = 0ULL;

    for (uint64_t w_start = 0ULL; w_start < s->num_l0_words; w_start += SLICE_L0_WORDS) {
        uint64_t w_end = w_start + SLICE_L0_WORDS;
        if (w_end > s->num_l0_words) {
            w_end = s->num_l0_words;
        }
        size_t slice_len = (size_t)(w_end - w_start);
        uint64_t * restrict dst_slice = &l0[w_start];

        memset(dst_slice, 0xFF, slice_len * sizeof(uint64_t));
        paste_ops += (uint64_t)slice_len;

        for (uint32_t i = 0U; i < num_tpl; i++) {
            const uint64_t * restrict src_tpl = tpls[i].words;
            uint32_t tlen = tpls[i].len_words;
            uint32_t ph = tpls[i].phase;
            size_t rem = slice_len;
            uint64_t * restrict d = dst_slice;
            while (rem > 0U) {
                size_t chunk = tlen - ph;
                if (chunk > rem) {
                    chunk = rem;
                }
                const uint64_t * restrict sc = &src_tpl[ph];
                for (size_t k = 0U; k < chunk; k++) {
                    d[k] &= sc[k];
                }
                d += chunk;
                rem -= chunk;
                ph += (uint32_t)chunk;
                if (ph == tlen) {
                    ph = 0U;
                }
            }
            tpls[i].phase = ph;
            paste_ops += (uint64_t)slice_len;
        }

        if (w_start == 0ULL) {
            l0[0] &= ~1ULL;
        }
        for (uint32_t i = 0U; i < num_tpl; i++) {
            uint64_t sp_q = tpl_prime_spoke[i];
            uint64_t w_q = sp_q >> 6U;
            if (w_q >= w_start && w_q < w_end && sp_q < s->total_spokes) {
                l0[w_q] |= (1ULL << (sp_q & 63ULL));
            }
        }
        if (w_end == s->num_l0_words) {
            uint32_t tail_bits = (uint32_t)(s->total_spokes & 63ULL);
            if (tail_bits != 0U) {
                l0[s->num_l0_words - 1ULL] &= ((1ULL << tail_bits) - 1ULL);
            } else if (s->total_spokes == 0ULL) {
                l0[0] = 0ULL;
            }
        }

        uint64_t g_start = w_start >> 6U;
        uint64_t g_end = (w_end + 63ULL) >> 6U;
        uint64_t top_idx = g_start >> 6U;
        uint64_t tmask = 0ULL;

        for (uint64_t g = g_start; g < g_end; g++) {
            uint64_t gw_lo = g << 6U;
            uint64_t gw_hi = gw_lo + 64ULL;
            if (gw_hi > w_end) {
                gw_hi = w_end;
            }
            uint64_t gmask = 0ULL;
            for (uint64_t w = gw_lo; w < gw_hi; w++) {
                if (l0[w] != 0ULL) {
                    gmask |= (1ULL << (w & 63ULL));
                } else {
                    l0_collapsed += 1ULL;
                }
            }
            l1[g] = gmask;
            if (gmask != 0ULL) {
                tmask |= (1ULL << (g & 63ULL));
            } else {
                l1_collapsed += 1ULL;
            }
            paste_ops += (gw_hi - gw_lo) + 2ULL;
        }
        l2[top_idx] = tmask;
    }

    for (uint32_t i = 0U; i < num_tpl; i++) {
        free(tpls[i].words);
    }
    s->stats.ops_template_paste += paste_ops;

    uint64_t purge_ops = 0ULL;
    uint64_t indiv_purges = 0ULL;
    uint64_t s_search = (num_tpl > 0U) ? (tpl_prime_spoke[num_tpl - 1U] + 1ULL) : 1ULL;

    while (s_search < s->total_spokes) {
        uint64_t s_p = next_open_spoke(s, s_search, &purge_ops);
        if (s_p == UINT64_MAX) {
            break;
        }
        uint64_t p = decode_spoke(s, s_p);
        purge_ops += 3ULL;
        if (p > s->sqrt_n) {
            break;
        }

        uint64_t max_m = s->limit / p;
        uint64_t c_M = 0ULL;
        uint32_t r_M = 0U;
        fast_divmod_B(B64, inv_B, max_m, &c_M, &r_M);
        uint64_t s_hi = c_M * (uint64_t)phi + (uint64_t)le_spoke_count[r_M] - 1ULL;
        purge_ops += 5ULL;

        uint64_t w_lo = s_p >> 6U;
        uint64_t w_hi = s_hi >> 6U;
        uint64_t lo_mask = ~0ULL << (s_p & 63ULL);
        uint64_t hi_mask = ((s_hi & 63ULL) == 63ULL)
            ? ~0ULL
            : ((1ULL << ((s_hi & 63ULL) + 1ULL)) - 1ULL);

        if (w_lo == w_hi) {
            uint64_t bits = l0[w_lo] & lo_mask & hi_mask;
            uint64_t super_c = w_lo / (uint64_t)W_unit;
            uint32_t rem_w = (uint32_t)(w_lo - super_c * (uint64_t)W_unit);
            uint64_t word_base = super_c * B_w;
            const uint32_t * restrict w_spokes = &super_spokes[(size_t)rem_w << 6U];
            purge_ops += 4ULL;

            while (bits != 0ULL) {
                uint32_t b = 63U - (uint32_t)__builtin_clzll(bits);
                bits ^= (1ULL << b);
                uint64_t m = word_base + (uint64_t)w_spokes[b];
                uint64_t target = p * m;

                uint64_t tc = 0ULL;
                uint32_t tr = 0U;
                fast_divmod_B(B64, inv_B, target, &tc, &tr);
                uint64_t st_idx = tc * (uint64_t)phi + (uint64_t)rem_to_spoke[tr];
                uint64_t wt = st_idx >> 6U;
                uint64_t tbit = 1ULL << (st_idx & 63ULL);

                uint64_t old_w = l0[wt];
                if (__builtin_expect((old_w & tbit) == 0ULL, 0)) {
                    s->stats.wasted_hits += 1ULL;
                } else {
                    uint64_t new_w = old_w & ~tbit;
                    l0[wt] = new_w;
                    indiv_purges += 1ULL;
                    if (__builtin_expect(new_w == 0ULL, 0)) {
                        l0_collapsed += 1ULL;
                        uint64_t gt = wt >> 6U;
                        uint64_t new_g = l1[gt] & ~(1ULL << (wt & 63ULL));
                        l1[gt] = new_g;
                        if (__builtin_expect(new_g == 0ULL, 0)) {
                            l1_collapsed += 1ULL;
                            l2[gt >> 6U] &= ~(1ULL << (gt & 63ULL));
                        }
                    }
                }
                purge_ops += 9ULL;
            }
        } else {
            uint64_t g_lo = w_lo >> 6U;
            uint64_t g_hi = w_hi >> 6U;

            for (uint64_t g = g_hi + 1ULL; g-- > g_lo; ) {
                uint64_t top_word = l2[g >> 6U];
                purge_ops += 1ULL;
                if (__builtin_expect((top_word & (1ULL << (g & 63ULL))) == 0ULL, 0)) {
                    if (top_word == 0ULL) {
                        uint64_t block_floor = (g >> 6U) << 6U;
                        g = (block_floor > g_lo) ? block_floor : g_lo;
                    }
                    continue;
                }

                uint64_t gmask = l1[g];
                if (g == g_hi) {
                    uint32_t whi_b = (uint32_t)(w_hi & 63ULL);
                    gmask &= (whi_b == 63U) ? ~0ULL : ((1ULL << (whi_b + 1U)) - 1ULL);
                }
                if (g == g_lo) {
                    gmask &= (~0ULL << (w_lo & 63ULL));
                }
                purge_ops += 2ULL;

                while (gmask != 0ULL) {
                    uint32_t wb = 63U - (uint32_t)__builtin_clzll(gmask);
                    gmask ^= (1ULL << wb);
                    uint64_t w = (g << 6U) | (uint64_t)wb;
                    uint64_t bits = l0[w];
                    if (w == w_hi) {
                        bits &= hi_mask;
                    }
                    if (w == w_lo) {
                        bits &= lo_mask;
                    }

                    uint64_t super_c = w / (uint64_t)W_unit;
                    uint32_t rem_w = (uint32_t)(w - super_c * (uint64_t)W_unit);
                    uint64_t word_base = super_c * B_w;
                    const uint32_t * restrict w_spokes = &super_spokes[(size_t)rem_w << 6U];
                    purge_ops += 4ULL;

                    while (bits != 0ULL) {
                        uint32_t b = 63U - (uint32_t)__builtin_clzll(bits);
                        bits ^= (1ULL << b);
                        uint64_t m = word_base + (uint64_t)w_spokes[b];
                        uint64_t target = p * m;

                        uint64_t tc = 0ULL;
                        uint32_t tr = 0U;
                        fast_divmod_B(B64, inv_B, target, &tc, &tr);
                        uint64_t st_idx = tc * (uint64_t)phi + (uint64_t)rem_to_spoke[tr];
                        uint64_t wt = st_idx >> 6U;
                        uint64_t tbit = 1ULL << (st_idx & 63ULL);

                        uint64_t old_w = l0[wt];
                        if (__builtin_expect((old_w & tbit) == 0ULL, 0)) {
                            s->stats.wasted_hits += 1ULL;
                        } else {
                            uint64_t new_w = old_w & ~tbit;
                            l0[wt] = new_w;
                            indiv_purges += 1ULL;
                            if (__builtin_expect(new_w == 0ULL, 0)) {
                                l0_collapsed += 1ULL;
                                uint64_t gt = wt >> 6U;
                                uint64_t new_g = l1[gt] & ~(1ULL << (wt & 63ULL));
                                l1[gt] = new_g;
                                if (__builtin_expect(new_g == 0ULL, 0)) {
                                    l1_collapsed += 1ULL;
                                    l2[gt >> 6U] &= ~(1ULL << (gt & 63ULL));
                                }
                            }
                        }
                        purge_ops += 9ULL;
                    }
                }
            }
        }

        s_search = s_p + 1ULL;
    }

    s->stats.individual_purges = indiv_purges;
    s->stats.l0_gaps_collapsed = l0_collapsed;
    s->stats.l1_gaps_collapsed = l1_collapsed;
    s->stats.ops_gap_purge += purge_ops;
    return true;
}

static void sieve_refill(sieve *s) {
    s->out_pos = 0U;
    s->out_len = 0U;
    if (s->done) {
        return;
    }

    size_t out_len = 0U;
    uint64_t emit_ops = 0ULL;

    if (!s->base_emitted) {
        s->base_emitted = true;
        if (s->limit < 2ULL) {
            s->done = true;
            return;
        }
        for (uint32_t i = 0U; i < s->wheel.num_base_primes; i++) {
            uint64_t bp = (uint64_t)s->wheel.base_primes[i];
            emit_ops += 1ULL;
            if (bp > s->limit) {
                s->out_len = out_len;
                s->stats.primes_emitted += (uint64_t)out_len;
                s->stats.ops_prime_emit += emit_ops;
                s->done = true;
                return;
            }
            s->out_buf[out_len++] = bp;
            emit_ops += 1ULL;
        }
        if (s->total_spokes == 0ULL || s->limit <= (uint64_t)s->wheel.p_b) {
            s->out_len = out_len;
            s->stats.primes_emitted += (uint64_t)out_len;
            s->stats.ops_prime_emit += emit_ops;
            s->done = true;
            return;
        }
        s->emit_top = 0ULL;
        s->emit_tmask = s->l2[0];
        s->emit_g = 0ULL;
        s->emit_gmask = 0ULL;
        emit_ops += 1ULL;
    }

    const uint64_t * restrict l0 = s->l0;
    const uint64_t * restrict l1 = s->l1;
    const uint64_t * restrict l2 = s->l2;
    const uint32_t * restrict super_spokes = s->super_spokes;
    uint64_t * restrict out_buf = s->out_buf;
    const uint32_t W_unit = s->W_unit;
    const uint64_t B_w = s->B_w;

    uint64_t top = s->emit_top;
    uint64_t tmask = s->emit_tmask;
    uint64_t g = s->emit_g;
    uint64_t gmask = s->emit_gmask;
    uint64_t primes_added = 0ULL;

    while ((out_len + 64U) <= SIEVE_SLAB_CAP) {
        while (gmask == 0ULL) {
            while (tmask == 0ULL) {
                top++;
                if (top >= s->num_l2_words) {
                    s->emit_top = top;
                    s->emit_tmask = 0ULL;
                    s->emit_gmask = 0ULL;
                    s->done = true;
                    goto finish;
                }
                tmask = l2[top];
                emit_ops += 1ULL;
            }
            uint32_t gb = (uint32_t)__builtin_ctzll(tmask);
            tmask &= (tmask - 1ULL);
            g = (top << 6U) | (uint64_t)gb;
            gmask = l1[g];
            emit_ops += 2ULL;
        }

        uint32_t wb = (uint32_t)__builtin_ctzll(gmask);
        gmask &= (gmask - 1ULL);
        uint64_t w = (g << 6U) | (uint64_t)wb;
        uint64_t bits = l0[w];
        assert(bits != 0ULL);

        uint64_t super_c = w / (uint64_t)W_unit;
        uint32_t rem_w = (uint32_t)(w - super_c * (uint64_t)W_unit);
        uint64_t word_base = super_c * B_w;
        const uint32_t * restrict w_spokes = &super_spokes[(size_t)rem_w << 6U];
        emit_ops += 3ULL;

        while (bits != 0ULL) {
            uint32_t b = (uint32_t)__builtin_ctzll(bits);
            out_buf[out_len++] = word_base + (uint64_t)w_spokes[b];
            bits &= (bits - 1ULL);
            primes_added += 1ULL;
            emit_ops += 3ULL;
        }
    }

    s->emit_top = top;
    s->emit_tmask = tmask;
    s->emit_g = g;
    s->emit_gmask = gmask;

finish:
    s->out_len = out_len;
    s->stats.primes_emitted += primes_added;
    s->stats.ops_prime_emit += emit_ops;
}

sieve_status sieve_create_configured(
    uint64_t limit, uint64_t max_wheel_B, int32_t max_templates, sieve **out
) {
    if (!out) {
        return SIEVE_ERROR;
    }
    *out = NULL;

    sieve *s = (sieve *)calloc(1U, sizeof(sieve));
    if (!s) {
        return SIEVE_ERROR;
    }
    s->limit = limit;
    s->sqrt_n = isqrt64(limit);
    s->stats.limit = limit;

    uint64_t target_B = (s->sqrt_n > 210ULL) ? s->sqrt_n : 210ULL;
    if (max_wheel_B >= 2ULL && target_B > max_wheel_B) {
        target_B = max_wheel_B;
    }

    if (!wheel_compile_dynamic(target_B, &s->wheel, NULL)) {
        free(s);
        return SIEVE_ERROR;
    }

    s->B64 = (uint64_t)s->wheel.B;
    s->inv_B = UINT64_MAX / s->B64;
    s->stats.wheel_B = s->wheel.B;
    s->stats.wheel_phi = s->wheel.phi_B;
    s->stats.wheel_p_b = s->wheel.p_b;

    if (limit <= (uint64_t)s->wheel.p_b) {
        s->stats.ops_wheel_build = s->wheel.build_elem_ops;
        *out = s;
        return SIEVE_OK;
    }

    uint32_t k_align = 1U;
    while (((k_align * s->wheel.phi_B) & 63U) != 0U) {
        k_align <<= 1U;
    }
    s->k_align = k_align;
    s->phi_w = k_align * s->wheel.phi_B;
    s->W_unit = s->phi_w >> 6U;
    s->B_w = (uint64_t)k_align * s->B64;
    s->stats.word_unit = s->W_unit;

    s->rem_to_spoke = (uint32_t *)malloc((size_t)s->wheel.B * sizeof(uint32_t));
    s->le_spoke_count = (uint32_t *)malloc((size_t)s->wheel.B * sizeof(uint32_t));
    s->super_spokes = (uint32_t *)malloc((size_t)s->phi_w * sizeof(uint32_t));
    if (!s->rem_to_spoke || !s->le_spoke_count || !s->super_spokes) {
        sieve_destroy(s);
        return SIEVE_ERROR;
    }

    memset(s->rem_to_spoke, 0xFF, (size_t)s->wheel.B * sizeof(uint32_t));
    for (uint32_t i = 0U; i < s->wheel.phi_B; i++) {
        s->rem_to_spoke[s->wheel.spokes[i]] = i;
    }
    uint32_t cnt = 0U;
    for (uint32_t r = 0U; r < s->wheel.B; r++) {
        if (s->rem_to_spoke[r] != UINT32_MAX) {
            cnt++;
        }
        s->le_spoke_count[r] = cnt;
    }
    for (uint32_t a = 0U; a < k_align; a++) {
        uint32_t base = a * s->wheel.B;
        for (uint32_t j = 0U; j < s->wheel.phi_B; j++) {
            s->super_spokes[a * s->wheel.phi_B + j] = base + s->wheel.spokes[j];
        }
    }

    s->stats.ops_wheel_build =
        s->wheel.build_elem_ops + (uint64_t)s->wheel.B * 2ULL + (uint64_t)s->phi_w;

    uint64_t c_lim = 0ULL;
    uint32_t r_lim = 0U;
    fast_divmod_B(s->B64, s->inv_B, limit, &c_lim, &r_lim);
    s->total_spokes = c_lim * (uint64_t)s->wheel.phi_B + (uint64_t)s->le_spoke_count[r_lim];
    s->num_l0_words = (s->total_spokes + 63ULL) >> 6U;
    if (s->num_l0_words == 0ULL) {
        s->num_l0_words = 1ULL;
    }
    s->num_l1_words = (s->num_l0_words + 63ULL) >> 6U;
    s->num_l2_words = (s->num_l1_words + 63ULL) >> 6U;

    s->stats.total_spokes = s->total_spokes;
    s->stats.l0_words = s->num_l0_words;
    s->stats.l1_words = s->num_l1_words;
    s->stats.l2_words = s->num_l2_words;

    s->l0 = (uint64_t *)malloc((size_t)s->num_l0_words * sizeof(uint64_t));
    s->l1 = (uint64_t *)calloc((size_t)s->num_l1_words, sizeof(uint64_t));
    s->l2 = (uint64_t *)calloc((size_t)s->num_l2_words, sizeof(uint64_t));
    if (!s->l0 || !s->l1 || !s->l2) {
        sieve_destroy(s);
        return SIEVE_ERROR;
    }

    s->stats.graph_bytes =
        ((size_t)s->num_l0_words + (size_t)s->num_l1_words + (size_t)s->num_l2_words) * sizeof(uint64_t) +
        ((size_t)s->wheel.B * 2U + (size_t)s->phi_w + (size_t)s->wheel.phi_B) * sizeof(uint32_t);

    if (!build_and_purge_graph(s, max_templates)) {
        sieve_destroy(s);
        return SIEVE_ERROR;
    }

    *out = s;
    return SIEVE_OK;
}

sieve_status sieve_create(uint64_t limit, sieve **out) {
    return sieve_create_configured(limit, DEFAULT_WHEEL_CAP, -1, out);
}

size_t sieve_next_slab(sieve *it, const uint64_t **primes_out) {
    if (it->out_pos >= it->out_len) {
        sieve_refill(it);
    }
    size_t rem = it->out_len - it->out_pos;
    if (primes_out) {
        *primes_out = &it->out_buf[it->out_pos];
    }
    it->out_pos = it->out_len;
    return rem;
}

sieve_status sieve_next(sieve *it, uint64_t *prime_out) {
    if (__builtin_expect(it->out_pos >= it->out_len, 0)) {
        sieve_refill(it);
        if (it->out_len == 0U) {
            return SIEVE_END;
        }
    }
    *prime_out = it->out_buf[it->out_pos++];
    return SIEVE_OK;
}

bool sieve_verify_gap_hierarchy(const sieve *it) {
    if (!it || it->limit <= (uint64_t)it->wheel.p_b) {
        return true;
    }
    for (uint64_t g = 0ULL; g < it->num_l1_words; g++) {
        uint64_t expected_g = 0ULL;
        uint64_t w_lo = g << 6U;
        uint64_t w_hi = w_lo + 64ULL;
        if (w_hi > it->num_l0_words) {
            w_hi = it->num_l0_words;
        }
        for (uint64_t w = w_lo; w < w_hi; w++) {
            if (it->l0[w] != 0ULL) {
                expected_g |= (1ULL << (w & 63ULL));
            }
        }
        if (it->l1[g] != expected_g) {
            return false;
        }
    }
    for (uint64_t top = 0ULL; top < it->num_l2_words; top++) {
        uint64_t expected_top = 0ULL;
        uint64_t g_lo = top << 6U;
        uint64_t g_hi = g_lo + 64ULL;
        if (g_hi > it->num_l1_words) {
            g_hi = it->num_l1_words;
        }
        for (uint64_t g = g_lo; g < g_hi; g++) {
            if (it->l1[g] != 0ULL) {
                expected_top |= (1ULL << (g & 63ULL));
            }
        }
        if (it->l2[top] != expected_top) {
            return false;
        }
    }
    return true;
}

SieveStats sieve_get_stats(const sieve *it) {
    SieveStats st = it->stats;
    st.elem_ops =
        st.ops_wheel_build +
        st.ops_template_paste +
        st.ops_gap_purge +
        st.ops_prime_emit;
    return st;
}

void sieve_destroy(sieve *it) {
    if (!it) {
        return;
    }
    wheel_compiled_free(&it->wheel);
    free(it->rem_to_spoke);
    free(it->le_spoke_count);
    free(it->super_spokes);
    free(it->l0);
    free(it->l1);
    free(it->l2);
    free(it);
}
