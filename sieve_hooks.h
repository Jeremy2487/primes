#ifndef ZIPPER_WHEEL_SIEVE_HOOKS_H
#define ZIPPER_WHEEL_SIEVE_HOOKS_H

#include <stdint.h>

/* Zero-cost observer boundary for debugging, provenance auditing, and
   eager-vs-lazy wheel DAG isomorphism checks.
   In production builds (without -DSIEVE_ENABLE_HOOKS), every hook field,
   callback dispatch, and view struct compiles away to zero bytes and
   zero instructions. */

typedef struct {
    uint64_t cursor_pos;
    uint64_t period_extent;
    uint32_t current_root_ref;
    uint32_t zipper_depth;
} SieveHookView;

typedef struct {
    void *ctx;
    void (*on_discover_prime)(void *ctx, uint64_t prime, const SieveHookView *view);
    void (*on_wrap_repeat)(void *ctx, uint64_t prime, uint32_t old_root_ref,
                           uint32_t new_root_ref, const SieveHookView *view);
    void (*on_deferred_strike)(void *ctx, uint64_t prime, uint64_t strike_pos,
                               uint32_t was_open, uint64_t coalesced_gap_hint);
    void (*on_complete_wheel)(void *ctx, uint64_t prime, uint32_t wheel_root_ref,
                              uint64_t period_extent);
} SieveHooks;

#ifdef SIEVE_ENABLE_HOOKS

#define SIEVE_HOOK_FIELD SieveHooks hooks;

#define SIEVE_BIND_HOOKS(sieve_ptr, hooks_ptr) \
    do { \
        if ((hooks_ptr) != 0) { \
            (sieve_ptr)->hooks = *(hooks_ptr); \
        } else { \
            (sieve_ptr)->hooks = (SieveHooks){0}; \
        } \
    } while (0)

#define SIEVE_HOOK_DISCOVER(sieve_ptr, prime_val, view_expr) \
    do { \
        if ((sieve_ptr)->hooks.on_discover_prime) { \
            SieveHookView _v = (view_expr); \
            (sieve_ptr)->hooks.on_discover_prime((sieve_ptr)->hooks.ctx, (prime_val), &_v); \
        } \
    } while (0)

#define SIEVE_HOOK_WRAP(sieve_ptr, prime_val, old_ref, new_ref, view_expr) \
    do { \
        if ((sieve_ptr)->hooks.on_wrap_repeat) { \
            SieveHookView _v = (view_expr); \
            (sieve_ptr)->hooks.on_wrap_repeat((sieve_ptr)->hooks.ctx, (prime_val), \
                                              (old_ref), (new_ref), &_v); \
        } \
    } while (0)

#define SIEVE_HOOK_STRIKE(sieve_ptr, prime_val, pos_val, was_open_val, gap_val) \
    do { \
        if ((sieve_ptr)->hooks.on_deferred_strike) { \
            (sieve_ptr)->hooks.on_deferred_strike((sieve_ptr)->hooks.ctx, (prime_val), \
                                                  (pos_val), (was_open_val), (gap_val)); \
        } \
    } while (0)

#define SIEVE_HOOK_COMPLETE(sieve_ptr, prime_val, root_ref, period_val) \
    do { \
        if ((sieve_ptr)->hooks.on_complete_wheel) { \
            (sieve_ptr)->hooks.on_complete_wheel((sieve_ptr)->hooks.ctx, (prime_val), \
                                                 (root_ref), (period_val)); \
        } \
    } while (0)

#else /* !SIEVE_ENABLE_HOOKS */

#define SIEVE_HOOK_FIELD
#define SIEVE_BIND_HOOKS(sieve_ptr, hooks_ptr) ((void)(sieve_ptr), (void)(hooks_ptr))
#define SIEVE_HOOK_DISCOVER(sieve_ptr, prime_val, view_expr) ((void)0)
#define SIEVE_HOOK_WRAP(sieve_ptr, prime_val, old_ref, new_ref, view_expr) ((void)0)
#define SIEVE_HOOK_STRIKE(sieve_ptr, prime_val, pos_val, was_open_val, gap_val) ((void)0)
#define SIEVE_HOOK_COMPLETE(sieve_ptr, prime_val, root_ref, period_val) ((void)0)

#endif /* SIEVE_ENABLE_HOOKS */

#endif /* ZIPPER_WHEEL_SIEVE_HOOKS_H */
