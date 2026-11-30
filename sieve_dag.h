#ifndef SIEVE_DAG_H
#define SIEVE_DAG_H

#include "dag.h"

typedef uint32_t PromiseId;

#define PROMISE_NONE        ((PromiseId)0u)
#define DEFERRED_COPY0_TMPL ((NodeId)0xffffffffu)

typedef enum {
    MUL_WHEEL_PERIODIC = 0,
    MUL_SIEVE_SEALED   = 1,
    MUL_PRE_P_DAG      = 2
} MulMode;

typedef struct {
    NodeId branch_id;
    bool   in_right;
    u128   mid_offset;
} MulFrame;

typedef struct {
    NodeId   root;
    uint64_t root_base;
    MulFrame frames[96];
    size_t   depth;
    NodeId   leaf_id;
    uint64_t leaf_offset;
    uint64_t leaf_span;
} MulZipper;

typedef struct {
    uint64_t  prime;
    u128      next_hit;
    bool      is_template_prime;
    MulMode   mul_mode;
    MulZipper mz;
    PromiseId next_link;
} SievePromise;

/* Unified 2-way / B(n)-way compressed upper-DAG zipper frame */
typedef struct {
    NodeId    orig_branch;
    uint32_t  jump_idx;          /* 0 = 2-way binary, >0 = compressed B(n)-way JumpDesc */
    uint8_t   fanout;            /* 2 or jd->fanout <= 64 */
    uint8_t   cur_idx;           /* active child index in [0 .. fanout - 1] */
    bool      sieve_modified;
    bool      tmpl_modified;
    uint64_t  forced_mask;       /* bit q set iff child q has been entered by cursor */

    NodeId    bin_left;          /* used when jump_idx == 0 */
    NodeId    bin_right;         /* used when jump_idx == 0 */
    u128      start;
    u128      bin_mid;           /* used when jump_idx == 0 */
    u128      end;

    u128      tmpl_entry_phase;
    bool      tmpl_phase_valid;

    NodeId    done_sieve[DAG_MAX_FANOUT];
    NodeId    done_tmpl[DAG_MAX_FANOUT];
    PromiseId child_wait[DAG_MAX_FANOUT];
    uint64_t  wait_nonempty_mask;
    PromiseId rising_head;
} ZipFrame;

typedef struct {
    DagArena     *arena;
    uint64_t      limit_n;
    unsigned      jump_depth;

    /* Completed wheel templates (G_2, G_6, G_30, G_210, ...) */
    uint64_t      wheel_primes[32];
    u128          wheel_periods[32];
    NodeId        wheel_roots[32];
    size_t        wheel_count;

    /* Discovered primes for wheel progression & pre-p persistent DAGs */
    uint64_t     *disc_primes;
    size_t        disc_count;
    size_t        disc_cap;
    size_t        next_wheel_disc_idx;

    /* Active template stage */
    bool          building_template;
    uint64_t      active_wheel_prime;
    PromiseId     active_wheel_pid;
    NodeId        deferred_copy0_wheel;
    uint64_t      deferred_copy0_prime;

    /* Incremental persistent pre-p DAG root D_{<p} for p <= n^{1/3} */
    NodeId        pre_dag_root;
    size_t        pre_dag_disc_idx;

    /* Promise pool (1-indexed; 0 = PROMISE_NONE) */
    SievePromise *promises;
    size_t        promise_count;
    size_t        promise_cap;

    /* Local unified zipper stack (allocated in sc->frames) */
    ZipFrame     *frames;
    size_t        frame_cap;
    size_t        depth;

    /* Currently focused leaf */
    NodeId        leaf_sieve;
    NodeId        leaf_tmpl;
    u128          leaf_start;
    u128          leaf_end;
    bool          leaf_is_prime;
    PromiseId     leaf_done_promises;

    /* Step-by-1 integer cursor state */
    uint64_t      step_x;
    bool          started;
    bool          finished;
    bool          in_bootstrap_2_3;
} SieveCursor;

typedef void (*SievePrimeFn)(uint64_t prime, void *ctx);

typedef struct {
    uint64_t prime_count;
    uint64_t fnv1a_hash;
    NodeId   final_sieve_root;
    NodeId   wheel_roots[32];
    uint64_t wheel_primes[32];
    u128     wheel_periods[32];
    size_t   wheel_count;
} SieveResult;

DagStatus sieve_cursor_init(SieveCursor *sc, DagArena *arena, uint64_t limit_n);
void      sieve_cursor_free(SieveCursor *sc);

DagStatus sieve_cursor_step_one(
    SieveCursor *sc,
    uint64_t    *out_x,
    bool        *out_is_prime,
    bool        *out_done
);

DagStatus sieve_cursor_materialize_prefix(SieveCursor *sc, NodeId *out_prefix_root);

void sieve_cursor_audit_right_branches(
    const SieveCursor *sc,
    size_t            *out_unforced_right_frames,
    bool              *out_all_unforced_clean
);

DagStatus sieve_run(
    DagArena     *arena,
    uint64_t      limit_n,
    SievePrimeFn  on_prime,
    void         *cb_ctx,
    SieveResult  *out_result
);

#endif /* SIEVE_DAG_H */
