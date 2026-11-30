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

typedef struct {
    NodeId    orig_branch;
    NodeId    orig_left;
    NodeId    orig_right;
    u128      start;
    u128      mid;
    u128      end;
    bool      in_right;
    bool      right_forced;
    NodeId    done_left_sieve;
    NodeId    done_left_tmpl;
    u128      tmpl_entry_phase;
    bool      tmpl_phase_valid;
    PromiseId waiting_head;
    PromiseId rising_head;
} ZipFrame;

typedef struct {
    DagArena     *arena;
    uint64_t      limit_n;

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

    /* Local binary zipper stack */
    ZipFrame      frames[128];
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

/* Step-by-1 cursor API (Test 2) */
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

/* Full-speed single-walk DAG prime sieve up to `limit_n` */
DagStatus sieve_run(
    DagArena     *arena,
    uint64_t      limit_n,
    SievePrimeFn  on_prime,
    void         *cb_ctx,
    SieveResult  *out_result
);

#endif /* SIEVE_DAG_H */
