#ifndef DQCP_CUDA_ENGINE_H
#define DQCP_CUDA_ENGINE_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

/* Host buffers. Complex numbers are pairs of IEEE doubles. Each matrix is
 * column-major, outer dimensions (time, term, chain) are C-contiguous.
 * Physics tables (including rotations) retain the original NumPy C order.
 * NULL means success. An error string lives until the next call on this thread.
 * Do not consume any outputs of an unsuccessful call. */
typedef struct {
    int n, channels, modes, quartets, avg;
    double coupling, generator_norm;
    const double *bands, *harm, *pair, *stress, *cw;
    const int *partner, *group, *quart;
    const void *pauli, *rotations;
} dq_cuda_tables;

/* Descriptor and plan layout match the C++17 CPU ABI. Plan matrices are
 * HOST row-major complex128, including both custom insertions and the padded
 * real stress coefficient tensors. Live Green matrices remain column-major. */
enum dq_cuda_opcode {
    OP_SPIN_FLIP_1BODY = 1, OP_DIAG_1BODY, OP_PAIR_SINGLET_BLOCK, OP_PAIR_STRESS,
    OP_SPIN_RAISING_PURE, OP_SPIN_RAISING_INSERTED, OP_SPIN_RAISING_CUSTOM_MATRIX,
    OP_PAIR_STRESS_GEVP
};
typedef struct {
    int opcode, rank, ell, avg_spatial, valley_sign, spin_sign;
    int left_matrix, right_matrix, legacy_slot, component;
    double scale;
    int width;
} dq_cuda_channel_desc;
typedef struct {
    int count, width, lmax, nmatrices;
    const dq_cuda_channel_desc *channels;
    const double *bands;       /* [lmax+1,lmax+1,n] */
    const void *matrices;      /* [nmatrices,2*n,2*n] */
} dq_cuda_operator_plan;

typedef struct {
    int slices, chains, warmup, sweeps, mala, tune, every, offset, npairs, higher_order;
    const int *pairs; /* sorted unique [npairs,2] */
    double bridge_weight, log_weight_shift;
    uint64_t seed, chain_offset;
} dq_cuda_config;

typedef struct {
    double *fields;               /* replay in/out [L,C,n_fields] */
    const double *noise, *uniforms; /* replay [W+S,L,C,n_fields], [W+S,L,C] */
    double *steps;                /* in/out [C] */
    uint8_t *decisions;           /* optional [W+S,L,C] */
    double *step_history;         /* optional [W+S,C], after adaptation */
    double *weights, *obs, *angular; /* [S,C], [S,C,8], optional [S,C,2] */
    double *raw_pairs;            /* optional [records,C,npairs,3,20] */
    double *lag_sums, *time_sums; /* [C,nlags,60], [C,ntimes,20] */
    double *weight_mantissa;
    int64_t *weight_exponent;
    double *accepts;              /* counts over retained sweeps [C] */
    double *diagnostics;          /* update ms, corr ms, max cross, max idem, allocated bytes */
    double *higher_raw_pairs;     /* optional [records,C,npairs,7] when higher_order != 0 */
    double *higher_lag_sums;      /* optional [C,nlags,7] when higher_order != 0 */
} dq_cuda_io;

/* Common fields have the same sampling and ownership conventions as dq_cuda_io.
 * With a plan of width W the common raw_pairs, lag_sums and time_sums have
 * shapes [records,C,npairs,3,W], [C,nlags,3,W], [C,ntimes,W] respectively.
 * higher_* must be NULL. pair_sums is optional [C,npairs,3,W]. All reduced
 * numerators share the binary exponent of their chain's total weight. */
typedef struct {
    dq_cuda_io common;
    double *pair_sums;
} dq_cuda_plan_io;

/* Same descriptor layout and host row-major complex128 matrices as cpp_cpu.
 * A term's late matrix already includes the public operator's adjoint. */
typedef struct {
    int late, mid, early;
    double real, imag;
} dq_cuda_triple_term;
typedef struct {
    int opcode, rank1, rankm, kind, s2, sm, s1, conjugate_sign;
    int first_term, nterms, component, width;
    double scale;
} dq_cuda_triple_channel_desc;
typedef struct {
    int count, width, nterms, nmatrices;
    const dq_cuda_triple_channel_desc *channels;
    const dq_cuda_triple_term *terms;
    const void *matrices;
} dq_cuda_triple_plan;
typedef struct {
    dq_cuda_plan_io pair;
    double *raw_triples;  /* optional [records,C,ntriples,3,width] */
    double *triple_sums;  /* [C,ntriples,3,width], same per-chain exponent as pair_sums */
} dq_cuda_ope_io;

typedef struct {
    char name[256];
    int device, major, minor, sms;
    size_t free_bytes, total_bytes;
} dq_cuda_info;

const char *dq_cuda_device_info(int device, dq_cuda_info *out);
const char *dq_cuda_expm(int dim, int batch, const void *in, void *out);
const char *dq_cuda_band(const dq_cuda_tables *, int batch, const double *fields,
                         const void *kernel, void *assembled, void *traces);
const char *dq_cuda_svdvals(int n, int batch, const void *overlaps, double *sigma);
/* Strict lower bound for each supplied binary64 matrix. A nonzero mask
 * requires the full spectrum policy. This diagnostic does not run the SVD. */
const char *dq_cuda_neumann(int n, int batch, const void *overlaps, const double *threshold,
                            double *lower, int *needs_svd);
/* Last successful chunk on this host thread. Optional instrumented build.
 * Counts: certified without SVD, fallback SVD, unconditional SVD,
 * exact cache hit, perturbed overlap reusing the spectral certificate. */
const char *dq_cuda_certificate_counts(uint64_t counts[5], int *enabled);
const char *dq_cuda_radius(int batch, const double *a0, const double *a2, double *out);
const char *dq_cuda_nextafter_up(int count, const double *x, double *out);
const char *dq_cuda_ldexp(int count, const double *x, const int64_t *exponents, double *out);
const char *dq_cuda_transport(int n, int length, int batch, const void *layers,
                              const void *trial, double *stats, void *frame);
/* Complete QR of a batch of 2n by n matrices, with positive real R pivots. */
const char *dq_cuda_qr(int n, int batch, const void *input, void *full, void *upper);
const char *dq_cuda_join(int n, int batch, const void *overlap, const double *scale,
                         const double *left_radius, const double *right_radius);
const char *dq_cuda_target(const dq_cuda_tables *, int terms, int batch, int mala,
                           const double *fields, const void *layer, const void *left,
                           const void *right, const double *params, double *logs, double *drift);
/* params [terms,3,batch] = prefactor, left radius, right radius.
 * stats [length,batch,8] = radius, logvol, pnorm, snorm, gain, linear, quadratic, increment. */
const char *dq_cuda_capacity(const dq_cuda_tables *, const dq_cuda_config *, int replay, int *capacity);
const char *dq_cuda_run_replay(const dq_cuda_tables *, const dq_cuda_config *, dq_cuda_io *);
const char *dq_cuda_run_production(const dq_cuda_tables *, const dq_cuda_config *, dq_cuda_io *);
/* C-contiguous host greens [8,batch,2*n,2*n], in u1,d1,u2,d2,hu,hd,gu,gd
 * order. out [batch,3,width] contains two-point, late and early one-point. */
const char *dq_cuda_measure_pair_plan(const dq_cuda_tables *, const dq_cuda_operator_plan *,
                                      int batch, const void *greens_row_major, double *out);
/* per_pair selects pair_sums storage. device_workers is 1 unless multiple
 * concurrent workers share this physical device and its free-memory budget. */
const char *dq_cuda_capacity_plan(const dq_cuda_tables *, const dq_cuda_operator_plan *,
                                  const dq_cuda_config *, int replay, int per_pair,
                                  int device_workers, int *capacity);
const char *dq_cuda_run_replay_plan(const dq_cuda_tables *, const dq_cuda_operator_plan *,
                                    const dq_cuda_config *, dq_cuda_plan_io *);
const char *dq_cuda_run_production_plan(const dq_cuda_tables *, const dq_cuda_operator_plan *,
                                        const dq_cuda_config *, dq_cuda_plan_io *);
/* Host greens [18,batch,2N,2N]: u1,d1,um,dm,u2,d2, then hu,hd,gu,gd
 * for (1,m), (m,2), (1,2). Rows of out[batch,3,width]: three, mid, outer. */
const char *dq_cuda_measure_triple_plan(const dq_cuda_tables *, const dq_cuda_triple_plan *,
                                        int batch, const void *greens_row_major, double *out);
/* triples is a strictly lexicographically sorted [ntriples,3] integer table.
 * Pair IO shapes depend only on cfg.pairs, including its distinct endpoint count. */
const char *dq_cuda_capacity_plan_ope(const dq_cuda_tables *, const dq_cuda_operator_plan *,
    const dq_cuda_triple_plan *, const dq_cuda_config *, int ntriples, const int *triples,
    int replay, int store_raw_ope, int device_workers, int *capacity);
const char *dq_cuda_run_replay_plan_ope(const dq_cuda_tables *, const dq_cuda_operator_plan *,
    const dq_cuda_triple_plan *, const dq_cuda_config *, int ntriples, const int *triples, dq_cuda_ope_io *);
const char *dq_cuda_run_production_plan_ope(const dq_cuda_tables *, const dq_cuda_operator_plan *,
    const dq_cuda_triple_plan *, const dq_cuda_config *, int ntriples, const int *triples, dq_cuda_ope_io *);
#ifdef __cplusplus
}
#endif
#endif
