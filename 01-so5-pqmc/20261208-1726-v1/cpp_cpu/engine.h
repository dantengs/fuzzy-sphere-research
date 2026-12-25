#pragma once
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct {
    int n, channels, modes, quartets, avg;
    double coupling, generator_norm;
    const double *bands, *harm, *pair, *stress, *cw;
    const int *partner, *group, *quart;
    const void *pauli, *rotations;
} dq_tables;
/* Opt-in ABI. Legacy table layout and all old entrypoints remain unchanged.
   fields are [stage,N*N], with active stages in 0,1,2,3,2,1,0 order.
   FSS bands are [lmax+1,lmax+1,n]; FSS output width is 3*(lmax+1)+1. */
typedef struct {
    int propagator, stages, fss_lmax;
    double dt;
    const int *stage_channels;
    const double *fss_bands;
} dq_extended_config;
/* All native matrix inputs are row-major complex128. Plan arrays are borrowed
   for one call. Each pair writes three rows of 'width' doubles (2pt, late and
   early 1pt). Scalar channels occupy one column. A K-channel singlet occupies
   K*K columns in row-major order, with the K endpoint values in its first K. */
enum dq_opcode {
    OP_SPIN_FLIP_1BODY = 1, OP_DIAG_1BODY, OP_PAIR_SINGLET_BLOCK, OP_PAIR_STRESS,
    OP_SPIN_RAISING_PURE, OP_SPIN_RAISING_INSERTED, OP_SPIN_RAISING_CUSTOM_MATRIX,
    OP_PAIR_STRESS_GEVP /* ell=M+2 when avg_spatial=0; width=K*K, K=1+(N>=4).
                         left_matrix starts K*(avg_spatial?5:1) padded real tensors,
                         ordered by multiplet then ascending M; right_matrix=-1. */
};
typedef struct {
    int opcode, rank, ell, avg_spatial, valley_sign, spin_sign;
    int left_matrix, right_matrix, legacy_slot, component;
    double scale;
    int width;  /* number of packed columns declared by the caller for this channel */
} dq_channel_desc;
typedef struct {
    int count, width, lmax, nmatrices;
    const dq_channel_desc *channels;
    const double *bands;   /* [lmax+1,lmax+1,n], magnetic band and orbital */
    const void *matrices;  /* [nmatrices,2*n,2*n], indexed by left/right_matrix */
} dq_operator_plan;
/* A term indexes three interned matrices in actual time-ordered product
   order, including the adjoint of the public late operator. */
typedef struct {
    int late, mid, early;
    double real, imag;
} dq_triple_term;
typedef struct {
    int opcode, rank1, rankm, kind, s2, sm, s1, conjugate_sign;
    int first_term, nterms, component, width;
    double scale;
} dq_triple_channel_desc;
typedef struct {
    int count, width, nterms, nmatrices;
    const dq_triple_channel_desc *channels;
    const dq_triple_term *terms;
    const void *matrices;
} dq_triple_plan;
const char *dq_init(const char *path);
const char *dq_layer_extended(const dq_tables *,const dq_extended_config *,const double *,void *);
const char *dq_measure_fss(const dq_tables *,const dq_extended_config *,const void *,double *);
const char *dq_run_extended(const dq_tables *,const dq_operator_plan *,int,int,int,int,int,int,
    double,int,const int *,double *,const double *,const double *,double *,uint8_t *,double *,
    double *,double *,double *,double *,const dq_triple_plan *,int,const int *,double *,
    const dq_extended_config *,double *);
const char *dq_run_live_extended(const dq_tables *,const dq_operator_plan *,int,int,int,int,int,int,
    double,int,int,int,const int *,double *,uint64_t *,double *,int64_t *,double *,double *,
    double *,double *,const dq_triple_plan *,int,const int *,double *,const dq_extended_config *,double *);
const char *dq_run_live_extended_accum(const dq_tables *,const dq_operator_plan *,int,int,int,int,int,int,
    double,int,int,int,const int *,double *,uint64_t *,double *,int64_t *,double *,double *,double *,
    const dq_triple_plan *,int,const int *,double *,int64_t *,double *,int64_t *,double *,
    double *,int64_t *,double *,const dq_extended_config *,double *);
const char *dq_expm(int dim, const void *input, void *output);
const char *dq_band(const dq_tables *, const double *fields, const void *kernel, void *assembled,
                    void *traces);
const char *dq_transport(int n, int length, const void *layers, const void *trial, double *stats,
                         void *frame);
const char *dq_join(int n, const void *overlap, double scale, double left, double right);
const char *dq_target(const dq_tables *, int terms, int mala, const double *fields,
                      const void *layer, const void *left, const void *right,
                      const double *parameters, double *logs, double *drift);
const char *dq_radius(double a0, double a2, double *radius);
const char *dq_run(const dq_tables *, int length, int chains, int warmup, int sweeps, int mala,
                   int tune, double bw, int npairs, const int *pairs, double *fields,
                   const double *noise, const double *uniforms, double *steps, uint8_t *accepts,
                   double *history, double *weights, double *obs, double *corr, double *times);
const char *dq_run_live(const dq_tables *, int length, int chains, int warmup, int sweeps, int mala,
                        int tune, double bw, int measure_every, int measure_offset, int npairs,
                        const int *pairs, double *fields, uint64_t *rng_states, double *steps,
                        int64_t *accepts_out, double *weights, double *obs, double *corr,
                        double *times);
const char *dq_run_plan(const dq_tables *, const dq_operator_plan *, int length, int chains,
                        int warmup, int sweeps, int mala, int tune, double bw, int npairs,
                        const int *pairs, double *fields, const double *noise, const double *uniforms,
                        double *steps, uint8_t *accepts, double *history, double *weights,
                        double *obs, double *corr, double *times);
const char *dq_run_live_plan(const dq_tables *, const dq_operator_plan *, int length, int chains,
                             int warmup, int sweeps, int mala, int tune, double bw, int measure_every,
                             int measure_offset, int npairs, const int *pairs, double *fields,
                             uint64_t *rng_states, double *steps, int64_t *accepts_out,
                             double *weights, double *obs, double *corr, double *times);
/* greens contains eight contiguous [2*n,2*n] matrices u1,d1,u2,d2,hu,hd,gu,gd.
   Spin-raising SVD evaluators require gu=J hd^H J and gd=J hu^H J. */
const char *dq_measure_pair_plan(const dq_tables *, const dq_operator_plan *,
                                 const void *greens, double *out);
/* The optional pair plan selects the legacy layout when NULL. The last four
   arguments add time triples to the same measurement schedule and weights.
   Each output triple contains three rows [three, mid_1pt, outer_2pt]. */
const char *dq_run_plan_ope(const dq_tables *, const dq_operator_plan *, int length, int chains,
                            int warmup, int sweeps, int mala, int tune, double bw, int npairs,
                            const int *pairs, double *fields, const double *noise,
                            const double *uniforms, double *steps, uint8_t *accepts, double *history,
                            double *weights, double *obs, double *corr, double *times,
                            const dq_triple_plan *, int ntriples, const int *triples, double *three);
const char *dq_run_live_plan_ope(const dq_tables *, const dq_operator_plan *, int length, int chains,
                                 int warmup, int sweeps, int mala, int tune, double bw,
                                 int measure_every, int measure_offset, int npairs, const int *pairs,
                                 double *fields, uint64_t *rng_states, double *steps,
                                 int64_t *accepts, double *weights, double *obs, double *corr,
                                 double *times, const dq_triple_plan *, int ntriples,
                                 const int *triples, double *three);
/* greens contains 18 row-major complex matrices: u1,d1,um,dm,u2,d2,
   then hu,hd,gu,gd for (t1,tm), (tm,t2), (t1,t2), respectively. */
const char *dq_measure_triple_plan(const dq_tables *, const dq_triple_plan *,
                                   const void *greens, double *out);
/* Exact finite binary64 dot products, rounded once to canonical m * 2^e.
   Inputs are [samples,chains] and [samples,chains,stride]. Output weights
   are [chains], numerators and means [chains,stride]. Zero-weight samples
   do not contribute. A chain with zero total weight has NaN means. Pass NULL
   for both numerator arrays when only the means and weights are needed. */
const char *dq_reduce_weighted_xf(int samples, int chains, int stride, const double *weights,
                                  const double *values, double *w_m, int64_t *w_e, double *wy_m,
                                  int64_t *wy_e, double *means);
/* Same live schedule and midpoint/weight history as dq_run_live_plan_ope.
   Compact pair/triple outputs each have shape [chains,count,3,width]. The
   pair numerator arrays may both be NULL if the caller consumes only pair means. */
const char *dq_run_live_plan_ope_accum(
    const dq_tables *, const dq_operator_plan *, int length, int chains, int warmup, int sweeps,
    int mala, int tune, double bw, int measure_every, int measure_offset, int npairs,
    const int *pairs, double *fields, uint64_t *rng_states, double *steps, int64_t *accepts,
    double *weights, double *obs, double *times, const dq_triple_plan *, int ntriples,
    const int *triples, double *w_m, int64_t *w_e, double *pair_m, int64_t *pair_e,
    double *pair_means, double *triple_m, int64_t *triple_e, double *triple_means);
#ifdef __cplusplus
}
#endif
