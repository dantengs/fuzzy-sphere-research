# Frozen design: N=6 ordinary O(5) multi-sector RBM pilot

Run ID: `o5_rbm_n6_20260912T082250Z_v3`

Status before execution: `cluster_ready_unsubmitted`.

## Scientific scope

This is the shortest production-path extension of the validated N=4 affine
pilot that can reconstruct the protected spectrum and the production
`identify_cft_data` tuning cost. It uses the unchanged six-flavour O(5)
Hamiltonian

`H(U1,h1) = H_density - U1 H_gradient + h1 H_field`

and all ten highest-weight sectors produced by `build_workspace`. Exact solves
use FuzzifiED `OpMat` affine components and exactly one `GetEigensystem` call
per exact solve with tolerance `1e-8` and the package's production `ncv` rule
`min(max(2*count,count+10),dimension)`. Its returned span is orthogonalized and
Rayleigh--Ritz-refined deterministically; deficient, non-finite,
non-orthogonal, or residual-failing spans hard-fail. Every sector targets 14
published states and solves two extra guard states.

The actual publication boundary is selected across all five snapshots: use the
target if its gap is clear; otherwise
close the multiplet upward within the two guards while retaining one state
above the boundary; if that is impossible, use the highest clear lower
boundary, never below six states. The actual per-sector count and rule are
written to `sector_manifest.csv`; insufficient downstream CFT data hard-fails.

| index | q1 | q2 | vector parity | Ry | N=6 dimension | target | solved |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 0 | 0 | +1 | 4450 | 14 | 16 |
| 2 | 0 | 0 | 0 | -1 | 4322 | 14 | 16 |
| 3 | 1 | 0 | 1 | +1 | 3221 | 14 | 16 |
| 4 | 1 | 0 | 1 | -1 | 3221 | 14 | 16 |
| 5 | 1 | 1 | 0 | +1 | 2676 | 14 | 16 |
| 6 | 1 | 1 | 0 | -1 | 2676 | 14 | 16 |
| 7 | 2 | 0 | 0 | +1 | 1658 | 14 | 16 |
| 8 | 2 | 0 | 0 | -1 | 1577 | 14 | 16 |
| 9 | 4 | 0 | 0 | +1 | 73 | 14 | 16 |
| 10 | 4 | 0 | 0 | -1 | 55 | 14 | 16 |

The dimensions were independently enumerated locally from the production
quantum-number and basis constructors without running an N=6 eigensolve.

## Parameter design

The compact rectangle is `U1 in [0.241,0.253]` and
`h1 in [-0.122,-0.110]`, centred on the production default `(0.247,-0.116)`.

Affine snapshot points (five):

1. `(0.241,-0.122)`
2. `(0.241,-0.110)`
3. `(0.253,-0.122)`
4. `(0.253,-0.110)`
5. `(0.247,-0.116)`

The 25-point matched timing set is the Cartesian product of

- `U1 = [0.242, 0.2445, 0.247, 0.2495, 0.252]`
- `h1 = [-0.121, -0.1185, -0.1155, -0.113, -0.111]`

It is shuffled with seed `260911675`, split into five blocks of five points,
and each block independently randomizes whether direct or RB is evaluated
first. Offline construction is performed once.

Twelve exact validation holdouts are listed verbatim in `design.json`. They are
pairwise distinct and disjoint from both snapshots and the timing set.

## Gates

Required gates are: affine-action mismatch at most `1e-12`; at least 10
off-snapshot holdouts; finite spectra and CFT outputs; ordered Ritz min-max
upper bounds with tolerance `5e-8`; Ritz full-space residual at most `1e-4`
both absolutely and relative to `max(abs(E),1)`; maximum state-energy, protected-dimension, and
tuning-cost differences at most `5e-4`; L2/C2 residuals at most `5e-5` with
matching labels; retained SVD condition at most `1e12` with aggregate rank
compression; and no exact gap below `1e-6` at each selected publication
boundary.

The protected-dimension gate requires all six reported quantities (`phi`,
`S`, `T2`, `J`, stress, and `T4`) to be finite in both direct and RB results;
missing values are a hard failure rather than being omitted from the maximum.

Principal subspace angles are compared by exact near-degenerate spectral
cluster and are required to be at most `1e-2` radians where the selected exact
cutoff is clear. Labels within a near-degenerate cluster are compared as a
multiset, not by fragile vector order. The isolated-ground-state slope check
is conditional on a gap above `1e-6` and compares RB analytic derivatives,
exact Hellmann-Feynman derivatives, and stable extrapolated five-point finite
differences using the mixed tolerance `relative <= 1e-7 or absolute <= 1e-9`.

Cutoff risk is not silently ignored. The deterministic boundary rule closes or
retreats from a snapshot multiplet; a small gap at that selected boundary on
any exact holdout, failed label, or missing full Appendix-B cost remains a hard
failure. Unpublished guard states are not included in `deduplicate_levels` or
`identify_cft_data`.

## Performance protocol

The run reports separately:

1. common workspace and affine-component construction;
2. one-time snapshot/SVD/projection cost;
3. matched 25-query direct and RB timings in five interleaved blocks;
4. exact holdout validation cost;
5. total audited job workflow time.

Direct and RB matched timing includes the same selected-state physical query and the
same L2/C2 labelling, deduplication, and `identify_cft_data` reconstruction.
RB-only validation is excluded from matched timing and reported separately.
The break-even count is `offline_time/(direct_time_per_query-rb_time_per_query)`
when the denominator is positive.

## Cluster envelope and isolation

One non-array Slurm job only:

- traceable job name: `o5_rbm_n6_ar2609_11675_v3`
- partition: `long`
- nodes/tasks: `1/1`
- CPUs: `32`
- memory: `48 GiB`
- wall limit: `01:00:00`
- excluded node: `example-node-384-4`

The largest block is only 4450 and each snapshot matrix has at most 80 columns;
48 GiB is deliberately conservative for the ten sparse affine/L2/C2 operator
sets, Krylov workspaces, and output. Existing N=6 48--64-state logs show
sub-second eigensolver phases after construction, so one hour leaves a large
margin for the 42 full parameter evaluations and validation.

Deployment and results are unique and do not reuse a production directory:

- deployment: `/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/o5_rbm_n6_20260912T082250Z_v3`
- results: `/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/results/o5_rbm_n6_20260912T082250Z_v3`

Because the remote project contains the locked Julia environment but not this
O(5) driver, the deployment includes a read-only snapshot of
`o5_vector_scan.jl` with SHA-256
`16750f5b91f8ec99a4eabb1e5976a20d427d8b43618c47305c62bfd48218e380`.
The worker loads exactly that isolated snapshot; it does not write the remote
project or depot.

The runtime is fixed to `/cluster/releases/current/software/julia/1.11.7/bin/julia`;
the project and depot are the paths specified in `design.json`. No package
installation, environment mutation, array job, existing-directory reuse, or
production overwrite is permitted.

Live read-only checks through `ResearchCluster` verified that the login host is
reachable, the fixed Julia 1.11.7 runtime and module route work, FuzzifiED 1.3.0
loads from the specified project/depot, `sbatch` and `squeue` exist, the queue is
empty, and candidate nodes are idle. `test-only` remains a mandatory fail-closed
gate before `real`; it rechecks exact project/source hashes and scheduler/runtime
state immediately before submission.
