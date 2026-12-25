# Certified N=9 RBM / eigenvector-continuation benchmark

## Decision question

Can a small, full-space-residual-certified subspace replace repeated sparse
exact diagonalization across a short coupling scan of the production
four-flavour, half-filled SO(5) DQCP vacuum block at N=9?

The benchmark answers this narrow question for low Ritz values and vectors. It
does not certify K-dagger-K, OPE data, other symmetry sectors, the continuum
DQCP, or a transformation from the production m-scheme basis to an exact
L/J-coupled basis.

## Immutable physics contract

- Model ID: `so5_dqcp_sp4_half_filled`.
- Orbitals: N=9; flavours: 4; particles: `Ne=2N=18`.
- Hamiltonian: `H(V0)=H_density+V0*H_pair`, with the density and triangular
  Sp(2) pairing definitions imported from the authoritative
  `dqcp_k_projection.jl`.
- Sector: `q00_P+_W+++_Ry+`, FuzzifiED off-diagonal labels
  `[1,1,1,1,1]`.
- Required production identities: 29,549,824 diagonal configurations and a
  942,277-dimensional symmetry-reduced basis.
- Tuned/cache point: `V0=-0.9150`.
- Floating-point type: `Float64`; FuzzifiED 1.3.0 is pinned by the production
  project.

The program stops on a model, particle-number, sector, dimension, cache,
normalization, non-finite, or exact-eigensolver mismatch. These are physics
gates rather than diagnostics.

## Sparse affine implementation

No N=9 dense full-space matrix is constructed. FuzzifiED first constructs the
two sparse, lower-triangle `OpMat` components. Their CSC patterns are merged
once into one union pattern with coefficient arrays `(a0,a1)`. Changing the
coupling mutates only

```text
elval[i] = a0[i] + V0*a1[i].
```

The same sparse object is used by FuzzifiED ARPACK and by full-space actions.
This removes repeated operator reconstruction from the dense coupling scan.
The small projected Ritz matrices are the only dense Hamiltonians.

This internal use of the public `OpMat{Float64}` constructor and documented
fields is tied to the project-pinned FuzzifiED 1.3.0. Package version and source
hashes are recorded in `summary.toml`.

## Deterministic grids

The nine reported and greedy candidate points are

```text
[-0.9250, -0.9225, -0.9200, -0.9175, -0.9150,
 -0.9125, -0.9100, -0.9075, -0.9050].
```

The independent full-ED holdouts are `[-0.91875,-0.91125]`. They lie inside
the interval but are absent from both the candidate and reported query grids,
so residual-greedy training cannot select them. There is no random holdout
selection. The only random values are two affine-equivalence probes, fixed by
seed `20260913`.

## Two deliberately separate methods

### Single-state coupling-grid RBM

The first method targets only the lowest state. It begins at the tuned cache
point, evaluates the certified normalized residual at every candidate point,
and adds a full-ED snapshot at the deterministic worst point. It stops at
`1e-8` or five snapshot blocks. Its online result is compared point-by-point
with an optional nine-point sparse full-ED ground-state scan. That scan is on by
default in `benchmark_n9.toml` because a speedup claim without the matching
N=9 baseline is not accepted.

### Multistate eigenvector continuation

The second method targets the four lowest ordered Ritz states. Each snapshot
contains six exact states, leaving a two-state buffer against edge mixing. The
greedy metric is the largest normalized residual among the four targets. It
stops at `1e-8` or four snapshot blocks. Nearly dependent directions are
dropped by twice-reorthogonalized modified Gram--Schmidt at relative innovation
`1e-10`; the resulting orthonormal subspace avoids an ill-conditioned
generalized eigenproblem.

The two methods have separate ranks, snapshot histories, offline times, online
times, and certification decisions. Sharing the initial cache does not merge
their reduced spaces.

## Cache route

The optional N=9 initial snapshot is the validated production v7 cache

```text
/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/
clusterseu_prod_20260905_dqcp_full_spectrum_kk_v7/nm9/shards/
n9_pair_01_02/cache/P1_Z11_X1_Ry1_states.jls
```

with file SHA256
`a736523c09ddc13832febc37902cc8c52343369b43fca2b7603cd74711573969`
and basis-contract SHA256
`a3092b8f6362591a0e6a9cd36b6f3522afa664a4ad9e25c9504db37a3ae18283`.
The payload must declare schema 1, `zero_generalized`, N=9, Nf=4, Ne=18,
`u0=1`, `v0=-0.915`, sector labels `[1,1,1,1,1]`, dimension 942,277 and
72 states. The benchmark then replays the six used states through its own
affine Hamiltonian and checks energy, residual, norm, and orthogonality. A
filename alone is never trusted. The production N=9 configuration fails if
this cache is absent; `--skip-cache=true` is an explicit recomputation route.

## Exact-baseline and certification gates

The following gates all must pass for `physics_pass=true`:

1. Independently assembled FuzzifiED sparse matrices at both scan endpoints,
   `V0=-0.925` and `-0.905`, agree with the union affine action on two seeded
   vectors per endpoint to `1e-12` relative.  Two distinct couplings prevent a
   component error in `H0` from cancelling an error in `H1` at one point.
2. Every exact state used for snapshots or holdouts has normalized Hamiltonian
   residual at most `1e-8`; the requested ARPACK tolerance is `1e-10`.
3. Every reported RBM/EC query state has a cancellation-safe, full-space
   residual certificate at most `1e-8`.
4. Reduced-basis orthogonality error is at most `1e-10`, and the eigenvalue
   ratio of `Q'Q` is at most `1.0000001`.
5. At both off-snapshot holdouts, all ordered Ritz values satisfy the min-max
   upper-bound test (with `1e-9` roundoff slack), energy errors are at most
   `1e-7`, and certified versus direct full-space absolute residuals differ by
   at most `1e-8`.
6. Ground-state fidelity and the smallest squared principal overlap of the
   four-state EC/exact subspaces are at least `1-1e-8`. Subspace overlap, not
   fragile vector-by-vector matching, is used for the multistate method.  The
   fifth exact holdout state is also solved, and the fourth/fifth boundary gap
   must be finite and at least `1e-6` before four-state interpretation is
   accepted.
7. If the sparse full-ED coupling scan is enabled, its pointwise energy/residual/Ritz
   comparison must also pass.
8. Every reported scientific scalar is finite.

The residual Gram blocks are formed from orthogonal complements
`Rk=(I-QQ')HkQ`, not by subtracting `Q'HkHlQ-(Q'HkQ)(Q'HlQ)`. This avoids a
square-root-epsilon cancellation floor. A direct full-space residual remains
an independent holdout cross-check.

If an RB/EC gate fails, scientifically useful values are written first and the
program exits nonzero with `NOT_CERTIFIED`. Performance never overrides a
failed physics gate.

## Timing and memory

- Sparse basis/operator setup is timed once and reported separately.
- Every full-ED snapshot block, every sparse coupling-scan query solve, and both
  multistate holdout solves have individual wall-clock samples in `timing.csv`.
  The nine distinct sparse full-ED solves constitute repeated samples of the exact
  method after shared setup; no Julia compilation time is assigned to only one
  method.
- Each reduced online nine-point scan is warmed once, then measured 20 times;
  minimum, median, maximum, and all samples are retained.
- Offline training includes cache/full-ED acquisition, orthogonalization,
  full-space actions, and projected construction. Cache time is zero only
  because it is a pre-existing scientific input, and the cache validation
  action is still mandatory.
- `Sys.maxrss()` is sampled in-process. The Slurm wrapper records GNU
  `/usr/bin/time -v` when that binary exists on the allocated node; otherwise
  it writes an explicit fallback receipt. After completion its printed `sacct`
  command obtains the scheduler's `MaxRSS`, which is authoritative for resource
  sizing on nodes without GNU time.
- `performance_pass` requires the nine-point exact scan to exist and the ratio
  `exact_scan/(ground_training+median_ground_online_scan)` to be at least 2.

## Artifact schema

`summary.toml` is the machine-readable decision record. CSV artifacts contain
ground and EC scans, optional sparse exact ground scan, the pointwise comparison,
off-snapshot validation, snapshot provenance/rank decisions, greedy history,
and per-solve timing. `SHA256SUMS` binds every output artifact. The exact field
descriptions are also embedded in `summary.toml` under `artifact_schema`.

## Local validation commands

`julia` is not on this Windows host's PATH. From the repository root, use:

```powershell
$env:JULIA_DEPOT_PATH='X:\research\SO5 DQCP fuzzy sphere\.julia-depot-write;X:\research\fuzzy sphere技术学习\.julia-depot'
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\test_rbm_core.jl'
```

For the small physical end-to-end smoke test:

```powershell
$env:JULIA_DEPOT_PATH='X:\research\SO5 DQCP fuzzy sphere\.julia-depot-write;X:\research\fuzzy sphere技术学习\.julia-depot'
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=2 `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\dqcp_rbm_ec_benchmark.jl' `
  --config='optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\benchmark_smoke_n5.toml' `
  --skip-cache=true
```

For source/config preflight without constructing N=9 objects:

```powershell
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=2 `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\dqcp_rbm_ec_benchmark.jl' `
  --config='optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\benchmark_n9.toml' `
  --dry-run=true
```

## Reviewed cluster-example control and completed runs

The control file is `clusterseu_n9.slurm.sh`. It uses the confirmed Julia 1.10.12 path, one node,
8 physical cores, 64 GiB, four hours, the exact cache, a create-only output
directory, source/cache hashes, `/usr/bin/time -v`, result checksum validation,
and a final `sacct` command. Example operator action:

```bash
export DQCP_RBM_DIR=/absolute/path/to/deployed/rbm
export DQCP_PROJECT=/absolute/path/to/pinned/dqcp/project
export DQCP_KPROJ_SOURCE="${DQCP_PROJECT}/dqcp_k_projection/dqcp_k_projection.jl"
export DQCP_RBM_OUTDIR=/nfs/work/researcher/.../dqcp_n9_rbm_ec_20260913
export JULIA_DEPOT_PATH=/absolute/readable/depot
sbatch "${DQCP_RBM_DIR}/clusterseu_n9.slurm.sh"
```

The 64 GiB/four-hour request is a conservative pilot allocation consistent
with existing N=9 controls, not a measured production requirement. Retain each
run's `/usr/bin/time` and `sacct` receipts before changing resources.

Job 2187 documented an infrastructure-only pre-Julia failure because the
allocated node lacked `/usr/bin/time`.  The portable fallback was added and
job 2188 then completed with all physics gates and result checksums passing.
That node also had Slurm accounting storage disabled, so the retained external
receipt records the limitation and the final 9.053 GiB peak comes from Julia
`Sys.maxrss()` (consistent with live `sstat`).  Full numerical results and the
careful timing interpretation are in `results/n9_certified` and the parent
`N9_ASSESSMENT.md`.

After review hardening, job 2189 ran the current v3 driver from the independent
deployment directory `dqcp_rbm_ec_n9_20260914_v3`.  It used 8 cores, 64 GiB,
and a four-hour limit, completed in about nine minutes, and passed every gate
and output checksum.  Unlike v2, it independently assembled both scan
endpoints with two probes each and solved a fifth exact holdout state to expose
the fourth/fifth boundary gap.  Its promoted results are in
`results/n9_certified_v3`; exact deployed sources and receipts are in
`results/n9_cluster_receipts_v3`.

## Direct FourTower exact-L integration

`FourTowerRBMAdapter.jl` supplies the same affine component-action contract to
`RBMCore` from three storage modes: N=6 `FourOperator`, N=8
`PackedFourOperator`, grouped `BlockLazyOperator`, and the production-matching
N=9 compact C+, W+++ `CompactOperator`.  The old edge-wise `LazyFourOperator`
is diagnostic-only.  `build_operator_backend` also accepts a separately built
pair of compact Hden/Hpair actions.  None of the N=9 constructors is invoked
by the N=6/N=8 runner.

`exact_l_n9_minimal_ec.jl` is the compact-sector N=9 control.  It targets the
14,238-dimensional C+, W+++ orbit space matching the discrete sector of
cluster-example job 2189, retains the requested four-state multistate scope without
a three-state truncation, and fixes snapshots
`[-0.920,-0.9175,-0.9125,-0.910]` with the
independent query `[-0.915]`.  Each point starts with 80 Lanczos steps and falls back to 120 if
any of the four normalized residuals exceeds `1e-8`.  It refuses to certify
unless four independent compact-sector tuned energies are supplied with
`--known-energies=E1,E2,E3,E4`.  No cluster submission is performed here.  The
exact executed local command was:

```powershell
$env:JULIA_DEPOT_PATH='X:\research\SO5 DQCP fuzzy sphere\.julia-depot-write;X:\research\fuzzy sphere技术学习\.julia-depot'
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=1 `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\exact_l_n9_minimal_ec.jl' `
  --known-energies=12.48294773182338,14.903393854580436,17.220290692214462,18.754347198546654 `
  --outdir='optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\results\exact_l_n9_compact_rbm_ec'
```

The query requests a fifth exact state from the same 80/120-step Lanczos basis
and requires `E5-E4 > 1e-6`; the RBM/EC targets remain the lowest four.  The
summary fixes `FourTowerCD8.jl` and `CD8_STATUS.md` paths/SHA256 values, the
120-step reference-generation call, and all four input energies.

The companion
`results/exact_l_n9_compact_rbm_ec/independent_reference_check.toml` performs
a second, implementation-independent five-state check against
`optimization/blind_vst_20260909/preunblind_full_spectrum_n6_n10_v2/level_inventory.csv`.
It records the inventory SHA256, exact selected level keys and one-based source
lines, all five paired energies, and a maximum discrepancy of `4.48e-13` under
the unchanged `1e-9` energy gate.  Each exact-L result directory has a
`MANIFEST.toml` and verified `SHA256SUMS` companion that bind numerical outputs
and the corresponding runner, adapters, RBM core, and backend inputs.

The first two-snapshot run remains as a `NOT_CERTIFIED` negative control with
worst direct residual `7.999e-7`.  The four-snapshot run passed every gate with
worst direct residual `5.43e-13`; the final dual run adds a rank-4 ground RBM
and closes the fifth-state boundary at `0.197244391`.  Full timing, process CPU,
peak RSS, cumulative cost, and same-sector job-2189 comparison are in
`EXACT_L_RBM_EC_RESULTS.md`.

The exact-L regression fixes three four-state snapshots at `V0 = -0.925,
-0.915, -0.905` and two independent queries at `-0.920, -0.910`.  It checks
component/affine action equivalence, the published tuned spectrum, independent
exact normalized residuals, EC direct residuals, certificate agreement, Ritz
upper bounds, basis/query orthogonality, overlap conditioning, nondegenerate
state overlaps, and four-state plus third/fourth degenerate-subspace fidelity.
The normalized-residual gate is `1e-8`; the measured maxima are below `1.8e-9`.

Exact local commands from the repository root are:

```powershell
$env:JULIA_DEPOT_PATH='X:\research\SO5 DQCP fuzzy sphere\.julia-depot-write;X:\research\fuzzy sphere技术学习\.julia-depot'
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\test_four_tower_adapter.jl'

& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=1 `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\exact_l_rbm_ec_regression.jl' `
  --n=6 --krylov-dim=160 --online-repeats=7 --blas-threads=1 `
  --outdir='optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\results\exact_l_n6'

& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=1 `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\exact_l_rbm_ec_regression.jl' `
  --n=8 --krylov-dim=160 --online-repeats=7 --blas-threads=1 `
  --outdir='optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\results\exact_l_n8'
```

The reviewed one-core cluster-example control is
`clusterseu_exact_l_n8.slurm.sh`.  It hashes both adapter/core sources and the
unmodified FourTower backend, enforces a create-only result directory, retains
GNU-time output when available, and prints the exact `sacct` query.  It is a
control artifact only and was not submitted.

## Julia-8 outer eigensolve mode

The N=9 runner now accepts `--solve-mode=serial|threads`, with serial retained
as the default.  `threads` queues the four fixed snapshot eigensolves and the
independent five-state query as five Julia tasks after one shared backend build.
All tasks are launched before results are fetched in their fixed job-index
order.  This is the only new concurrency: Lanczos, BlockLazy matrix-vector
actions, snapshot-basis assembly, reduced projections, validation, and artifact
writes have no internal threading in this pass.

The exact local equivalence command is:

```powershell
$env:JULIA_DEPOT_PATH='X:\research\SO5 DQCP fuzzy sphere\.julia-depot-write;X:\research\fuzzy sphere技术学习\.julia-depot'
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=8 `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\test_exact_l_outer_threads.jl'
```

The N=6 matrix-free Lanczos harness passed 34/34 checks.  It observed five
distinct Julia task-start threads, bitwise-identical serial/threaded energies,
maximum residual `2.75e-11`, and minimum paired subspace fidelity
`0.9999999999999956`.  Tiny-N phase timings are not used as an N=9 speed claim.

The isolated production control is
`clusterseu_exact_l_n9_threads8.slurm.sh`, using remote namespace
`dqcp_exactl_rbm_ec_n9_20260914_threads8_v1`.  It enforces Julia/BLAS/OMP
`8/1/1`, `--solve-mode=threads`, exactly five solve tasks, observed outer task
concurrency, disabled inner BlockLazy threading, unchanged physics gates, and
a create-only result directory.  It passed the remote `bash -n`, source-hash,
and Julia runtime preflights and was submitted exactly once as Slurm job 2269.
The immediate state was `PENDING (Priority)` and no continuous monitoring was
performed.
