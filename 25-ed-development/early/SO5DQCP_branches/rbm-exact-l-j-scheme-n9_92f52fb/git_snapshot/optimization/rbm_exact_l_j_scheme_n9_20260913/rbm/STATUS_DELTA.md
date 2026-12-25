PROJECT_STATE_VERSION: rbm-exact-l-n9-certified-v3

COMPLETED:
- Implemented sparse affine FuzzifiED N=9 driver with strict model, filling,
  sector, dimension and configuration-count gates.
- Implemented separate single-state coupling-grid residual-greedy RBM and four-target,
  six-state-snapshot multistate eigenvector continuation.
- Added strict v7 N=9 cache identity, SHA256, basis hash and dynamic
  Hamiltonian replay checks.
- Added affine-action, exact residual, reduced residual, Ritz, orthogonality,
  conditioning, holdout energy/fidelity/subspace and non-finite gates.
- Added repeated method timing, in-process peak RSS, GNU-time control and Slurm
  `sacct MaxRSS` handoff.
- Added machine-readable TOML/CSV/checksum artifacts, unit tests, N=5 physical
  smoke config, N=9 config and reviewed cluster-example control.
- Completed hardened cluster-example N=9 job 2189 and downloaded its
  checksum-verified machine-readable result, exact deployed source, and job
  receipts.

EVIDENCE:
- `test_rbm_core.jl`: 18/18 tests pass on Julia 1.10.12.
- `benchmark_n9.toml --dry-run=true`: schema and N=9 physical contract pass;
  the NFS cache is correctly reported absent on the local Windows host.
- N=5 physical smoke: `physics_pass=true`; affine mismatch
  `2.63e-16`; ground/EC worst query residuals `5.54e-10` and `2.91e-10`;
  maximum holdout energy error `2.84e-14`; minimum state/subspace fidelity
  `0.9999999999999991`; maximum certificate/direct absolute discrepancy
  `1.86e-9`.
- N=9 job 2189: `physics_pass=true`, ground rank 3 and four-target EC rank 18;
  worst query residuals `1.77e-9` and `3.34e-9`; maximum holdout energy error
  `6.04e-14`; minimum holdout principal-subspace fidelity
  `0.9999999999999967`; process peak RSS `10.385 GiB`.
- The two independent endpoint assemblies and four seeded affine actions agree
  to `6.05e-16`; the minimum fourth/fifth exact-state holdout gap is `0.546222`.
- Nine sparse ground-state solves took `35.180 s`.  Ground RBM training plus
  the median nine-point online scan took `10.961 s`, a shared-setup-excluded
  `3.2096x` speedup.  Including the common `288.969 s` sparse setup gives
  `1.0807x` for the first scan; online-only speedup is `1807.0x`.

NEW_CONCLUSIONS:
- The production N=9 cache can remove the tuned-point diagonalization, but it
  cannot by itself certify a coupling interval; residual-greedy off-point
  snapshots and full-ED holdouts remain necessary.
- One mutable union-pattern OpMat is sufficient for both FuzzifiED ARPACK and
  affine residual actions, avoiding full sparse reconstruction at every query.

CHANGED_ASSUMPTIONS:
- The N=9 target is explicitly the production m-scheme/discrete-symmetry block,
  not a dense matrix and not yet an exact L/J-coupled basis transformation.
- Holdouts are deterministic off-grid interior points, rather than random or
  query-grid points, so they cannot become greedy snapshots.

UNRESOLVED:
- A complete matching nine-point four-state sparse-ED scan was not run, so the
  EC path has an accuracy conclusion but no promoted multistate speedup claim.
- The run reused an existing validated tuned-point cache; cache generation is
  not included in its timings.
- GNU `/usr/bin/time` and Slurm accounting storage were unavailable on the
  allocated node.  Final peak memory uses Julia `Sys.maxrss()` and is
  consistent with live `sstat` observations.

NEXT_ACTION:
- Promote the rank-3 ground RBM only for the tested fixed-sector nearby-coupling
  scan; retain residual certification and periodic sparse-ED holdouts.
- Before promoting EC performance, run the full matching multistate baseline.

VALIDATION_RUN:
- Exact commands are recorded in `BENCHMARK_SPEC.md`; local Julia is
  `X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe`
  with `--compiled-modules=no` and the two-depot `JULIA_DEPOT_PATH`.

CONFIDENCE:
- 0.97 for the reported N=9 fixed-sector ground-state accuracy and measured
  timing; lower outside the tested coupling window and scope.

FILES_CHANGED:
- RBMCore.jl
- dqcp_rbm_ec_benchmark.jl
- benchmark_n9.toml
- benchmark_smoke_n5.toml
- test_rbm_core.jl
- clusterseu_n9.slurm.sh
- BENCHMARK_SPEC.md
- README.md
- STATUS_DELTA.md
- results/smoke_n5/* (local smoke evidence)
- results/n9_certified/* (cluster-example job 2188 scientific evidence)
- results/n9_cluster_receipts/* (deployment/job receipts)
- results/n9_certified_v3/* (promoted cluster-example job 2189 evidence)
- results/n9_cluster_receipts_v3/* (v3 deployment/job receipts)
