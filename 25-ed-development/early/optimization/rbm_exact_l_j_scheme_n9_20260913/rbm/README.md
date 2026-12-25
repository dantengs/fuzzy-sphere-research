# N=9 certified RBM / EC pilot

The executable is `dqcp_rbm_ec_benchmark.jl`; the complete physical and
numerical contract is in `BENCHMARK_SPEC.md`.

- `benchmark_n9.toml`: fixed production N=9 grid/cache/gates.
- `benchmark_smoke_n5.toml`: cheap physical end-to-end validation.
- `RBMCore.jl` and `test_rbm_core.jl`: package-independent reduced-basis core
  and deterministic unit tests.
- `clusterseu_n9.slurm.sh`: reviewed control used by completed v3 job 2189.
- `results/smoke_n5`: local N=5 evidence only, never an N=9 result.
- `results/n9_certified_v3`: promoted checksum-verified N=9 job 2189 result.
- `results/n9_cluster_receipts_v3`: v3 control hashes, exact deployed sources,
  stdout/stderr, and external timing fallback receipt for job 2189.
- `results/n9_certified` and `results/n9_cluster_receipts`: retained historical
  v2 job-2188 evidence.
- `FourTowerRBMAdapter.jl`: direct matrix-free bridge from FourTower exact-L
  `Hden`/`Hpair` actions into `RBMCore`, including the N=9 lazy interface.
- `FourTowerCompactRBMAdapter.jl`: separately loaded C/D8 compact bridge, so
  N=6/N=8 runs do not pay for a second backend module at startup.
- `exact_l_rbm_ec_regression.jl`: deterministic N=6/N=8 snapshots and
  independent-query regression runner.
- `test_four_tower_adapter.jl`: fail-fast lazy-interface/action unit tests.
- `exact_l_n9_minimal_ec.jl`: four-state compact C+, W+++ N=9 runner with
  per-coupling 80-to-120-step residual fallback and an independent-spectrum
  input gate.
- `clusterseu_exact_l_n8.slurm.sh`: reviewed, unsubmitted one-core N=8 control.
- `test_exact_l_outer_threads.jl`: cheap N=6 matrix-free Lanczos equivalence
  test for the serial and outer-threaded five-solve paths.
- `clusterseu_exact_l_n9_threads8.slurm.sh`: isolated Julia-8 outer-solve
  control completed as job 2269; BLAS/OMP remain one thread and job-2257 paths
  are not reused.
- `clusterseu_exact_l_n9_scaling.slurm.sh`: matched c1/c2/c4/c5 CPU and bounded
  concurrency control used by jobs 2277--2288.
- `analyze_n9_scaling.py`: receipt-authenticated three-replicate scaling
  analysis; it verifies source/result hashes, commit/job/node/ReqTRES identity,
  PASS stdout, empty stderr, and matched workload CPU/wall intervals.
- `results/n9_scaling_20260914_v1`: twelve raw result/receipt bundles plus the
  generated scaling CSV and Markdown report.
- `THREADS8_PREFLIGHT.md`: implementation boundary, local 34/34 evidence,
  resource contract, and post-review submission command.
- `EXACT_L_RBM_EC_RESULTS.md` and `results/exact_l_n{6,8}`: direct exact-L
  accuracy, timing, memory, and comparison evidence.
- `results/exact_l_n9_minimal_ec`: retained endpoint-only negative control.
- `results/exact_l_n9_compact_ec`: certified rank-16 compact C+, W+++ N=9
  four-state result and checksum manifest.
- `results/exact_l_n9_compact_rbm_ec`: final certified dual-model result with
  rank-4 ground RBM, rank-16 EC, an exact fifth-state boundary gate, and an
  independent five-level FuzzifiED inventory cross-check.

All five direct exact-L result directories contain `MANIFEST.toml` and
`SHA256SUMS` files covering their output artifacts and corresponding
runner/adapter/backend inputs.

The N=9 result reports `physics_pass=true` and
`CERTIFIED_PHYSICS_AND_SPARSE_FULL_ED_SCAN_SPEEDUP`.  The exact scope and the
setup-excluded versus setup-inclusive timing ratios are summarized in the
parent `N9_ASSESSMENT.md`.
