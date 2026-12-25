# Project state: DQCP exact-L N=9 optimization branch

Current branch: `codex/dqcp-fuzzy-sphere-extensions-n9-memory`

Current executed implementation: `8d961efa34028d2b11c929dbce3fd794d81a4e55`

## Completed

- Created branch `codex/rbm-exact-l-j-scheme-n9` while preserving unrelated
  pre-existing files.
- Completed and certified the original N=9 m-scheme ground-RBM/multistate-EC
  benchmark on cluster-example as job 2189 (8 Julia threads).
- Implemented the four-flavour four-tower exact-L Hamiltonian with the frozen
  `(1,3)|(2,4)` coupling tree, reduced one-tower matrix elements, Pandya density
  terms, pair transfer, and exact algebraic adjoints.
- Closed the N=4 full-Fock truth gate and the N=6/N=8 action-equivalence ladder.
  N=8 is the first alpha-multiplicity stress test.
- Implemented the N=9 grouped BlockLazy action. It keeps 130 coupled groups
  rather than a global edge list, dense Hamiltonian, CSC, or Utree.
- Implemented exact-L compact `C+ W+++` projection, alpha-aware generator
  routing, orbit-local isometries, `lift/restrict`, and a compact matrix-free
  Hamiltonian.
- Completed the N=9 compact reference solve and the final shared-snapshot
  rank-4 ground RBM / rank-16 four-state EC calculation, including an exact
  fifth-state boundary.
- Cross-checked the five N=9 compact energies against an older independent
  FuzzifiED full-spectrum inventory and added machine-verifiable manifests and
  SHA-256 lists to all new result directories.
- Closed the independent integration review at `PASS` for the declared N=9,
  additive-q00, `L=0`, `C+ W+++` compact four-tower scope.
- Retained the endpoint-only rank-8 EC attempt as `NOT_CERTIFIED`; its residual
  failure was fixed by adding two non-query snapshots rather than loosening the
  numerical gate.
- Submitted the complete new-method N=9 cluster-example repeat as Slurm job `2257`
  with 8 allocated physical cores, 64 GiB, and a four-hour limit. The single
  job contains backend construction, four exact snapshots, rank-4 ground RBM,
  rank-16 EC, and the independent five-state query. Continuous monitoring was
  stopped after a healthy running checkpoint at the user's request.
- Implemented the Julia-8 outer-solve mode in commit `b4f08d4`: four snapshot
  Lanczos solves and the independent query solve run concurrently while BLAS,
  OMP, and every BlockLazy action remain single-threaded. Two independent N=6
  equivalence runs passed 34/34 with zero energy difference, unchanged ranks,
  and schedule-independent Ritz results.
- Completed the isolated Julia-8 cluster-example repeat as Slurm job `2269`.  All
  hashes and physics gates passed: runner wall 358.481 s, exact phase wall
  88.716 s, process CPU 670.100 s, and peak RSS 7.150 GiB.  Only five of the
  eight allocated cores could be used by the five independent solves.
- Integrated the generic ExactLKKCore behind a fail-closed DQCP adapter, then
  added bounded c1/c2/c4/c5 concurrency, per-affine scratch, Lanczos workspace
  reuse, and release of construction-only symmetry actions/projectors.
- Completed the three-replicate N=9 scaling campaign as jobs 2277--2288 on one
  matched node.  All twelve jobs passed physics, provenance, hash, and stderr
  gates.  c5 gives 1.669x runner and 3.136x exact-phase median speedup over c1.

## N=9 scientific evidence

- Additive `q1=q2=0, L=0`: 81,136 FourChannels, 213,944 states, 130 coupled
  groups. The first four energies at `V0=-0.915` are
  `12.482947731823408`, `13.454580409810887`,
  `14.903393854580430`, and `14.903393854580479`; maximum normalized residual
  `8.77e-15`.
- Same-sector compact `C+ W+++`: 14,238 states. The first five energies are
  `12.482947731823366`, `14.903393854580393`,
  `17.220290692214427`, `18.754347198546610`, and
  `18.951591589204178`; `E5-E4=0.19724439065756627`.
- Compact reference versus independent FuzzifiED inventory: maximum five-state
  difference `4.48e-13`.
- Three deterministic compact-invariance probes: maximum projector/generator,
  isometry, Hden-leakage, or Hpair-leakage residual `8.92e-15`.
- Final ground RBM: rank 4, energy error `7.46e-14`, direct normalized residual
  `1.62e-13`, fidelity `0.9999999999999967`, warm online median `0.0285 ms`.
- Final four-state EC: rank 16, maximum energy error `5.68e-14`, worst direct
  normalized residual `5.43e-13`, four-state fidelity
  `0.9999999999999982`, warm online median `0.199 ms`.

## N=9 resource comparison

| Quantity | compact exact-L, local | m-scheme job 2189, cluster-example |
|---|---:|---:|
| vector dimension | 14,238 | 942,277 |
| Julia / BLAS threads | 1 / 1 | 8 / 1 |
| shared setup wall | 131.786 s | 288.969 s |
| EC training wall | 229.713 s | 74.755 s |
| ground / EC online median | 0.0000285 / 0.000199 s | 0.019468 / 0.144843 s |
| process peak RSS | 3.267 GiB | 10.385 GiB |
| measured process CPU | 443.141 s | unavailable |

For setup plus EC training, the native wall times are 361.499 s and 363.724 s.
Their allocation-wall products are 0.10042 and 0.8083 thread-hours. The new
run's measured CPU is 0.12309 core-hours. cluster-example accounting storage is
disabled, so job 2189 has no recoverable `TotalCPU`; no linear core scaling or
invented eight-core exact-L time is claimed.

The original isolated c1/c5-like pair is jobs 2257/2269: runner speedup 1.785x,
exact-phase speedup 4.147x, and peak RSS ratio 2.185x.  The new matched campaign
uses three processes per c1/c2/c4/c5 configuration.  Its medians are:

| concurrency | runner wall | exact phase | peak RSS |
|---:|---:|---:|---:|
| 1 | 700.165 s | 397.351 s | 3.033 GiB |
| 2 | 554.916 s | 256.684 s | 3.913 GiB |
| 4 | 461.755 s | 178.197 s | 5.638 GiB |
| 5 | 419.459 s | 126.693 s | 6.170 GiB |

All twelve were deliberately co-scheduled to measure cluster throughput.  Do
not use their raw wall difference from isolated jobs 2257/2269 as a kernel
before/after claim.  Peak RSS is nevertheless lower than the old pilots by
7.3% at c1 and 13.7% at c5, while right-sized 6/8/12/12 GiB requests replace
the old 64 GiB request.

## Capability flags

- `rbm_ground_scan_ready = true` for the tested N=9 compact sector/window.
- `multistate_ec_accuracy_ready = true` for the tested four-state scope.
- `exact_l_backend_ready_n4 = true`.
- `exact_l_backend_ready_n6 = true`.
- `exact_l_backend_ready_n8_packed = true`.
- `exact_l_backend_ready_n9_block_lazy = true`.
- `compact_cd8_backend_ready_n9 = true` for `C+ W+++`, `q1=q2=0`, `L=0`.
- `n9_compact_rbm_ec_complete = true`.
- `n9_outer_threaded_solve_ready = true` for four snapshots plus one query.
- `n9_outer_threaded_cluster_repeat_complete = true` for job 2269.
- `n9_bounded_concurrency_scaling_complete = true` for jobs 2277--2288.
- `dqcp_generic_exact_l_adapter_ready_n4 = true`; N=9 remains on the explicit
  model-specific matrix-free backend rather than the generic dense solver.
- `independent_fuzzified_five_state_crosscheck = true`.
- `independent_integration_review_pass = true` for the declared compact scope.

## Remaining scope

- Repeated-copy resolution inside equal SO(5) irreps is not implemented.
- Rectangular source-target observables, OPE, and `K-dagger-K` primaries are not
  implemented by the four-tower backend.
- Other charge sectors and other exact `L` values have not passed this
  N=4/N=6/N=8/N=9 validation ladder.
- Job 2189 lacks scheduler `TotalCPU`/`MaxRSS` accounting; its in-process
  `Sys.maxrss()` remains the memory receipt.

## Primary artifacts

- `exact_l_backend/FOUR_TOWER_STATUS.md`
- `exact_l_backend/CD8_STATUS.md`
- `rbm/EXACT_L_RBM_EC_RESULTS.md`
- `rbm/results/exact_l_n9_compact_rbm_ec/summary.toml`
- `rbm/results/exact_l_n9_compact_rbm_ec/independent_reference_check.toml`
- `INTEGRATION_REVIEW.md`
- `CLUSTER_REPEAT_2257.md`
- `CLUSTER_THREADS8_REPEAT_2269.md`
- `OPTIMIZATION_BRANCH_REPORT.md`
- `rbm/results/n9_scaling_20260914_v1/SCALING_REPORT.md`
