# DQCP fuzzy-sphere Exact-L optimization branch report

Date: 2026-09-14

Branch: `codex/dqcp-fuzzy-sphere-extensions-n9-memory`

Base: `aa4c77de2c14baedab292136149c17bab5582105`

Executed implementation: `8d961efa34028d2b11c929dbce3fd794d81a4e55`

## COMPLETED

- Imported the model-neutral `ExactLKKCore` from the O(5) extension work and
  added a thin, fail-closed `DQCPExactLAdapter`.  The generic dense protocol is
  advertised only for the checked N=4 block; the N=9, 14,238-dimensional
  matrix-free path remains in the existing DQCP FourTower/RBM backend.
- Kept all DQCP physics conventions fixed: four flavours, `Ne=2N`, doubled
  angular momenta, `q1=n1-n3`, `q2=n2-n4`, coupling tree `(1,3)|(2,4)`,
  `H(V0)=Hden+V0 Hpair`, forward `24 -> 13` transfer plus its exact algebraic
  transpose, and compact `C+ W+++` at `q1=q2=0`, `L=0`.
- Added bounded deterministic outer concurrency.  The five independent exact
  solves can run in waves with a hard `--max-concurrent-solves` limit; each
  solve owns its affine scratch vector and BLAS/OMP remain single-threaded.
- Reused Lanczos vectors and reorthogonalization buffers, and stopped retaining
  construction-only C/D8 actions/projectors after the orbit isometry is built.
- Ran adapter and outer-thread preflights on cluster-example: 19/19 and 39/39 PASS.
- Submitted and completed twelve immutable N=9 jobs: c1/c2/c4/c5, three fresh
  Julia processes each, jobs 2277--2288.  Every result hash and physics gate
  passed; stdout contains PASS and stderr is empty.

## EVIDENCE

All twelve jobs ran on `example-node-256-0`, used Julia 1.10.12, BLAS/OMP=1, the
same source-control manifest, and the exact implementation commit above.  The
analysis authenticates result SHA256, source-control SHA256, branch/commit,
job id, node, configured concurrency, Slurm requested CPU/memory, PASS stdout,
and empty stderr before aggregating.

The fixed N=9 calculation is:

- four-flavour half-filled SO(5) DQCP, `N=9`, `Ne=18`;
- additive `q1=q2=0`, exact `L=0`, compact `C+ W+++`;
- full exact-L dimension 213,944 in 130 coupled groups;
- compact dimension 14,238 (the m-scheme production block is 942,277);
- snapshots `V0 = -0.920, -0.9175, -0.9125, -0.910` and query `-0.915`;
- ground RBM rank 4 and four-state EC rank 16.

The query energies from the new campaign are:

| State | Exact energy | EC energy |
|---:|---:|---:|
| 1 | 12.482947731823351 | 12.482947731823340 |
| 2 | 14.903393854580422 | 14.903393854580399 |
| 3 | 17.220290692214434 | 17.220290692214434 |
| 4 | 18.754347198546647 | 18.754347198546650 |
| 5 | 18.951591589204284 | not fitted |

Across all twelve runs, the maximum EC energy error is `2.31e-14`, maximum
direct EC normalized residual is `5.35e-13`, minimum four-state subspace
fidelity is `0.9999999999999971`, and the fourth/fifth-state boundary gap is
`0.19724439065763733`.  These are well inside the fixed numerical gates.

Three-run native scaling medians are:

| Variant | Requested CPU | Runner wall | Runner speedup | Exact phase | Exact-phase speedup | Peak RSS | Memory request |
|---|---:|---:|---:|---:|---:|---:|---:|
| c1 | 1 | 700.165 s | 1.000x | 397.351 s | 1.000x | 3.033 GiB | 6 GiB |
| c2 | 2 | 554.916 s | 1.262x | 256.684 s | 1.548x | 3.913 GiB | 8 GiB |
| c4 | 4 | 461.755 s | 1.516x | 178.197 s | 2.230x | 5.638 GiB | 12 GiB |
| c5 | 5 | 419.459 s | 1.669x | 126.693 s | 3.136x | 6.170 GiB | 12 GiB |

The detailed report includes each three-run range.  c5 achieves a median
exact-phase CPU/wall ratio of 3.986, or 79.7% of its five requested CPUs.
Whole-workload CPU allocation use is only 39.3% because the roughly 216 s
backend build is serial.  Thus five CPUs are the useful ceiling for the
current five-solve batch; requesting eight CPUs wastes three cores.

Compared with the earlier isolated v5 pilot receipts, the new median peak RSS
falls from 3.272 to 3.033 GiB for c1 (7.3%) and from 7.150 to 6.170 GiB for c5
(13.7%).  More importantly for scheduler utilization, memory requests were
reduced from the old 64 GiB to 6/8/12/12 GiB, raising requested-memory use from
roughly 5--11% to 47--51% without an OOM or physics failure.

## NEW_CONCLUSIONS

- **N=9 physics:** PASS for the declared Hamiltonian/sector and four-state
  RBM/EC calculation.  Parallel scheduling produces the same spectrum,
  residuals, ranks, gap, and subspace result as serial scheduling.
- **Parallel performance:** PASS as a native bounded-concurrency improvement.
  c5 reduces median end-to-end runner wall by 1.669x and exact-solve wall by
  3.136x relative to the same new-version c1 workload.
- **Memory:** PASS for the low-risk retention/allocation changes and resource
  right-sizing.  Absolute peak RSS is lower than the old isolated pilot while
  the c5 speedup costs about 2.03x the c1 peak RSS.
- **Old-versus-new kernel speed:** not established.  The twelve new jobs were
  intentionally co-scheduled to exercise cluster throughput, while jobs 2257
  and 2269 were isolated pilots.  Raw new walls are slower under shared-node
  contention and must not be presented as a kernel regression or improvement.

## CHANGED_ASSUMPTIONS

- Jobs 2257 and 2269 are complete, not pending.  The verified isolated pilot
  runner times are 639.919/358.481 s and peaks are 3.272/7.150 GiB.
- Slurm reports twice as many allocated logical CPUs on this SMT node when
  `--hint=nomultithread` is used, but `ReqTRES`, `CPUs/Task`, Julia threads and
  billing CPU all match c1/c2/c4/c5.  Scaling uses the requested physical CPU
  count, not the doubled logical-thread display.
- Post-run `sstat JOB.batch` describes the wrapper shell rather than Julia.
  `Sys.maxrss()` is the authoritative saved process peak.  The future wrapper
  queries `JOB.0`; live `sstat JOB.0` was also sampled during this campaign.

## UNRESOLVED

- A warmed affine matvec still allocates 0.975 GiB.  The remaining source is
  the allocating BlockLazy group gather/task products and compact lift/restrict
  path.  A per-solve `BlockLazyWorkspace`, `lift!`/`restrict!`, and fused
  `Hden + V0 Hpair` action are the next substantive memory/kernel optimization.
- Backend construction is still serial and dominates whole-job CPU
  utilization at higher concurrency.  Persisting a versioned backend snapshot
  or parallelizing construction should be evaluated separately.
- The generic core does not claim an N=9 dense solver.  Exact-L rectangular
  observables, direct `K-dagger-K`/OPE, other charge/L sectors, and repeated
  SO(5)-copy resolution remain unsupported and fail closed.
- This campaign measures one node under deliberate multi-job load.  It is a
  strong same-node native scaling result, but not a hardware-independent or
  linear-scaling claim.  Isolated interleaved A/B runs are required to quantify
  small old-versus-new kernel wall-time effects.

## NEXT_ACTION

1. Add per-eigensolve BlockLazy and compact workspaces, fuse the two affine
   Hamiltonian component traversals, and gate the action at `<=1e-12`.
2. Repeat isolated c1/c5 A-B-B-A on the same node and report both warmed matvec
   allocation and total/phase wall; do not mix it with this throughput run.
3. Trial future Slurm requests of 5/6/8/10 GiB for c1/c2/c4/c5, preserving at
   least about 1.4--1.6x headroom over this campaign's maximum peaks.
4. Extend the model-specific DQCP adapter only when rectangular observable and
   exact-L `K-dagger-K` validation ladders exist; do not activate the O(5)-only
   FuzzifiED optimized receipt.

## VALIDATION_RUN

- Cluster preflight job 2275: exact-L outer threading 39/39 PASS, maximum
  serial/thread energy difference zero, maximum residual `2.61e-11`, minimum
  subspace fidelity `0.9999999999999947`.
- Cluster preflight job 2276: FourTower RBM adapter 19/19 PASS.
- Production jobs 2277--2288: twelve of twelve PASS; source and result hashes
  verified; no stderr.
- `analyze_n9_scaling.py`: PASS after independent-review hardening.
- Independent review: implementation PASS; original report HOLD findings were
  addressed by authenticating receipts and matching CPU/wall intervals.

## CONFIDENCE

- Physics/numerical equivalence in the declared N=9 scope: 0.99.
- Native c1/c2/c4/c5 scaling on the tested node/load: 0.96.
- Peak-memory reduction versus the prior isolated pilot: 0.90.
- Old-versus-new kernel wall-time improvement: not claimed.

## FILES_CHANGED

- `lib/ExactLKKCore/`
- `lib/DQCPExactLAdapter/`
- `exact_l_backend/FourTowerDQCP.jl`
- `rbm/FourTowerCompactRBMAdapter.jl`
- `rbm/FourTowerRBMAdapter.jl`
- `rbm/exact_l_n9_minimal_ec.jl`
- `rbm/clusterseu_exact_l_n9_scaling.slurm.sh`
- `rbm/analyze_n9_scaling.py`
- `rbm/results/n9_scaling_20260914_v1/`

