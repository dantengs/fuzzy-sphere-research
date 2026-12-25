# Turn 4 implementation status

This is research code, not a validated PQMC physics result. No Turn 5
statistical validation campaign was run. An N=2, three-chain smoke test is
used to exercise storage, ED and the fail-closed status.

With OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=1 and
DQCP_V2_RUN_SLOW=1, `python -B -m unittest discover -s dqcp_v2/tests -v`
ran 47 tests in 62.615 s, all passing. The slow flag includes the N=5
V4 independent eight-fermion test. A manifest check found 0 mismatches in
268 tracked and 245 ignored/untracked files in the five frozen directories;
`git diff v1-frozen-20261208 -- so5_sphere_qmc cpp_cpu cuda_gpu cluster scripts`
is empty.

## Implemented and checked

* `singlet_wick_fast` works from the 2N spin block and its J-dual and avoids
  term-by-term eight-fermion contractions. It agrees with the independent
  eight-fermion implementation for N=2,3 and, in the slow test, N=5 including
  V0/V2/V4. A separate N=4 run found a maximum absolute difference of
  7.7e-13; a separate N=5 run found 6.4e-13 absolute and 1.4e-14 relative
  for the full two-point matrix. Tolerances must be interpreted relative to
  matrix scale; an absolute 1e-13 guarantee is not established. For N=4 V4
  is absent (its relative angular momentum exceeds N-1). Spin-sector Fock
  matrix insertion independently checks all available channels at N=3,4;
  an N=5 full-Fock V4 insertion has not been demonstrated.
* The propagator and unequal-time QR use a 2N up-spin block and J-duality;
  implemented spectroscopy is M=0 and one spin-raising component. The
  equal-time reference Wick calculation still assembles a 4N density matrix.
* The current fast singlet contraction is **not proven O(N^3)**: there are
  O(N^2) mode pairs and dense products per pair, so the straightforward
  scaling bound is O(N^5). This is a substantial improvement over the
  term-squared reference, not the requested final asymptotic guarantee.
* `high_precision.decimal_check` independently reconstructs log-weight and
  selected Green matrices using 50 and 70 decimal digits, conditional on
  supplied binary64 layer matrices. It also tests QR condition and cut
  logdet agreement. The task runner retains and checks the worst measured
  paths by these criteria. Agreement is empirical, not a rigorous error
  bound on an entire chain, layer construction, unexamined endpoints, or
  warmup. Exact rational certification remains separately available for
  strictly limited matrix sizes via `certify_unequal_exact`; the new wrapper
  exposes its success as `CERTIFIED_EXACT_RATIONAL` without changing it.
* `parallel.run_singlet_chains` distributes independent IDs to processes,
  sets BLAS thread limits, preserves B1/B2/B3 raw sums and worst paths, and
  preserves chain-order aggregation. Deterministic test results agree
  bitwise between one and two worker processes for the tested paths.
* `validate_ed.run_singlet_smoke` stores raw blocks, calculates finite-Theta
  ED E, m2, S_L and per-anchor singlet C, uses cross-chain connected LOO,
  supports conditional raw, exp+c and independently held-out GEVP fits,
  reports paired B3-B2, and samples worst-path high precision. The full
  physical validation workflow remains `UNRESOLVED_MISSING_FULL_CONTROLS`.

## Benchmarks and interpretation

On this 32-logical-CPU machine, BLAS=1, g=1, dt=0.04, Theta=4, 100
slices, 32 chains, one reflected pair, eight implemented M=0 channels,
available V0/V2/V4 and equal-time E, m2, S_L, one batched update+measurement
sample and three process-pool updates including startup gave:

| N | Batched seconds / sweep | 8-process seconds / sweep |
|---|---:|---:|
| 4 | 0.524 | 0.846 |
| 5 | 0.822 | 0.973 |
| 8 | 3.039 | 1.514 |

These are single measurements, not stable throughput estimates; the
process figure includes startup divided over three sweeps. They cover just
one pair, M=0 and the indicated observables, not the full angular multiplet,
six anchors, a long lag grid, extra control runs, ED or Decimal auditing.
Consequently they cannot establish that a high-quality validation fits in
minutes. A small starting pilot such as 32 chains, 20 warmup sweeps and
three 20-sweep blocks is only a performance/autocorrelation probe, not an
adequate sample-size claim; select the actual campaign from measured
autocorrelation, signal/noise and all required gates.

The external N=8 `gscan_stfig5.csv` has SHA-256
`82897939744ad4fcb362e32d50fc925ccfae0834e4795812220ff58d611632df`.
Fixed g=0.8 and 1.0 are present; g=4.0 is absent and is explicitly
`UNRESOLVED_MISSING_FIXED_G`. The separate g=10 row is never substituted.

## Remaining blockers before Turn 5 physical acceptance

1. The requested rigorous O(N^3) all-channel kernel and full multiplet
   averaging remain open; evaluate realistic multiple-anchor cost and
   independent N=5 V4 full-Fock insertion.
2. The smoke runner does not orchestrate dt/dt2 and two-Theta runs or
   integrate plateau and descendant-GLS gates into a final result. It does
   not automatically classify the infinite-Theta spectral gaps. The
   separately available primitives cannot be represented as an integrated
   passing campaign.
3. Numerical spot-check success is limited to selected supplied paths and
   endpoints; all other path-level values remain unresolved. Verify actual
   high-variance/long-projection workloads and storage before scaling.
4. The smoke runner computes internal ED and is limited to its small N;
   N=8 external references can be loaded and hashed but are not yet wired
   into a complete statistical comparison workflow.

Frozen v1 directories must remain byte-for-byte unchanged. Runtime imports
from them remain forbidden and are tested.
