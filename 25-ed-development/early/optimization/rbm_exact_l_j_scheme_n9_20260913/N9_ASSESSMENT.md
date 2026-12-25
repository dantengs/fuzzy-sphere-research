# N=9 RBM / eigenvector-continuation and exact-L assessment

Date: 2026-09-14

Branch: `codex/rbm-exact-l-j-scheme-n9`

Model: four-flavour half-filled SO(5) DQCP, `N=9`, `Ne=18`

Sector: `q00_P+_W+++_Ry+`, FuzzifiED labels `[1,1,1,1,1]`

## Decision

The reduced-basis route is useful now for short coupling scans in the existing
m-scheme production block.  The hardened v3 N=9 single-state RBM passed every
accuracy gate and reduced the measured nine-point scan time by 3.21x after the
common sparse setup is excluded.  Including that one-time setup, the first
nine-point scan improved only 1.081x.  Once trained, the nine-point online scan
itself was about 1,807x faster than nine sparse full-ED solves.

The four-state eigenvector-continuation result is also physics-certified on the
two off-grid holdouts, but this run did not execute a complete nine-point
four-state sparse-ED baseline.  Its accuracy is established; a multistate
speedup claim is not.

The exact-total-L work establishes a much larger potential representation
benefit but is not a production backend.  A like-for-like character census
reduces the N=9 vacuum block from 942,277 m-scheme states to 14,238 exact-L=0
states, a 66.18x vector-dimension ratio.  A full N=4 DQCP acceptance oracle now
matches authoritative FuzzifiED Terms and exact-L projections, but no
four-tower CFP/reduced-tensor matvec or compact `C/D8` basis consumes that
oracle yet.  Consequently `backend_ready=false` remains mandatory.

## N=9 cluster evidence

cluster-example job 2189 used Julia 1.10.12, FuzzifiED 1.3.0, eight Julia threads,
the validated v7 N=9 cache, and an immutable create-only result directory.
The result files and source/cache control hashes verified successfully; stderr
was empty.

| Quantity | Result |
|---|---:|
| diagonal configurations | 29,549,824 |
| symmetry-block dimension | 942,277 |
| affine union nonzeros | 150,467,850 |
| shared sparse setup | 288.969 s |
| process peak RSS | 10.385 GiB |
| two-endpoint affine-action relative mismatch | 6.05e-16 |
| cache replay max normalized residual | 5.91e-15 |
| cache replay max energy error | 3.34e-13 |
| ground RBM rank | 3 |
| ground worst query residual | 1.77e-9 |
| four-state EC rank | 18 |
| EC worst query residual | 3.34e-9 |
| holdout max absolute energy error | 6.04e-14 |
| holdout maximum certificate discrepancy | 2.49e-9 |
| holdout minimum fourth/fifth-state gap | 0.546222 |
| holdout minimum subspace fidelity | 0.9999999999999967 |
| nine sparse ground-state solves | 35.180 s |
| ground RBM offline + nine-point online | 10.961 s |
| ground nine-point online median | 0.01947 s |
| EC offline + nine-point online | 74.900 s |
| EC nine-point online median | 0.1448 s |

The ground timing ratios are:

- shared-setup-excluded: `35.1796 / 10.9606 = 3.2096x`;
- shared-setup-included first scan:
  `(288.9693 + 35.1796) / (288.9693 + 10.9606) = 1.0807x`;
- online-only after training: `35.1796 / 0.01947 = 1807.0x`.

These ratios treat sparse basis/operator construction as a common prerequisite.
They do not include generation of the pre-existing validated cache and do not
apply to OPE, `K†K`, other sectors, or continuum extrapolation.

## Exact-L gates reached

The N=9 discrete character census uses `C=P*Ry` and D8 characters at fixed L.
It reconstructs all 20 registered q00 m-scheme sectors and obtains
`q00_P+_W+++_Ry+, L=0 = 14,238`.  The unprojected additive-charge value
213,944 is a different space and must not be mixed with this ratio.

The N=4, `Ne=8` full-model oracle passed these acceptance checks:

- Python and FuzzifiED 1.3.0 have identical Hden/Hpair term keys;
- maximum coefficient errors are `1.78e-15` and `8.88e-16`;
- pair-channel matrix identities agree to `3.96e-16` and `4.63e-16`;
- relative `[H,L+]` errors are `1.92e-16` and `1.24e-16`;
- Hermiticity errors are zero;
- q00 dimensions `D(M=0)-D(M=1)=286-260=26` agree with the exact-L=0
  highest-weight construction and an independent L2 projection;
- Hpair contains 2,848 flavour-occupancy-changing edges, so the oracle detects
  the transfer terms a fixed-occupancy-only implementation would miss.

## Capability boundary and next gate

The immediate production recommendation is to use the rank-3 single-state RBM
for repeated nearby coupling scans, retaining full-space residual certificates
and periodic sparse-ED holdouts.  The rank-18 multistate EC is ready for
accuracy-controlled experimentation, but needs a complete multistate timing
baseline before promotion.

For exact L, the next admissible implementation sequence is:

1. four-tower CFP/reduced-tensor matvec reproducing the N=4 oracle;
2. N=6 blockwise regression;
3. N=8 multiplicity/copy-index stress test and compact `C/D8` basis;
4. reduced `C2_Sp`, SO(5) copies, and rectangular source/target operators;
5. only then an N=9 exact-L timing and memory benchmark.

The 66.18x number is currently a dimension/storage opportunity, not a measured
Hamiltonian or wall-time speedup.

## Post-review hardening status

Job 2189 executed the hardened v3 driver.  Independent FuzzifiED matrices at
both scan endpoints, with two seeded probes per endpoint, agree with the affine
union action to `6.05e-16`.  Five exact states were solved at each holdout; the
minimum fourth/fifth-state boundary gap is `0.546222`, comfortably above the
`1e-6` gate.  These N=9 results close the two physics-certification conditions
left by the v2 review.

The component counts are unchanged from v2 (`h0=88,803,277`,
`h1=65,022,281`), while the merged affine-union count differs by 22,067
entries (`0.0147%`).  The source change occurs after workspace construction,
and both freshly assembled endpoint actions agree with the union action.  The
count drift is retained as a reproducibility diagnostic; it does not alter the
validated Hamiltonian action or the reported decision.

The exact executed v2 and v3 sources are both retained.  Unrelated
pre-existing untracked files remain outside the project commits.  The promoted
v3 evidence and independent PASS review are fixed by commit `639ef41`.

## Reproducible artifacts

- `rbm/results/n9_certified_v3/summary.toml`: promoted machine-readable N=9
  decision from job 2189.
- `rbm/results/n9_certified_v3/SHA256SUMS`: independently reverified v3 result
  hashes.
- `rbm/results/n9_cluster_receipts_v3/`: job 2189 stdout/stderr, source/cache
  control hashes, the exact executed v3 sources, and the GNU-time fallback
  receipt.
- `rbm/results/n9_certified/` and `rbm/results/n9_cluster_receipts/`: retained
  historical v2 job-2188 evidence.
- `exact_l_oracle/discrete_exact_l_census_n9.json`: fixed-L discrete census.
- `exact_l_oracle/dqcp_n4_oracle.json`: full-model exact-L acceptance oracle.
- `exact_l_feasibility/FEASIBILITY.md`: four-tower architecture and remaining
  physics gates.

cluster-example's accounting storage and GNU `/usr/bin/time` were unavailable on
the allocated node.  Peak memory therefore comes from Julia `Sys.maxrss()`;
live `sstat` was used while the job was running.  The promoted v3 in-process
peak is 10.385 GiB, well below the 64 GiB allocation.

## Exact-L completion addendum (2026-09-14)

The earlier `backend_ready=false` statement above describes the census-only
state at the time of the original assessment. It is superseded for the tested
`q1=q2=0, L=0, C+ W+++` contract by the implemented four-tower BlockLazy and
compact orbit-isometry backends.

The production-shaped N=9 compact space has dimension 14,238. Its first five
energies at `V0=-0.915` are
`12.482947731823366`, `14.903393854580393`,
`17.220290692214427`, `18.754347198546610`, and
`18.951591589204178`, with maximum exact normalized residual `1.34e-13`.
An independent older FuzzifiED full-spectrum inventory reproduces those five
values to `4.48e-13` maximum absolute difference.

The final shared-snapshot calculation passes all fixed gates: the rank-4
ground RBM has direct normalized residual `1.62e-13`, while the rank-16
four-state EC has worst direct normalized residual `5.43e-13` and maximum
energy error `5.68e-14`. The fifth-state boundary is `0.19724439065756627`.
The one-thread final run used 450.386 s wall, 443.141 s measured process CPU,
and 3.267 GiB peak RSS. See `rbm/EXACT_L_RBM_EC_RESULTS.md` and
`PROJECT_STATE.md` for the same-sector comparison with job 2189 and its
core-accounting limitations.

## Bounded-concurrency optimization addendum (2026-09-14)

The follow-up branch `codex/dqcp-fuzzy-sphere-extensions-n9-memory` imports a
generic, fail-closed Exact-L protocol without moving the N=9 matrix-free path
out of its DQCP adapter.  It also bounds the five independent eigensolves to
c1/c2/c4/c5, reuses affine/Lanczos work vectors, and releases construction-only
symmetry actions and projectors.

Jobs 2277--2288 ran three fresh processes per configuration on one node.  All
twelve reproduce the N=9 spectrum and pass the residual, rank, fifth-state-gap,
Ritz, orthogonality, and subspace gates.  The c5 median gives 1.669x runner and
3.136x exact-phase speedup over the same-version c1 median.  Median peak RSS is
3.033 GiB at c1 and 6.170 GiB at c5, 7.3% and 13.7% below the earlier isolated
pilots respectively.  The new jobs were deliberately co-scheduled, so their
raw walls must not be used as an isolated old-versus-new kernel comparison.
See `OPTIMIZATION_BRANCH_REPORT.md` and
`rbm/results/n9_scaling_20260914_v1/SCALING_REPORT.md`.
