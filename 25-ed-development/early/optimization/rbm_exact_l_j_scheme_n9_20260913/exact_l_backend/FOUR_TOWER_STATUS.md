# Four-tower exact-L backend status

Status date: 2026-09-14
Scope: four flavors, half filling, doubled angular momenta, tree `(1,3)|(2,4)`
Validated sizes: `N=4,6,8,9`, half filling, `q1=q2=0`, `L=0`

## Result

The N=4 scientific gate is closed. `FourTowerDQCP.jl` constructs the reduced
basis and both DQCP Hamiltonian components from one-tower reduced matrix
elements and factorized scalar tasks. It does not obtain reduced Hamiltonian
blocks by fitting the projected full-Fock matrix.

The independent truth path reads the literal FuzzifiED 1.3.0 Terms export
`../exact_l_oracle/fuzzified_n4_terms.tsv`, applies those quartic terms in the
orbital-major global Fock basis, and only then projects them with the signed
tree isometry.

The N=6 regression is also closed. Its independent path never constructs the
`23096 x 23096` m-scheme Hamiltonian. It builds the `23096 x 556` signed
isometry, applies literal FuzzifiED-equivalent quartic terms directly to two
dense m-scheme probes, and projects the resulting vectors back to the reduced
space. The maximal-J Clebsch-Gordan coefficient in that truth generator uses
the closed binomial formula, independently of the backend Wigner routines;
the same literal generator is already anchored by the direct N=4 FuzzifiED
1.3.0 TSV export.

Validated numerical residuals from Julia 1.10.12:

| Gate | Result |
|---|---:|
| exact-L channel dimension | 26 |
| signed Utree shape | 286 x 26 |
| `norm(Utree' * Utree - I)` | 5.934e-15 |
| highest-weight residual `norm(Lplus * Utree)` | 6.242e-15 |
| Pandya tensor reconstruction | 1.998e-15 |
| directional transfer Eq. (19), relative Frobenius | 5.519e-15 |
| maximum of 64 directional channel-block residuals | 8.189e-15 |
| Hden relative Frobenius versus FuzzifiED truth | 2.453e-15 |
| Hpair relative Frobenius versus FuzzifiED truth | 4.589e-15 |
| Hden Hermiticity | 3.059e-16 |
| Hpair Hermiticity | 0.000e+00 |
| Hden spectrum maximum absolute error | 6.395e-14 |
| Hpair spectrum maximum absolute error | 5.329e-14 |
| spectrum error for `Hden - 0.915 Hpair` | 5.684e-14 |
| Hden matrix-free versus dense matvec | 2.736e-16 |
| Hpair matrix-free versus dense matvec | 1.650e-16 |

### N=6 regression

| Gate | Result |
|---|---:|
| exact-L channel dimension / channel count | 556 / 556 |
| q00, M=0 m-scheme dimension | 23096 |
| Hden / Hpair / forward-transfer tasks | 87652 / 82180 / 38790 |
| literal Hden / Hpair truth terms | 876 / 584 |
| N=4 literal-generator versus direct TSV anchor | 4.441e-16 |
| `norm(Utree' * Utree - I)` | 4.752e-14 |
| sampled highest-weight residual | 9.497e-15 |
| Hden sampled m-scheme-action relative error | 1.012e-14 |
| Hpair sampled m-scheme-action relative error | 1.585e-14 |
| Hden / Hpair Hermiticity | 3.738e-16 / 0.000e+00 |
| Hden / Hpair matrix-free versus reduced dense | 4.318e-16 / 5.002e-16 |
| FourSector build | 0.980 s |
| Utree build | 0.741 s |
| two-probe independent truth comparison | 0.683 s |
| Hden / Hpair matvec | 0.0204 s / 0.0188 s |
| reduced dense build / diagonalization | 0.0277 s / 0.0978 s |

For `H = Hden - 0.915 Hpair`, the first six eigenvalues are

```text
7.661140392733615
8.851069005643364
10.633087815874280
10.633087815874308
12.905299792259340
12.905299792259402
```

Their normalized matrix-free residuals are respectively
`4.269e-15`, `3.908e-15`, `3.811e-15`, `2.395e-15`, `2.247e-15`, and
`2.406e-15`.

### N=8 multiplicity stress

N=8 is the first size with nontrivial one-tower alpha multiplicity:
`(n,two_J,m)=(4,4,2)` and `(4,8,2)`. The exact-L dimension is 26452,
distributed over 17352 FourChannels; 3332 channels carry multiplicity and the
largest channel block has dimension 16.

The literal ScalarTask graph is scientifically correct but not retained: its
29,877,600 Hden and 43,152,768 Hpair tasks reached about 8.69 GB private memory.
`build_packed_sector` instead streams the same cluster transitions by input
channel into CSC actions. The directional transfer is stored once and Hpair
applies `forward + transpose(forward)` algebraically.

| Gate | Result |
|---|---:|
| compact sector storage | 1,065,377,048 bytes |
| Hden / Hpair-base / forward packed nnz | 18,996,850 / 1,589,972 / 67,664,034 |
| packed build | 37.277 s |
| full `Hden - 0.915 Hpair` matvec | 0.0837 s |
| matrix-free Hden / Hpair Hermiticity | 4.104e-18 / 8.394e-18 |
| two alpha-bearing density blocks versus sparse literal truth | 6.110e-15 |
| two alpha-bearing directional-transfer blocks versus sparse truth | 8.104e-15 |
| selected signed-tree normalization | 2.198e-14 |
| sparse selected-block truth time | 6.424 s |
| 160-step fully reorthogonalized Lanczos | 16.605 s |

No `2594212 x 26452` Utree and no m-scheme Hamiltonian is materialized. The
first four eigenvalues of `H = Hden - 0.915 Hpair` are

```text
10.872350335193055
11.904361151320778
13.445224148872832
13.445224148872926
```

Their normalized matrix-free residuals are `1.020e-14`, `8.169e-15`,
`7.149e-15`, and `7.682e-15`; the maximum Ritz normalization error is
`4.441e-16`.

### N=9 block-lazy backend and spectrum

N=9 cannot retain either the explicit ScalarTask graph or the packed N=8 CSC
strategy.  The channel-only `build_sector(9; build_tasks=false)` preflight
therefore constructs no Hamiltonian edge.  `build_block_lazy_sector` groups
channels by `(n1,n3,n2,n4,Jc)` and retains only compatibility-joined cluster
blocks.  Its task action is `R24 * X * transpose(R13)`; directional pair
transfer is stored only for `24 -> 13`, with the reverse applied as the exact
algebraic transpose.

The N=9 additive-charge block has dimension 213,944, 81,136 FourChannels and
130 coupled groups.  This is **not** the separately character-projected
`q00_P+_W+++_Ry+, L=0` dimension 14,238; no dimension or performance ratio in
this file mixes those two spaces.

Before the N=9 solve, deterministic component actions were compared against
the accepted old implementations.  Relative `Hden/Hpair` errors were
`1.263e-16/8.294e-17` at N=4, `4.489e-16/4.470e-16` at N=6, and
`9.843e-16/2.437e-15` against the N=8 packed action.  Thus the block join is an
action-preserving reorganization, not a fitted Hamiltonian.

| Gate | Result |
|---|---:|
| exact-L dimension / FourChannels / groups | 213,944 / 81,136 / 130 |
| multiplicity channels / maximum channel block | 52,872 / 16 |
| channel-preflight Hamiltonian tasks | 0 |
| Hden / Hpair-base / forward block tasks | 30,148 / 242 / 1,199 |
| preflight wall / process CPU | 0.0080 s / 0.0080 s |
| integrated-test block build wall / process CPU | 71.201 s / 71.201 s |
| warmed full-H matvec wall / process CPU | 0.519 s / 0.520 s |
| 120-step Lanczos wall / process CPU | 77.952 s / 77.953 s |
| retained block backend `summarysize` | 710,819,656 bytes |
| integrated-test process peak RSS | 3,978,715,136 bytes |
| matrix-free Hden / Hpair Hermiticity | 2.533e-18 / 2.668e-18 |
| Ritz normalization error | 1.221e-15 |

The integrated test is fixed to one Julia thread and one BLAS thread.  It
first constructs and releases the N=8 packed reference, so its process RSS is
a conservative process-lifetime peak.  A separate clean N=9-only run measured
73.834 s wall / 73.830 s process CPU for construction, 646,811,832 retained
bytes, 2,019,385,344 bytes build peak RSS, and 3,821,420,544 bytes final peak
RSS.  Its 120-step eigensolve took 78.947 s wall / 78.947 s process CPU.

For `H = Hden - 0.915 Hpair`, the first four eigenvalues are

```text
12.482947731823408
13.454580409810887
14.903393854580430
14.903393854580479
```

Their normalized residuals are `8.767e-15`, `5.859e-15`, `5.663e-15`, and
`5.257e-15`.  All four states, including the degenerate third/fourth pair, are
therefore closed by the 120-step run.

### N=9 old/new resource accounting boundary

The old cluster-example v3 job 2189 and this run are not like-for-like sectors or
spectral workloads: job 2189 used the 942,277-dimensional discrete-symmetry
m-scheme block and timed nine ground-state solves, while this backend uses the
213,944-dimensional additive-q00 exact-L block and returns four eigenpairs.
Consequently the measurements below are resource context, not a speedup claim.

| Measurement | block-lazy exact-L, local | cluster-example v3 job 2189 |
|---|---:|---:|
| threads (Julia / BLAS) | 1 / 1 | 8 / 1 |
| backend setup raw wall | 73.834 s | 288.969 s |
| spectral phase raw wall | 78.947 s (4 Ritz states) | 35.180 s (9 ground solves) |
| reported-phase raw wall subtotal | 152.781 s | 324.149 s |
| measured process CPU subtotal | 152.777 s = 0.04244 core-h | unavailable |
| allocation-wall product | 0.04244 thread-h | 0.72033 thread-h |
| process peak RSS | 3.559 GiB | 10.385 GiB |
| retained backend `summarysize` | 0.602 GiB | not reported |

The old allocation-wall product is `324.149 s * 8 / 3600`; it is not measured
process CPU and is not used as a linear eight-core scaling estimate.  GNU time
and Slurm `TotalCPU` were unavailable for job 2189, while its complete job was
only recorded as about nine minutes.  The table therefore preserves both raw
wall and the honest limit of the CPU/core-hour comparison.

## Implemented invariants

- Frozen leaf order `(1,3,2,4)` and orbital-major FuzzifiED mode order.
- Highest weights, normalized lowering, and stretched one-tower RMEs share one
  cached tower gauge with the signed tree isometry.
- `FourChannel` multiplicity layout has `alpha3`/`alpha4` fastest and uses
  `X[m24,m13]`; every task applies `R24 * X * transpose(R13)`.
- Internal pair projectors use cluster RMEs; four cross-cluster density pairs
  use the independently reconstructed Pandya coefficients.
- Pair transfer is assembled only in the `24 -> 13` direction and the reverse
  block is its algebraic adjoint, so no extra outer Jordan-Wigner sign enters.
- Dense and `AbstractMatrix`/matrix-free paths consume the same `ScalarTask`s.
- The N=8 packed path consumes the same cluster-RME transitions, aggregates
  only within an input column, and keeps the forward transfer separate so its
  reverse is always the exact algebraic transpose.
- The N=9 block-lazy path stores cluster transition blocks joined by occupation
  and coupled angular momentum, with no global edge list, CSC, dense matrix,
  `getindex`, or Utree in construction or Lanczos.
- The truth export contains 264 Hden and 176 Hpair number-conserving quartic
  terms; both components and their physical linear combination match after
  projection.

## Reproduction

The available Julia 1.10.12 runtime on this machine has a damaged default
stdlib source/package index (`LinearAlgebra` is present in its sysimage but is
only resolvable through a project dependency, while `Test` is not loadable).
The command below therefore activates the already installed FuzzifiED project,
which declares `LinearAlgebra`; the test uses explicit fail-fast checks. The
backend itself uses only Julia stdlib code.

```powershell
$env:JULIA_DEPOT_PATH='C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829'
& 'C:\Users\researcher\AppData\Local\Temp\codex-potts-fuzzy-20260829\runtime\julia-1.10.12\bin\julia.exe' `
  --project='C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829\packages\FuzzifiED\TI4R3' `
  --compiled-modules=no `
  'X:\research\SO5 DQCP fuzzy sphere\optimization\rbm_exact_l_j_scheme_n9_20260913\exact_l_backend\test_four_tower_n4.jl'

& 'C:\Users\researcher\AppData\Local\Temp\codex-potts-fuzzy-20260829\runtime\julia-1.10.12\bin\julia.exe' `
  --project='C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829\packages\FuzzifiED\TI4R3' `
  --compiled-modules=no `
  'X:\research\SO5 DQCP fuzzy sphere\optimization\rbm_exact_l_j_scheme_n9_20260913\exact_l_backend\test_four_tower_n6.jl'

& 'C:\Users\researcher\AppData\Local\Temp\codex-potts-fuzzy-20260829\runtime\julia-1.10.12\bin\julia.exe' `
  --project='C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829\packages\FuzzifiED\TI4R3' `
  --compiled-modules=no `
  'X:\research\SO5 DQCP fuzzy sphere\optimization\rbm_exact_l_j_scheme_n9_20260913\exact_l_backend\test_four_tower_n8.jl'

$env:JULIA_NUM_THREADS='1'
$env:OPENBLAS_NUM_THREADS='1'
& 'C:\Users\researcher\AppData\Local\Temp\codex-potts-fuzzy-20260829\runtime\julia-1.10.12\bin\julia.exe' `
  --project='C:\Users\researcher\AppData\Local\Temp\codex-o5-dmrg-depot-20260829\packages\FuzzifiED\TI4R3' `
  --compiled-modules=no `
  'X:\research\SO5 DQCP fuzzy sphere\optimization\rbm_exact_l_j_scheme_n9_20260913\exact_l_backend\test_four_tower_n9.jl'
```

## Readiness boundary

`backend_ready_n4 = true`, `backend_ready_n6 = true`,
`backend_ready_n8_packed = true`, and `backend_ready_n9_block_lazy = true` for
the exact additive-q00, L=0 contracts above.  The N=9 status is based on the
closed spectrum plus N=4/N=6/N=8 action-equivalence ladder; it does not claim a
direct N=9 Utree projection, which is deliberately not materialized.

The compact `C/D8` Hamiltonian and orbit-isometry layer is implemented and
validated separately in `FourTowerCD8.jl` and `CD8_STATUS.md`; it reduces this
N=9 additive block to the 14,238-dimensional `C+ W+++` target and closes a
same-sector five-state spectrum. SO(5)-copy resolution, other charge/L
sectors, rectangular observables, and cluster production integration remain
outside this readiness claim.
