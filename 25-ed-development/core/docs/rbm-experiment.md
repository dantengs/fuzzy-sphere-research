# Two-model affine RB experiment

Run `julia --project=. experiments/rbm_scan.jl` in the repository environment.
Arguments `dqcp` or `o5` select a single model. The output is
`results/rbm_scan.toml`; selecting one model replaces that file with that run.

DQCP uses N=6, compact L=0 and q1=q2=0, with three training couplings around
V0=-0.915 and four disjoint holdouts. O5 uses N=4, q1=q2=0, even vector-flavour
parity and Ry=+1. Its four training corners vary U1 and h1 independently by
±0.005 around (0.197,-0.0985); four independent interior holdouts test both
directions. Four snapshot states are requested; DQCP queries two states and O5
queries three, retaining its ground state and first excited doublet together.

Each holdout compares energies with a fresh full-space solve and computes the
lowest-subspace singular-overlap fidelity. One extra exact state supplies the gap
at the requested window boundary. If that gap is unresolved, the two-dimensional
comparison cuts a degenerate multiplet and its fidelity is basis-dependent;
extend the physical state window before interpreting it. Full Ritz residuals
are reported separately from energy errors.

Times are medians of three repetitions after a warm-up, with one BLAS thread.
The offline time includes
all training solves and reduced-basis construction. Both exact and RB query
times cover the same four-point scan and requested states. The RB route
also constructs full vectors and computes the full residual using cached HqQ;
it retains full-space O(n r nev) work. Common model/basis/affine assembly is
excluded from both alternatives, as are the independent holdout validation
solves. Warm-up costs are excluded, so these are steady-state costs.
For this small experiment the expected absolute full-residual scales are 1e-8
for DQCP and 1e-10 for O5. They are recorded alongside measured residuals, not
used as a universal physics tolerance for other sizes or observables.

The estimated number of additional queries required to repay offline work is
`ceil(offline_seconds / (exact_seconds_per_point - rb_seconds_per_point))`.
When the measured query saving is nonpositive, no break-even is claimed.
The reported rank and full-rank flag identify tiny sectors whose snapshot span
has exhausted the original space. Exactness in such a space demonstrates
algebraic consistency, not a useful dimension reduction.

This is a reproducible small-size experiment, not a production benchmark.
Only the chosen sector and low states are tested. No conclusion about all
low-lying sectors, K/OPE target-window completeness, operator normalization,
or finite-size convergence follows from a small RB residual or holdout error.

The local 2026-09-14 run used Julia 1.11.7, four Julia threads and one BLAS
thread, with the corrected O5 sparse importer, after the other heavy benchmark
finished. Its median timings and holdout results are:

| Quantity | DQCP N=6 | O5 N=4 |
|---|---:|---:|
| Reduced/full dimension | 12/75 | 13/78 |
| Requested states | 2 | 3 |
| Maximum holdout energy error | 1.60e-14 | 5.27e-16 |
| Maximum absolute Ritz residual | 5.86e-9 | 3.40e-15 |
| Expected absolute residual scale | 1e-8 | 1e-10 |
| Minimum subspace fidelity | 0.9999999999999969 | 0.9999999999999991 |
| Minimum exact boundary gap | 2.887 | 0.01669 |
| Offline seconds | 0.07301 | 0.006395 |
| Exact seconds/query | 0.02286 | 0.001755 |
| RB seconds/query, including full residual | 0.00001435 | 0.00004433 |
| Estimated additional queries to repay offline | 4 | 4 |

Neither sector exhausted its full dimension. These tiny dense-oracle comparisons
are particularly sensitive to action materialization and library overhead; the
ratios are not transferable to optimized large iterative solves. The DQCP exact
route rebuilds a tiny dense Hamiltonian from its action at each query, so its
large query ratio should not be quoted as a general eigensolver acceleration.
The O5 RB scan samples ranged from 0.0001734 to 0.0001830 seconds. The TOML
retains every repetition and identifies the median as the summary statistic.
