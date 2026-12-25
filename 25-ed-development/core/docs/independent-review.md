# Independent numerical review of the shared core

Date: 2026-09-14. Scope: operators, restarted solver, spectral windows, reduced
and conformal algebra, tracking, and task workspace ownership. This review read
the source and the mathematical requirements directly; it did not use the
implementation author's test conclusions as evidence. Model Hamiltonians and
their physical conventions are reviewed separately.

Fresh reproductions use `test/independent_core.jl`, Julia 1.11.7, four Julia
threads and one BLAS thread, with `--compiled-modules=no --project=.`. The
matrix-free oracle type supplies only `size`, `eltype` and vector `mul!`;
matrix entries are unavailable to the iterative solver. Dense matrices are
constructed independently in the test solely as mathematical oracles.

## Recomputed positive evidence

| Calculation | Result before solver refinements |
|---|---|
| Complex Hermitian, dimension 310, random unitary eigenbasis, threefold ground degeneracy, `maxspace=48`, block width 7 | 151 iterations, 643 actions; maximum eigenvalue error 1.60e-14; maximum absolute residual 9.70e-11; full ground projector and orthonormality checks passed |
| Complex random sparse Hermitian, dimension 333, `maxspace=48`, block width 7 | 105 iterations, 696 actions; maximum eigenvalue error 1.71e-13; maximum absolute residual 7.00e-10 |
| Dimension 300 matrix-free window, ground at -2, sixfold level at 0, cutoff 0.01 | Requests grow from 3 to 6 to 12; all seven states retained, five guards; iterative evidence is correctly labelled `block_residual_only` |
| Rectangular complex operator, independent source/target phases | Target-adjoint/source convention and covariant phase transformation agree with direct multiplication |
| Noncommuting complex H and K², three retained K² modes | Re-diagonalized energies agree with independent restricted-H oracle; reported residuals equal direct full-source-space residuals |
| Twenty concurrent jobs, independent affine workspaces | Maximum action error 1.28e-13 |

The restarted cases necessarily crossed their 48-vector capacity many times;
these are not the existing sub-256 full-space tests. The degenerate projector,
rather than individual arbitrary eigenvector phases, is the decisive check.

## Concrete failures sent to the integrator

1. A real affine action applied to a complex state attempted to store complex
   values in real scratch and threw `InexactError`. The first correction was
   independently rerun: both `apply(H,x)` and `H*x` now agree exactly with the
   real matrix acting on complex `x`.
2. Nested affine actions originally shared inner mutable scratch across jobs.
   The recursive workspace correction initially called `copy` on coefficient
   tuples, which Julia 1.11 does not implement. The independent nested test
   exposed that regression before acceptance.
3. With dimension 310, diagonal energies equally spaced from -5 to 25, and
   exact excited seeds e₂ through e₅, `nev=4` returned those excited states in
   iteration one with **zero residual**, missing the true ground at -5. Fresh
   random vectors were present but convergence checked only the requested Ritz
   prefix before the exploration block converged. This is a real warm-start
   failure; a small residual is not evidence that the lowest branch was found.
4. A real diagonal dimension-300 Hamiltonian with seeds `im * I[:,1:2]` threw
   `InexactError` on insertion into real solver scratch. A phase change of a
   physically valid seed must not invalidate the solver. Splitting real and
   imaginary seed directions is sufficient for real Hamiltonians.

## Energy-offset limitation

For dimension 310 with diagonal energies `range(-5,25) + 1e12`, the original
normalized criterion at `tol=1e-9` accepted iteration one: maximum eigenvalue
error **15.1981**, absolute residual **8.8583**, normalized residual **8.86e-12**.
This obeys the stated normalized tolerance but does not establish excitation
accuracy. An explicit absolute-residual requirement and/or centering the known
identity contribution is needed when energy differences are the observable.
At a 1e12 offset, floating-point subtraction itself also limits attainable
absolute accuracy. No claim of shift-invariant accuracy is supported by these
tests.

## Limits of the evidence

Random starts, extra converged Ritz guards and restarts are useful evidence,
not unconditional multiplicity certification. No production-size throughput,
complete CFT multiplets, OPE normalization, missing target sectors, or
source/target-window independence is established here. In particular,
small K² projection residuals only concern the supplied source space.

## Final rerun after the focused corrections

`test/independent_core.jl` completed successfully with exit code 0. The file
asserts the corrected outcomes, including many exact excited hints, a complex
phase change, nested scratch independence, and a finite absolute residual
requirement. The deliberately permissive 1e12-offset case remains a printed
limitation probe rather than an assertion of physical accuracy.

| Post-fix calculation | Recomputed result |
|---|---|
| Dimension 310 complex restarted solve | 243 iterations, 834 actions; eigenvalue error 1.87e-14; maximum absolute residual 1.29e-13 |
| Dimension 333 random sparse restarted solve | 180 iterations, 835 actions; eigenvalue error 1.74e-13; maximum absolute residual 2.05e-13 |
| Four exact excited seed columns | Ground restored after 178 iterations; maximum absolute residual 1.45e-13 |
| 149 exact excited seed columns, capacity 48 | Ground restored after 195 iterations; eigenvalue error 4.44e-15 |
| Complex-phase excited seeds for real H | Correct lowest eigenvalues; error 1.95e-14 |
| Identity offset 1e6, `atol=1e-6` | 171 iterations; eigenvalue error 7.92e-9; maximum absolute residual 1.97e-8 |
| Nested affine concurrent jobs | Inner scratch arrays are distinct; maximum action error 1.28e-13 |

The exploration-block correction increases action counts in these examples;
that is the measured cost of repairing the demonstrated early-convergence
failure. It should not be reported as a solver speedup.

A separate stronger offset probe, offset 1e8 with `atol=1e-6`, correctly
refused acceptance after 1000 iterations: its best reported normalized
residual was 2.48e-14, corresponding to about 2.48e-6 in raw energy units.
Centering known identity terms remains necessary for such requested accuracy.

One implementation edge case was also sent to the integrator: after increasing
the minimum exploratory block width, subspace capacity must still leave room
to expand that block. `nev=1, blocksize=1, maxspace=3` otherwise fills its whole
capacity immediately. The integrator corrected capacity to at least twice
the exploratory width (capped by full dimension). Default and independently
recomputed results above are unaffected; the final unified suite passes.
