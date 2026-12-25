# Critical-Point Tuning

Read this reference when scanning microscopic couplings, choosing a
pseudocritical point, extending a coupling grid, or separating calibration
targets from predictions. Do not use it to extrapolate a finished N sequence;
use [finite-size-extrapolation.md](finite-size-extrapolation.md).

Applies U1, U4 and U9.

## Separate three questions

1. Does one finite-size point satisfy selected CFT relations?
2. Which common-coupling branch is stable as N changes?
3. What continuum value follows after branch, cutoff and scale audits?

Do not answer all three with one minimum. A score containing bootstrap,
Monte Carlo or known primary dimensions is target-assisted calibration; those
targets are not independent predictions. A protected-only score avoids
unprotected targets, but protected relations can also favor a Gaussian or
otherwise unintended conformal branch.

## Define the selection rule first

For every cost declare:

```text
scope_id
required_states_and_identification_rules
raw_gaps_or_matrix_elements
scale_fit
targets_and_their_source
weights
missing_or_ambiguous_state_policy
branch_constraints
grid_boundary_policy
accepted_status
```

Reject incomplete points. Do not silently fall back to a different cost under
the same label.

If fitting one scale to protected gaps, output the raw gaps, fitted scale,
residual vector, rank and cost. Protected quantities used in the scale are
calibration inputs.

## Follow an interacting branch

Evaluate adjacent sizes at the same coupling points. Compare protected-scale
primary dimensions or other target-independent diagnostics with a symmetric
relative change, for example

[
r_i(N,N')=
\frac{2[\Delta_i(N')-\Delta_i(N)]}
{|\Delta_i(N)|+|\Delta_i(N')|}.
]

Rank points only after requiring:

- same model scope, normalization and cutoff contract;
- same exact sector labels and state-selection rule;
- accepted H/symmetry residuals and no hidden selected-rank change;
- locally continuous dimensions or subspace fingerprints;
- explicit ambiguity at level crossings.

Cross-size stability alone can still prefer the wrong conformal branch. Use
spectral/phase information to restrict the search to the intended branch.

## Adaptive common-grid protocol

- Start with a common coarse grid for at least two adjacent sizes.
- If the selected point touches a boundary, extend in that direction and keep
  an overlapping row/column as a numerical anchor.
- If the valley is diagonal, extend both couplings with overlapping patches.
- Recompute with all available adjacent-size pairs; a two-size valley may be
  pseudostable.
- Use a fine grid only after the high-N common grid brackets the candidate.
- Preserve every parent patch, coordinate and boundary flag.

Moving an old corner to the middle of a new plot does not make it an interior
minimum. If resources prevent bracketing, report a provisional direction or
diagnostic point rather than an error bar.

Grid labels such as 3x3 or 5x5 count coupling points, not spatial sites.
Choose step sizes from measured curvature and numerical resolution.

## Fixed versus running couplings

Keep distinct datasets for:

- one fixed Hamiltonian evaluated at several N;
- size-by-size pseudocritical couplings;
- common-grid adjacent-size selection;
- target-assisted reproduction.

Do not append a high-N result at an old coupling to a newly tuned running
sequence without labelling it a fixed-coupling scale anchor.

## Submission boundary

Designing or dry-running a grid is read-only work. A production scan is a
compute mutation. Before submission, display the exact sizes, coupling
points, cutoffs, solver settings, resources, immutable source/runtime,
result root, resume mode and expected task count. Proceed only under the
current project/user authorization; a new large batch, high-memory class or
uncertain envelope requires explicit review.

## Acceptance report

Report separately:

- protected-only score and exact targets it uses;
- adjacent-size stability score and observables;
- target-assisted score;
- branch evidence and unresolved crossings;
- boundary/interior status on the highest-size common grid;
- running couplings with N;
- cutoff, scale, size-window and fit-model sensitivity.

Do not describe “no unprotected-primary targets” as “target-free” if exact
protected dimensions are part of the cost.
