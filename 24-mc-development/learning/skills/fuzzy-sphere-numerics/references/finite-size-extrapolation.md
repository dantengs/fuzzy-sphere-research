# Finite-Size Extrapolation and Claim Limits

Read this reference when fitting or comparing a sequence in N, building
operator trajectories, or joining fuzzy-sphere results to bootstrap data. Do
not extrapolate rows whose model, coupling, scale, cutoff or state identity
contracts differ without an explicit combined model.

Applies U1, U4, U7 and U9.

## Audit the input table

Use one row per finite-size operator copy and include:

```text
scope_id and artifact hashes
N and microscopic couplings/tuning protocol
sector/representation/spin/parity/copy identity
raw or projected status
energy scale and normalization inputs
source/target/anchor/publish cutoffs
solver and residual gates
trajectory hypothesis and confidence
observable value and numerical status
```

Reject or split a sequence when rows mix fixed and running couplings, current
and stress scales, cache schemas, raw and projected operators, or incompatible
state-selection rules.

## Build trajectories conservatively

Match exact model and quantum labels first. Without an overlap/operator/
subspace fingerprint, an energy ordinal is only a provisional hypothesis.
Preserve one-to-many candidates and level-crossing branches. Never choose a
branch because it improves the fit or approaches an external root.

Require at least three distinct N values for a trend fit, but do not confuse
that minimum with paper-grade control. Unfitted, ambiguous and excluded rows
remain in a disposition ledger with a reason.

## Fit the simplest stated model first

A common diagnostic is

[
X(N)=X_\infty+\frac{a}{N}.
]

It is not universally correct. Test sensitivity to:

- minimum included N and leave-one-out fits;
- (1/(N-1)) or the geometry-appropriate radius variable;
- one additional correction term when the design remains identifiable;
- fixed versus size-dependent coupling sequences;
- alternate protected scale conventions;
- raw versus projected state definitions;
- cutoff windows and trajectory branches.

Report numerical rank, singular values/condition, residuals and held-out
predictions. A high-order polynomial on a short N sequence is an ill-
conditioned diagnostic, not added physical information.

## Name uncertainty honestly

Separate:

- solver/residual and precision sensitivity;
- state/cutoff/threshold sensitivity;
- tuning and scale sensitivity;
- trajectory/mixing ambiguity;
- fit-window and ansatz spread.

An envelope over fit forms and leave-one-out choices is model/sensitivity
spread, not a statistical confidence interval. Formal OLS errors may be stored
as algebraic diagnostics but do not cover the other components.

If numerical error bounds are unavailable, record them as unavailable rather
than zero.

## Use protected operators as holdouts

When a protected state did not set the scale/cost, its extrapolated dimension
can diagnose remaining drift. When it did set the scale or tuning objective,
agreement is not independent evidence.

Increasing polynomial order cannot replace larger N, cutoff convergence or a
well-bracketed pseudocritical branch.

## Bootstrap and external comparisons

Join on exact declared quantum numbers and preserve many-to-many compatibility
edges. External roots are comparison data, not trajectory identifiers.
Nearest-root selection is presentation-only and must not set
`operator_identity=confirmed`.

Do not compare an individual fuzzy-sphere OPE coefficient directly with a
mixed/effective bootstrap coefficient until two-point normalization, CG,
phase, component multiplicity and mixing maps are aligned. Scaling dimensions
with the same physical definition can be compared after normalization and
quantum-number checks.

Do not filter external roots by weak OPE magnitude simply to simplify a plot.

## Output statuses

Useful trajectory/fit statuses include:

- `fingerprint_supported`;
- `ordinal_provisional`;
- `branch_ambiguous`;
- `insufficient_sizes`;
- `cutoff_or_scale_incompatible`;
- `fit_diagnostic_only`;
- `continuum_candidate_with_systematics`.

The report must state which rows entered each fit, which were held out, and
why every disposition occurred.

## Required tests

- Reordering input rows does not change fits or trajectory branches.
- A deliberately mixed normalization/coupling sequence is rejected.
- A level crossing preserves both candidate branches.
- Fewer than three sizes cannot produce a headline extrapolation.
- Ill-conditioned quadratic fits are downgraded.
- Many-to-many bootstrap roots remain many-to-many.
- Missing numerical uncertainty remains null/unavailable, not zero.
