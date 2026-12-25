# Critical-Point Tuning and Cross-Size Stability

Read this reference when scanning microscopic couplings, choosing a
pseudocritical point, extending a coupling grid, or deciding whether a result
is independent of bootstrap or Monte Carlo targets.

## Keep three selection questions separate

1. **Does one finite-size spectrum resemble a CFT?** Use exact protected gaps
   and descendant spacings as a conformal diagnostic.
2. **Which point follows the intended interacting branch as size changes?**
   Compare spectra at common couplings across adjacent sizes.
3. **What is the continuum estimate?** Only extrapolate after the branch,
   normalization, cutoffs, and coupling protocol are explicit.

A cost containing external primary dimensions is useful for reproduction or
calibration, but those dimensions are then inputs, not independent
predictions. Preserve that cost as a labelled legacy or target-assisted
diagnostic rather than silently using it to choose a paper-level result.

## Protected-only finite-size score

For the O(5) highest-weight spectrum, a target-free protected score can use

\[
g=(E_T-E_0,\ E_J-E_0,\ E_{\phi,1}-E_\phi,\ E_{S,1}-E_S,
E_{T_2,1}-E_{T_2},\ E_{\phi,2}-E_\phi)
\]

with exact targets

\[
t=(3,2,1,1,1,2).
\]

Fit one scale rather than separately forcing every protected level:

\[
\alpha_{\rm p}=\frac{\sum_i g_i/t_i}{\sum_i(g_i/t_i)^2},\qquad
Q_{\rm p}=\sqrt{\frac{1}{6}\sum_i
\left(\alpha_{\rm p}\frac{g_i}{t_i}-1\right)^2}.
\]

Reject a point if any required state is missing or ambiguously identified; do
not fall back to a different cost under the same selection label. Record at
least `protected_valid`, `alpha_protected`, `cost_protected`, all six raw gaps
and residuals, protected-scale dimensions, and the reason a point was
accepted or rejected.

Exact current, stress, and descendant relations do not uniquely distinguish
the desired Wilson-Fisher-like branch from a Gaussian or other conformal
branch. Therefore a decreasing single-size `Q_protected` is not sufficient
evidence for critical-point tuning. In the O(5) calibration, blindly extending
the single-size minimum ran toward a Gaussian-like region even while the
protected score improved.

## Adjacent-size stability score

Evaluate every size on the same coupling points and use the protected scale
to form primary dimensions. For the diagnostic set

\[
\mathcal O=(\phi,S,T_2,T_4),
\]

define the symmetric relative change for adjacent sizes by

\[
r_i(N,N')=\frac{2[\Delta_i(N')-\Delta_i(N)]}
{|\Delta_i(N)|+|\Delta_i(N')|}.
\]

Rank a common point by the equal-weight RMS over all adjacent-size pairs and
all four observables. This comparison contains no numerical target for a
primary dimension. Use `o5_run/score_protected_stability.py` when it is
available instead of recreating the join and normalization ad hoc.

Cross-size stability can also prefer an unintended conformal branch. Restrict
the search to a spectrally identified, continuous interacting branch. At
minimum, require the same discrete quantum labels and state-selection rule,
accepted Hamiltonian/`L2`/`C2` residuals, no unreported change of selected
rank, and locally continuous protected-scale dimensions. When eigenvectors
are available, compare spectral projectors or subspace overlaps across a
level crossing; otherwise mark the branch assignment ambiguous. Use OPE
subspace invariants as an additional check when they are computed. Do not
minimize the stability score globally without these branch checks.

## Adaptive grid protocol

- Start with a common coarse grid for at least two adjacent sizes.
- If the selected point touches a boundary, extend only the indicated
  direction and retain one overlapping row or column as a numerical anchor.
- When the valley is diagonal, extend both couplings with overlapping patches
  rather than interpreting an axis-wise boundary as a local minimum.
- Recompute the score using all available adjacent sizes. A two-size minimum
  alone can form a pseudostability valley.
- Use a provisional fine grid only when it is useful independently; label it
  provisional until the highest available adjacent-size pair covers it.
- Preserve the coordinates and boundary flags of every parent patch. Moving
  an old corner to the middle of a newly plotted window does not make it an
  interior minimum; the highest-size common grid must bracket it in every
  direction used for the final claim.
- Choose the final fine-grid center only after the high-N crossing is
  interior. If resources prevent another extension, stop at a diagnostic or
  provisional result rather than labelling the unbracketed point paper-level.

In this workflow, `3x3`, `5x5`, or `7x7` denotes the number of microscopic
coupling points, not a spatial lattice. A typical fine panel uses
`U_c + (-2:2)*0.001` and `h_c + (-2:2)*0.0005`, but the steps must be set by
measured curvature and numerical resolution rather than copied universally.

Designing or printing a grid is read-only analysis; submitting it is an
external compute mutation. Before submission, resolve and display the exact
sizes, center and step, state cutoffs, solver settings, resources, immutable
commit/project, result directory, resume mode, and expected number of points.
Proceed only when the user's existing instruction authorizes that production
run; do not infer permission for a broader or more expensive scan from a
request to inspect or diagnose results.

## Paper-level acceptance

Report separately:

- the protected-only conformal score, described as using no external
  unprotected-primary numerical targets rather than as having no targets;
- the adjacent-size stability score and its observables;
- any target-assisted reproduction score;
- whether the selected point is on either grid boundary;
- the running couplings versus `N_orb`;
- sensitivity to the size window, scale convention, and extrapolation model.

Do not describe a fixed-coupling N sequence and a size-by-size pseudocritical
sequence as the same extrapolation. Likewise, a large `N_orb` single point at
an older coupling does not validate the newly tuned branch; label it as a
fixed-coupling scale anchor until recomputed at the running coupling.
