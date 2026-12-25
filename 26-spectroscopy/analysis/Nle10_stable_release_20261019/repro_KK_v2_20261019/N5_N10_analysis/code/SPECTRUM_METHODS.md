# Raw spectrum, conditional identities and continuum diagnostics

`spectrum.py` reads accepted `inputs/N*/spectrum.tsv`, `parity.csv`,
`parity_kk.csv`, `kk_projected_states.csv`, `kk_channel_coverage.csv` and
`coverage_run.toml`. It does not modify inputs or run diagonalization. The
manifest records every file's SHA-256. `build_spectrum` accepts explicit sizes,
fit sizes, reference windows, analysis cut, stability width and numerical
tolerances, so new accepted finite-size data can use the same procedure.

## Raw states and physical copies

The `parity.csv` **block** window contains one row for each saved raw spectrum
row at every accepted N=5,...,10; the target window is not a second independent
spectrum. Join by exact `(sA,sB,L,X)`, integer Casimir and energy agreement
within `1e-8`, requiring a unique parity row. The output preserves the explicit
block index, raw table row, true parity expectation/residual, H and C2
residuals, sector dimension and numerical convergence metadata.

Copies across SU(2)xSU(2) subgroup blocks collapse only at the same C2, L and
**measured physical P**, with energy spread at most `1e-8`. A repeated state
within the same subgroup block is flagged as unresolved multiplicity and
excluded from common tracks. Raw energies remain canonical saved energies;
projected KK energies are never substituted. All raw levels are exported,
including those above the common-track analysis cut. Casimir equality alone
does not identify a unique SO(5) irrep: all tensor B2[a;b] irreps with the same
Casimir are enumerated, and ambiguous representations are explicitly marked.

The dimensionless energy is `Delta=2(E-E0)/(EJ-E0)`, with the lowest
`C2=0,L=0,P=+1` vacuum and lowest `C2=3,L=1,P=+1` current. This reproduces all
accepted parity-file Deltas exactly. Current Delta=2 is imposed by
normalization. The stress candidate's Delta is within `7.3e-6` of 3 along
the supplied tuned-g sequence; this is a calibration check, not independent
proof of an exact stress identity. Vacuum/current/stress are excluded from
independent stable-spectrum counts.

## Common tracks and identity evidence

A track key fixes `(integer C2,L,true P,energy rank)`. Across N it remains an
energy-order **hypothesis**, because cross-size wavefunction overlaps are not
available. No nearest-energy continuation or rank-to-KK-mode substitution is
performed. The strict main intersection requires all N=5,...,10 and maximum
Delta <=6.6. A separate N=6,...,10 intersection preserves candidates absent
from the strict set. Individual missing/out-of-cut/quality reasons are saved.

The local visually verified Table VI inventory of arXiv:2306.16435 (PDF p.16)
contains 129 rows: 23 P, 76 D and 30 blank P/D cells including the vacuum.
Its labels transfer only when the **current** N10 raw level has the same
C2,L,true P and energy rank and reproduces the printed Delta within
`0.000500001`. All 129 current levels pass the printed-number check. The
published 91-dimensional primary has C2=20, which admits another tensor
irrep, so its P assignment remains blocked pending representation evidence.
Thus 98 published P/D labels transfer, with the cross-N rank condition still
explicit. Blank paper cells remain unassigned. The <=5.5 paper-reference
subset is exported separately without dropping stable raw tracks above 5.5.

Published D labels are evidence for a descendant assignment at N10, not a new
generator-based family certificate. Parent fields remain blank because this
pipeline has no explicit parent-to-state conformal-generator links. Neither
level spacing nor a small projected K2 creates a new primary/descendant
classification. In particular, the physical parity convention in these
inputs must not be replaced by a conjectured `(-1)^level` parity rule.

## Exact KK links for OPE joins

`kk_to_spectrum.csv` preserves **all four thresholds**. The full key is
`(N,sector,L,C2,mode,threshold)`, with `label=kk_C2_{C2}_m{mode}`. OPE workflows
using threshold 0.25 must filter that column before joining because projected
mode numbers can change with threshold.

The KK parity and projected catalogs are first checked against one another.
A raw link is exported only for `sigmaE<=1e-8`, resolved projected true P,
and a unique same-subgroup raw state at identical C2,L,P with energy agreement
within `1e-8`, without unresolved raw multiplicity. All mixtures remain
unlinked, including those whose projected expectation energy happens to be
near a raw eigenvalue. Coverage status, excluded source IDs, missing L and
the original projected K2 and sigmaE remain separate diagnostics. Even a pure
coincidence with complete saved K action is evidence in a finite saved
window, not a conformal-family proof.

`raw_state_catalog.csv` supports direct cached-response joins using explicit
`N,sector,L,index` (where index is the parity block index). It includes raw
C2,P,energy,Delta,track_id,paper_PD,paper_id and every provenance/residual
field. `kk_to_spectrum.csv` supports pure projected-source links without
conflating mixed modes with raw states.

## Fits, errors and the stability gate

The unweighted main fit is `a+b/N` on N=6,...,10. The intercept SE follows
ordinary least squares with residual variance `RSS/(number of points-number
of parameters)`. Reference linear windows are N=5,...,9 and N=7,...,10,
using at least four actually available eligible sizes. The displayed main
error is

`err_main = hypot(intercept_SE, max_reference_linear_window_intercept_shift)`.

An all-requested-size fit audits inclusion of N5. Quadratic `a+b/N+c/N^2`
and alternative `a+b/sqrt(N)` fits use the same admissible windows, always
retaining at least one residual degree of freedom. Their intercepts and
shifts are separately exported. The full model/window envelope is the
minimum and maximum of all those intercepts. Width <=0.1 defines numerical
stability. A linear-window-only flag is also preserved to show exactly which
tracks are sensitive to changing the asymptotic model. Neither the displayed
error nor any envelope is a statistical confidence interval.

`stable_numerical.csv` keeps every strict numerical survivor; `stable.csv`
requires additional published P/D or core-anchor evidence. These are
conditional tracks, not certified identical continuum eigenoperators.
`stable_supplement.csv` keeps identity-supported N6..10-only survivors.
`catalog.csv`, `core_spectrum.csv` and `common_tracks.csv` retain unstable
core/published candidates so the model-stability gate does not hide them.
