# Prospective coupling grid for finite-shell energy extraction

Separate unfrozen study. No grid execution, benchmark or change to the
small or N3 single-point studies. Require independent acceptance and
complete reporting of both single-point studies, a new authorization,
independent ED agreement, new reviewed code and a joint grid freeze.
Pass only eligibility to clean designers. No earlier observations enter
this design or serve as grid points.

## Independent variables and scale

Retain half filling and the same ordered unlike-flavor projectors at
J=n−1,n−2. Write H=−h F+V0 P0+V1 P1 where F flips flavors and the P
symbols denote the many-body sums of the two pair projectors in order.
For V0>0 choose units V0. Scan x=h/V0 and y=V1/V0. Use V0=9.5 in code.
Every shell rebuilds its own normalized projectors and signed HS factors.
This removes only a common positive scale. Never retune the field or
subtract a fitted additive offset to match an energy.

If all three coefficients multiply by a>0, divide beta and dt by a,
keep step counts, histories and distributional conventions fixed, and
scale H,K, energies, gaps, absolute energy tolerances and energy SEs by a.
Multiply a covariance entry by one a per energy-valued axis. G, phases,
relative thresholds, beta V0, dt V0 and ratios are invariant. For
certification convert back to the V0=9.5 convention first, including
residual and mixed-unit checks. An additive constant would also change
absolute G and K and is outside this equivalence.

## Initial design

Use all nine combinations in row-major order, h outermost. The entries
are prospective inputs, not observations.

| h / V1 | 1.8 | 2.0 | 2.2 |
|---|---|---|---|
| 2.844 | 0 | 1 | 2 |
| 3.160 | 3 | 4 | 5 |
| 3.476 | 6 | 7 | 8 |

Symmetric ten-percent offsets support centered slopes, curvature and a
mixed contrast with no extrapolation. Use n=2 and 3, the least expensive
adjacent complete shells with common angular/parity labels and a change
in pair geometry. Even/odd effects are confounded with size here. No
infinite-size fit. Each point and size gets its own complete ordered
basis and ED census from the corresponding single-point contract,
generalized only for these couplings. Report every representative and
magnetic multiplicity, including N3-only levels.

For calibration run the entire table on both sizes. Reserve independent
validation runs at the center and at most one distinct locked candidate
on both sizes. If no candidate qualifies, retain center validation only.
Use fresh PCG64 seed lists [2026122404, split, n, point, grid, stream]
with split 0 calibration or 1 validation and zero-based time grid and
stream. No common draws across cells, sizes or splits. Retain the
respective single-point draw layouts, four (beta,dt) settings, primary
(.04,.0025), eight streams, 64 blocks of 512 pairs, all basis, phase,
matrix, rank, precision, deterministic and refinement checks in original
units. This is 18 calibration and at most four validation MC campaigns.
At 1,048,576 half-pairs per campaign, allow at most 22 such workloads.
Using 12 and 24 h provisional single-CPU caps by size gives at most 396
MC CPU-hours excluding independent ED, preflight and audit. Require
allocated nonphysical capacity checks and a fresh resource freeze.
Parallelize isolated cells only, one thread per job. Preserve same-node
replay per cell, pinned runtime, separate keys, paths, private capture,
receipts and immutable failed attempts on epyc9755. No adaptive extension.

## What the table should show

1. Absolute eigenenergies E in Hamiltonian units and E/V0, sorted within
   label, with all primary and check-grid results. Report sector and
   ordinal, never match across an unresolved crossing by eye.
2. Within each size identify the global lowest representative from the
   complete central spectrum. Require the same unique ground identity in
   all deletions, stream solves and time grids, and separation from all
   competitors above max(1e−10,4 times the sum of both SEs). Magnetic
   copies count once. Otherwise retain energies and mark ground-dependent
   quantities unresolved. Compute g_i=E_i−E_ground and g_i/V0.
3. For comparable shape summaries require the ground to be L0+ ordinal
   0 and use d=g(L0−,0). Require d positive in all replicates and
   d>max(1e−10,4 SE_d) centrally. No substitute anchor. Show g_i/d
   for every supported label. These dimensionless ratios need no
   velocity. Report the two common nontrivial ratios for (L0+,1) and
   (L1−,0) as the preselected calibration features.
4. CFT scaling dimensions need independent evidence for a critical
   relativistic continuum and identified states on the sphere. Only then
   could g_i=(v/R) Delta_i plus controlled finite-size corrections
   support inference. Require a separately justified radius and velocity
   or an independently identified normalization operator. A putative
   stress tensor needs conserved-current or Ward-identity evidence,
   descendant spacings and consistent size evolution. L=2 alone cannot
   fix the normalization. In a later validated 2+1-dimensional conformal
   study one could test Delta_i=3 g_i/g_T after those checks. In this
   grid mark the dimension column unavailable and plot ratio trends.
   No small-shell primary assignments or critical-coupling claim.

Recompute gaps, ratios and all contrasts inside joint delete-one-block
replicates, preserving cross-sector correlations. Publish central values,
jackknife bias and SE, labeled covariance and stream dispersion. For
functions of independent cells delete blocks in one cell at a time
holding others central and sum the cell-specific jackknife covariances
and biases. For each observable give cell tables, both axial centered
differences divided by twice the corresponding spacing in x or y,
second differences divided by spacing squared, and corner mixed
difference (++, -- positive, +-, -+ negative) divided by 4 dx dy.
Retain both time-step changes and fine-beta drift separately from
statistical errors. Missing operands leave a contrast unavailable.
No smoothing, interpolation, familywise significance or dropped points.

## Calibration and validation firewall

Use calibration MC only. Lock the complete table, availability masks,
contrasts and proposed candidate before access to any ED comparisons
or validation data. Require all 18 calibration MC campaigns to satisfy
their MC-only checks and both common features to be resolved throughout.
Otherwise report trends and no candidate. At each point form the
two-component size difference of primary feature vectors and score by
its unweighted squared Euclidean norm. This measures finite-shell shape
drift only. Report score covariance and the local two-feature Jacobian
from centered slopes of the size-averaged features. Report both singular
values and their deletion uncertainty. Treat a smaller singular value
no greater than four SE as insufficient local identification.

Lock a point for replication only for a unique minimum with
score improvements over every other point greater than four SE of each
difference and a resolved Jacobian. On this first 3 by 3 grid only the
center is interior. Replicate a qualifying boundary minimum as a trend
check only. It cannot establish a bracketed optimum. Any grid shift
requires a separately frozen extension, fresh streams and a new validation
split. Do not reuse this grid's validation draws for that extension.

The independent custodian verifies all cells against separately locked ED
after MC choices are immutable. Keep validation predictions and ED sealed
until both splits are locked. For the reserved center require complete
single-point acceptance on both sizes and absolute validation minus
calibration differences for both features and the drift score within
four independent combined SE. Apply the same rule to the distinct
replication point when selected. Failed ED, instability, missing
coverage or validation disagreement vetoes advancement. Publish every
failed point, computable level, uncertainty and withheld comparison after
authorized release. Never replace a failed point or reselect using ED.

Escalation to further sizes or more couplings requires separate approval,
fresh prospective precision and cost analysis, independent source review
and freeze. Test parity effects with multiple sizes per parity before
interpreting size trends. Agreement here establishes at most reproducible
finite-shell extraction and a local calibration diagnostic.
