# Fixed-N SO(5) coupling scan (experimental)

`scripts/run_so5_g_scan.jl` reuses one construction of the segment spaces,
reduced segment operators, coupled spaces, composite 9j geometry, and global
SO(5) Casimir for all supplied `g` values. Zhou's Hamiltonian is represented
by concatenated density and pairing channels. At every point only the
composite channel coefficient vector is set to
`[coeff(Hnn); -g*coeff(Hpair)]`; eigenstates are solved again.

The pinned upstream source archive and original N=10 example are unchanged.
The scan requires the same pinned FuzzifiED 2.0.1 Julia environment.
Its Casimir uses the parity-dependent inter-segment density coefficient
validated in `SO5_C2_PHASE_AUDIT.md`; the original even-N coefficient does
not commute with the Hamiltonian and cannot classify SO(5) states.

```bash
julia --project=/path/to/FuzzifiED.jl \
  scripts/run_so5_g_scan.jl scripts/so5_g_scan_example.toml output.toml
```

For the paper stress anchor, use `mode = "paper_stress"` and either
`g_values = [0.90, 0.9437, 0.98]` or `g_bracket = [0.90, 0.98]`.
The objective is the signed physical condition

`F(g) = 2*(E_T-E_0)/(E_J-E_0) - 3`.

With a bracket, bisection needs opposite signs at the endpoints and stops at
`g_tolerance` or `max_evals`; `best_evaluated_g` is the computed point with
smallest `abs(F)`. The paper's `g=0.9437` is a validation point, not an input
that forces the answer. Raw energies are used. The original example's
display rescaling by `E_T-E_0` is not used as a fitting target.

Every completed `g` point is written atomically into a shared cache at
`so5_g_point_cache/PHYSICS_FINGERPRINT/` beside the output file. A physics
fingerprint binds `N`, target labels, objective and fit weights, solver
settings, Julia version, scan source, phase correction, and the loaded
FuzzifiED source. A separate plan fingerprint binds the requested `g` list
or bracket and search controls. A new plan with the same physics and source
can therefore reuse identical, validated `g` points. Give the new plan a
**new output path** so the prior plan's result remains intact; using the old
path with a changed plan is rejected. If outputs live in different folders,
set the same `point_cache_root` in both configs to share the cache.

A completed output returns without rebuilding the fixed-N geometry. A
partially completed or new plan rebuilds that geometry once, then skips
cached points and computes missing `g` values. The output reports
`restored_point_count` and `new_point_count`. Eigenvectors and scan-order
overlaps are excluded from reusable point files; overlap at a reused point
or across a restart is explicitly unavailable.

If a target cannot be found within `max_nev`, if the solver returns fewer
states than requested, or if the last returned energy gap does not close the
boundary cluster, the run stops. It retains completed points plus
`status="failed"`, the failed block, its raw solved energies, C2 expectations,
residuals, requested and returned state counts, and boundary gap. No best
coupling is returned in this case. Increase `max_nev` based on the raw
coverage evidence. The separate N=10 production runner handles its own
cross-job spectrum resume.

The default representative labels are ground `(L,sA,sB,C2)=(0,0,0,0)`,
current `(1,0,1,3)`, and stress `(2,0,0,0)`. These labels must pass the
pinned-code C2 eigenstate test and the chosen solved energy window; the
subgroup labels alone do not imply an SO(5) irrep. A missing or edge-of-window
target is an error with the raw energies and C2 diagnostics, never an
alternative physical objective. Increase `max_nev` if the requested state
is above the current window.

The `ground` target is the lowest C2=0 state in its specified `(0,0,L=0)`
block; the scan does not by itself prove it is below all other 17 blocks.
Within a C2 label, `rank` selects by energy at each `g`. Overlap with the
previously *evaluated* point is only a warning about possible branch switching;
bracket and golden-section calls are not monotone in `g`. These constraints
and the untested N=10 target coverage keep the scan **experimental**.

`mode = "weighted_spectrum"` accepts a physical spectrum fit with entries
such as the committed `scripts/so5_g_scan_fit_example.toml`:

```toml
N = 6
mode = "weighted_spectrum"
g_bracket = [0.8, 1.1]
max_evals = 12
g_tolerance = 1e-4
nev = 10
max_nev = 48

[[fit_targets]]
name = "stress"
l = 2
sa = 0
sb = 0
c2 = 0.0
rank = 1
delta = 3.0
weight = 1.0
```

Here every fitted level has `Delta_i=2*(E_i-E_0)/(E_J-E_0)`, and the minimized
objective is the weighted root mean square of `Delta_i-delta_i`. The ground
and current levels are always included to define the energy scale. The
numerical `||H psi-E psi||` and `||C2 psi-c psi||` are correctness gates, not
physical objectives for selecting `g`. The result contains raw energies,
C2 values, their residuals, energy-window diagnostics, and overlap with the
previous evaluated point. Low overlap warns of a possible state crossing or
changed eigenvector within a near-degenerate subspace; it does not silently
relabel a state.

The independent `scripts/check_so5_g_scan_small.jl` compares affine updating
against direct rebuilding of the pinned Hamiltonian at N=4 and N=6, two g
values, using both random-vector actions and target eigenvalues/C2 labels.
No N=10 Slurm job is launched by this scan package.

The scan includes the byte-identical, separately validated row-cache helper
from branch `codex/zhou-seg-cache` (commit `ed2a814`, SHA-256
`95f6b8cfc335ea05307e73126b73d5c6476f70214369aab338b8fb3e65a206b2`).
It reuses exact segment-operator rows across `(sA,sB)` pairs and remains
bounded to 256 MiB by default. Set `segment_cache_mib = 0` in the config for
the original direct builder. The output records `builds`, `hits`, evictions,
and peak cache retention. The helper itself passed N=3/N=4 full-matrix tests
in its source branch. The combined scan path passed the N=4/N=6 cache-on/off
regression in cluster-example Job 2862. Its N=10 time and process-memory benefit
are unmeasured.

## Small-size acceptance

cluster-example job 2854 compared N=4 and N=6 at `g=0.90` and `0.9437`, for
ground, current, and stress labels (12 target records). The maximum relative
Hamiltonian action difference from a full direct source rebuild was
`2.944e-16`; maximum absolute target-energy difference `1.954e-14`;
maximum C2-label difference `3.997e-15`; maximum H and C2 eigenstate
residuals `3.608e-15` and `1.059e-13`. The result is saved in
`results/g_scan_diagnostics/check-small-2854.toml`.

Job 2856 exercised the CLI: the N=6 stress objective gave `F(0.90)=-0.01722105`,
`F(0.9437)=-0.03554134`, and `F(0.98)=-0.04988771`; the N=4 weighted
spectrum fit completed six golden-section points with best sampled
`g=0.87917960675`. These are small-size software checks, not N=10 coupling
estimates. Job 2858 exercised bisection (seven N=4 points, best sampled
`g=0.8890625`) and a deliberate `max_nev=2` coverage failure. The latter
wrote a failed-status TOML with the L=2 block's two raw energies, C2 values,
and residuals. All outputs are in `results/g_scan_diagnostics/`.

`scripts/test_so5_g_resume_n4.jl` is the N=4 restart regression for the
per-point checkpoint protocol: it intentionally interrupts after the first
saved point, resumes, verifies that the first point's bytes were not replaced,
compares with a clean run, rejects a changed plan at the same output path,
and checks raw coverage on an insufficient energy window. User approval for
the exact revised files and cluster-example smoke directory was obtained before
uploading. The first run, Job 2863, caught a nested-scope variable collision
in progress writing: the `record` dictionary shadowed `record(g)`. The
focused three-line rename was committed as `8ddccfe`; Job 2864 then passed
interruption/resume, fingerprint rejection, and raw coverage. The old loaded
script was preserved on cluster-example before replacement. Raw Job
2862/2863/2864 receipts are in `results/g_scan_v003_2862_2863/` on the
integration branch.

The test now also covers a two-point grid extended to three points, then a
bracket search sharing the same physical point cache, while checking that
old output bytes stay unchanged and restored/new point counts are correct.
cluster-example Job 2865 passed this changed-plan acceptance: the three-point
grid restored two old points and computed one new point; the bracket plan
restored two and computed two. It also passed the interruption, wrong-plan
same-output rejection, changed physics rejection, and raw coverage gates.
Its stdout/stderr are in `results/g_scan_v003_2862_2863/`. This establishes
safe small-N reuse, not N=10 target coverage or a production N=10 scan.

Job 2862 checked 24 N=4/N=6 target records. At each N, two target pairs
requested eight segment rows; the cache built six and hit twice. Peak
retained cache was 100,064 B at N=4 and 730,624 B at N=6. The largest
relative H action and C2 action differences from direct rebuilding were
`2.013e-16` and `2.727e-16`; largest energy and C2-label absolute
differences were `4.264e-14` and `8.438e-15`. These are small-size gates,
not an N=10 performance result.
