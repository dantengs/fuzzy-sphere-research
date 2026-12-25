# Ordinary O(5) Fitzpatrick continuation — execution checkpoint

User approved implementation of the 2026-09-04 plan. Model: six internal
fermion states, Ne=Norb, ordinary O(5) Wilson–Fisher, NOT DQCP.

## Scope and isolation

- Worktree: `.fitzpatrick-worktree`, branch `codex/o5-fitzpatrick-improvement`,
  initial HEAD `e5b7636`. Main DQCP checkout and its uncommitted changes untouched.
- Regression point: U=0.197, h=-0.0985. Historical stress=3 baselines:
  N6/N7 48/48/64; N8 48/48/96; historical threshold 0.8.
- CLI production convention: current=2; stress=3 remains explicit regression.
- Do not launch N9 until regression/cutoff and resumable-input gates pass.
  N10 additionally needs a candidate region and measured N9 resource usage.
- No extrapolation or final primary claim from generator-fit acceptance alone.

## Implemented, under validation

- Lazy observable matrices; H, L2, C2 materialized one at a time.
- Full-state per-sector eigencache with canonical basis amplitudes, identity,
  native version/source hashes, residual checks and atomic completion markers.
- Independent sector-cache stage and cache-only point reconstruction.
- Full current normalization, finite scalar window coverage, no forced
  below-threshold modes, energy-origin-invariant invariance diagnostic.
- Descendant-candidate overlap and dimensionless energy variances.
- Atomic summary/per-state CSV and fixed-generator small projection matrices.
  These matrices are NOT yet a complete candidate-generator/OPE refit bundle.
- Independent Python regression/cutoff audit; 19 unit tests passed initially.

## Local validation findings (updated around 21:10 CST)

- Runtime Julia 1.10.12 / FuzzifiED 1.3.0 verified.
- Module import/CLI parsing passed.
- Fixed OpMat multiplication requiring a concrete vector, not SubArray.
- Real N6 eigencache rejection exposed nonorthogonal native degenerate states
  (measured raw maximum overlap 0.398). Added within-energy-cluster SVD and
  L2/C2 resolution via matrix-free actions, then recomputed H/label residuals.
  Never mix distinct-energy clusters or loosen the orthogonality gate.
- Corrected N6 stress regression: lambda_Sprime=0.01136759974305613,
  Delta_Sprime=3.5096661005499508, max overlap=1.544e-11,
  max H/L2/C2 residuals=4.19e-9/7.72e-7/3.40e-7; 87 clusters resolved.
- Initial current finite-window N6 diagnostic: Delta_phi=0.4932653453,
  Delta_S=1.4578524913, Delta_T2=1.1488375816, Delta_stress=2.806095753,
  lambda_Sprime=0.0113702550, Delta_Sprime=3.282879329.
  The second vector mode is a level-two descendant candidate (overlap 0.9696).
  These are finite-size diagnostics, not accepted CFT/critical-point results.
- Python audit 29 tests and independent Julia algebra/publication 65 tests pass.
  Cache suite 787 passes; resolver special suite 213627 assertions passed,
  including rank/cross-cluster rejection and mixed L2/C2 resolution.
- Mixed cold/cache diagnostics exposed NamedTuple schema/order heterogeneity;
  collection is now explicitly Vector{NamedTuple}. Complete N6 integration
  passed 20/20 tests after this fix; seven cache-only hits, zero eigensolve time.
- N6 finite-window current coarse 48/48/64 vs fine 64/64/96 scalar audit passes.
  Both local-validation flags true. Lambda_Sprime differs by 5.2e-15.
  This comparison does not establish physical primary identity or a critical point.
- Final historical-regression and cutoff audits passed after legacy provenance
  compatibility and modern build identity checks were added. Missing historical
  identifiers are explicitly recorded, never reconstructed as known values.
- Full run outputs: workspace `.fitzpatrick-artifacts/n6_integration_v2/`.
  Reproduce with `validate_o5_fitzpatrick_resume.jl FRESH_OUTPUT_ROOT CACHE_ROOT`.
- No cluster job submitted at this checkpoint.

## Cluster, last read-only check

`ResearchCluster` SSH is available via approved real ssh. Shared runtime/depot:
`/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829`.
2026-09-04 evening: DQCP job 68 running on AMD0; AMD1/2/3 idle.
AMD4 excluded for user use. Intel idle. Existing jobs are not to be modified.
Use immutable code snapshots and unique new result roots; preserve all old data.

## Next steps

1. Resolve real-spectrum orthogonality, rerun cache tests and N6 stress regression.
2. Test cache reload and current finite-window coarse/deeper calculation locally.
3. Independent review, then immutable commit/deploy N6–8 qualification on AMD2/3.
4. Evaluate cutoffs/threshold platform and near-null descendants before widening
   couplings or N. Complete candidate-operator/OPE small-matrix persistence.

Subagents: Aquinas handles eigencache; Boyle handles independent audit/tests.

## N10 coarse cache-only point checkpoint (prepared locally)

The all-sector N10 merged cache at `n10scale_f7e1013_merge/mergedcache` now
has a separate, unreleased point-only launch path.  It pins the immutable
numerical snapshot `fitz_f7e1013`, reads that cache directly, and creates
content-addressed deployment/control/output roots only on a real submission.
It requests exactly one exclusive 48-core, 1200-GiB, 36-hour `7day` job on
`xeon8488c-1536-0`; no fine path, AMD placement, or automatic follow-up exists.
Both `--dry-run` and remote `--test-only` modes make no remote writes.  A real
job remains invalid unless the mandatory cache-only point gate passes; all
receipts retain `physical_accepted=false`.  This checkpoint is local-only: no
deployment root or Slurm job has been created by this preparation.
