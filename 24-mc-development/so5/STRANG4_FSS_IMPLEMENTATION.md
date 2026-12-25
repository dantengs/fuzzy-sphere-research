# Strang4 and equal-time FSS implementation — 2026-12-05

Implemented and locally verified in Windows-hosted Ubuntu-24.04 WSL. No Slurm jobs were submitted. Existing uncommitted work was retained; no commit or deployment was performed.

## Files changed in this task

| Directory | Modified existing files | Added files |
|---|---|---|
| `so5_sphere_qmc/` | `banded.py`, `afqmc.py`, `mala.py`, `angular.py`, `parallel.py` | `test_strang4_and_fss.py`, `test_fss_observables.py` |
| `cpp_cpu/` | `engine.h`, `engine.cpp`, `sampler.hpp`, `wrapper.py`, `Makefile`, `README.md` | `extended.hpp`, `test_strang4_fss.py` |
| `cluster/` | — | `fss_g_cal_analysis.py`, `run_cpp_fss_calibration.py`, `epyc9755_fss_g_cal.sbatch`, `test_fss_g_cal.py` |
| `scripts/` | — | `benchmark_strang4_fss.py`, `verify_strang4_fss.py` |
| repository root | — | `STRANG4_FSS_IMPLEMENTATION.md` |

Rebuilt local binaries: `cpp_cpu/libdqcp_cpu.so`, `cpp_cpu/libdqcp_cpu_audit.so`. Other pre-existing dirty/untracked files are outside this task's change list. `banded.hpp`, `expm.hpp`, and `measure.hpp` remain reusable unchanged components; the opt-in native implementation is isolated in `extended.hpp`.

Evidence artifacts are under `results/strang4_fss/`: `benchmark.json`, `synthetic_report.json`, `python_tests.json`, `cpp_audit_tests.json`, `cluster_tests.json`, and `highprecision_tests.json`. `local_campaign/` contains the final-schema N4/N5 local shard JSON, exact raw shard archives, checkpoints, merged JSON, manifests, and a projection-gated analysis report. Earlier `smoke/`, `shards/`, `final_smoke/`, and `pilot.json` are intermediate local verification artifacts; use `local_campaign/` for final-schema examples.

## API, ABI and schema

- Python opt-ins: `propagator="strang4"` and `fss_lmax=L`; defaults remain `propagator="joint"`, `fss_lmax=None`. Legacy multipole defaults remain Lmax=2. Public sampling accepts `1 <= L <= N-1`; the campaign now defaults to full Lmax=N-1. Optional `--fss-lmax L` requires L>=1 and clamps to N-1; `--fss-lmax 12` reproduces the previous campaign configuration.
- `Strang4Channels` uses stage order `[0,1,2,3,2,1,0]`, dropping zero-coupling stages. Each retained stage owns N² Gaussian coordinates. Counts are 7N² generally, 2N² at g=0 and 5N² at g=4. The field vector is stage-major, with the existing single-channel orbital order inside each stage. Half-step scales are computed at dt/2; channel 3 uses dt. Every factor uses N×N exponentiation/eigendecomposition; native channel 3 obtains its second block by conjugate transpose.
- pCN uses the exact determinant target. Strang MALA uses drift −x, the exact Gaussian-prior drift, and the complete forward/reverse Gaussian proposal and prior corrections. This is a valid MH kernel, not the full-target Langevin gradient. Exact product-chain Frechet determinant derivatives are independently exposed/tested in Python.
- All **17 original C exports**, original signatures, and the **120-byte `dq_tables`** layout are retained. Five additive exports are `dq_layer_extended`, `dq_measure_fss`, `dq_run_extended`, `dq_run_live_extended`, and `dq_run_live_extended_accum`. The new 40-byte LP64 `dq_extended_config` contains `int propagator, stages, fss_lmax; double dt; const int *stage_channels; const double *fss_bands`. Here propagator is 0/1 and native fss_lmax=−1 disables extended measurements. Legacy eight-column observations remain unchanged; FSS uses a separate output pointer.
- Packed `fss_samples` shape is `[sweeps, chains, 3*(L+1)+1]`: `s_para[0:L+1]`, `s_perp[0:L+1]`, `s_curr[0:L+1]`, `m5_pow4`. M2 is para L=0. All spectra carry 1/N²; therefore **N² s_curr[L=1] equals legacy current_J at tau=0**. The current is sigma_x ⊗ I2 and has identically zero disconnected configuration term. M5⁴ comes from the four Gaussian cumulants, not M2².
- Aggregated results add `fss_lmax`, `fss`, and `fss_chain_means`. Chain exports contain spectra, M2, M5⁴, weights, high/low extended-exponent pairs, and authoritative `exact_dyadic` integer strings/exponents. The integer representation preserves cancellation involving more than two widely separated scales.
- Checkpoint schema remains **5**, shard schema remains **1**. Default metadata/fingerprints are unchanged. Nondefault propagator/FSS metadata must match on resume and shard merge. FSS adds `acc_fss_wy_m/e`, corresponding low pairs, `fss_exact_{weight,wy}_{terms,exponent}`, and `fss_exact_sha256`. Exact positive weights are crosschecked against legacy weights, with an exact count check for unit weights. New integer sums survive batch, checkpoint, and shard boundaries without rounding; C++ sweep loops do not perform Python accumulation.
- Analysis JSON schema is **1**. It records projection eligibility, failed/nonunique fits, bootstrap valid counts, correlated family consensus, window and method/variant spreads, inverse nu, DeltaS=3−inverse nu, DeltaPhi, and a three-point spectroscopy bracket. Resampling uses the same whole-chain indices for every observable and weight. Invalid/missing points form barriers for crossing interpolation. Spline fits are an explicitly documented implementation choice, with fit-window diagnostics.

## Verification

| Original implementation check (before the corrections below) | Result |
|---|---:|
| Complete `so5_sphere_qmc/` discovery | **114 passed, 2 skipped, 0 failures** (116 entries) |
| Complete `cpp_cpu/test_*.py`, `DQCP_AUDIT_NEW=1` | **132 passed, 0 skipped, 0 failures** |
| `cluster/test_fss_g_cal.py` | **12 passed, 0 failures** |
| Final native extended parity after harmonic changes | **6 passed**, allocation audit enabled |

The only final Python skips are the two Torch test modules because Torch is absent from the local WSL environment. All nine high-precision tests were run using the workspace's existing pure-Python mpmath; none remained skipped. Both normal and allocation-audit native libraries compiled with C++17, `-Wall -Wextra -Werror`.

Checks include independent dense-product/J identities for N2–5 and g=0,.95,2,4; disjoint half-step coordinates; analytic MH balance and independent complete-chain acceptance decisions; Fock/Wick/ED parity below 1e−12 for all spectra and M5⁴ at N2–4 including non-Hermitian transition densities; current normalization; deterministic default joint trajectories; exact resume/merge; invalid checkpoint rejection; and native N13/L12 allocation-free sweeps. Exact rational harmonic ladders also pass full Lmax=N−1 at N32/48/64, including simulated Windows `longdouble==float64`. Maximum observed relative band-norm defects were 8.88e−16, 6.66e−16, 8.88e−16 respectively.

## Actual finite-time-step Monte Carlo benchmark

All 18 cases completed locally: N2,3,4 × dt=.025,.05,.10 × joint/strang4, g=1, Theta=.4, 64 independent chains, 256 warmup sweeps and 2048 measured sweeps per chain. Errors are delete-one-independent-chain jackknife errors, using the same finite-Theta ED trial state. These short-projection benchmarks validate sampling/estimators; they do not establish projection convergence for critical calibration.

| N | dt | joint E | strang4 E | ED E |
|---:|---:|---:|---:|---:|
| 3 | .025 | 3.626565 ± .004035 | 3.608998 ± .004848 | 3.615493 |
| 3 | .05 | 3.643643 ± .005588 | 3.612243 ± .004862 | 3.615493 |
| 3 | .10 | 3.645758 ± .005554 | 3.619309 ± .004096 | 3.615493 |
| 4 | .025 | 5.185479 ± .006059 | 5.186003 ± .005354 | 5.186270 |
| 4 | .05 | 5.193995 ± .006408 | 5.180279 ± .006129 | 5.186270 |
| 4 | .10 | 5.227442 ± .008278 | 5.193290 ± .007628 | 5.186270 |

| N | dt | joint M2 | strang4 M2 | ED M2 |
|---:|---:|---:|---:|---:|
| 3 | .025 | 3.556967 ± .002983 | 3.552295 ± .003329 | 3.546093 |
| 3 | .05 | 3.558399 ± .003390 | 3.554572 ± .003791 | 3.546093 |
| 3 | .10 | 3.574027 ± .003803 | 3.549729 ± .003051 | 3.546093 |
| 4 | .025 | 3.509243 ± .002796 | 3.498286 ± .002654 | 3.499527 |
| 4 | .05 | 3.520705 ± .003121 | 3.503948 ± .003216 | 3.499527 |
| 4 | .10 | 3.527863 ± .004209 | 3.494884 ± .003951 | 3.499527 |

Full spectra, fourth moments, ED differences, z scores, seeds, chain exports, acceptance and endpoint-rate diagnostics are in `benchmark.json`. All finest-step Strang extended observables are within 1.95 standard errors of ED. Some coarse-step Strang spectra retain 3–3.85σ discrepancies. Strang energy/M2 convergence powers are statistically unresolved at this precision. Cross-channel Strang removes the leading mixed-channel error, but noncommuting Gaussian HS within each channel can retain an O(dt) effective-Hamiltonian error; these measurements do not establish global second-order convergence or a universal 16× improvement.

## Synthetic FSS acceptance

`synthetic_report.json` uses true `(gc, inverse_nu, DeltaPhi)=(1,.65,.62)` and 200 paired whole-chain bootstrap replicates. The recovered family consensus is:

- gc = **1.002354 ± .001915** statistical; window spread .005865 and interfamily spread .005729 are reported separately.
- inverse nu = **.650217 ± .001086**, DeltaPhi = **.623453 ± .003073**.
- 177/200 consensus draws were valid; this count is explicit, not silently replaced.
- Example spectroscopy bracket: **[.977354, 1.002354, 1.027354]**; it is synthetic, not a physical estimate for the production model.

Six independent synthetic datasets also checked uncertainty calibration: 5/6 gc and 6/6 inverse-nu/DeltaPhi estimates lay within 2.5 reported standard errors; RMS z scores were 1.332, 1.187, and 1.254. This is a finite regression check, not a large-scale coverage certification. Real-space angular truncation, physical projection convergence, within-chain equilibration, and production dt systematics still require campaign data.

## Reproduce locally or rebuild on Linux

From the repository root, in an environment with the repository's NumPy/SciPy/mpmath dependencies and usable OpenBLAS:

```bash
make -C cpp_cpu -j2 libdqcp_cpu.so libdqcp_cpu_audit.so
OPENBLAS_NUM_THREADS=1 python scripts/verify_strang4_fss.py --suite python
OPENBLAS_NUM_THREADS=1 DQCP_AUDIT_NEW=1 python scripts/verify_strang4_fss.py --suite cpp
OPENBLAS_NUM_THREADS=1 python scripts/verify_strang4_fss.py --suite cluster
python scripts/benchmark_strang4_fss.py --chains 64 --sweeps 2048 --warmup 256 --workers 3
```

The actual local interpreter was `/home/researcher/.dqcp_bench_venv/bin/python` in Ubuntu-24.04. Set `DQCP_BLAS=/path/to/libopenblas.so` if automatic OpenBLAS discovery is ambiguous. Rebuild on the destination CPU because the Makefile uses `-march=native`; the local shared objects should not be assumed portable.

Plan generation does not run or submit simulations:

```bash
python cluster/run_cpp_fss_calibration.py --suite fss_pilot --out-dir results/fss_pilot --workers 192 --chains 384 --shard-count 2 --write-plan results/fss_pilot_plan.json
```

Use matching arguments with `--shard-index`, then `--merge-shards`, then `--analyze`. Suites support `fss_smoke`, `fss_ed_verify`, `fss_pilot`, `fss_production` and their short aliases; projection depth is configurable through `--c-theta`, production optionally includes N36, and repeated `--extra-g` values refine the grid with stable unique task IDs. The Slurm template is provided but has not been submitted.

Blind planning/sampling/analysis opens no ED reference. After the chosen sample identities are frozen, `--ed-verify-comparison` explicitly validates an `ed_verify` suite against finite-Theta ED, and `--ed-reference PATH --frozen-tuning REPORT` explicitly compares external references. Preserve the same sampling options so fingerprints match.

## Independent-audit corrections

The conserved-current long-distance correlator excludes the uniform charge and must be negative. Both ED reconstruction and calibration now accept only `C_J(7*pi/9) < 0`, evaluate `-tan(theta/2) C_Jprime/C_J = -tan(theta/2) d ln(-C_J)/dtheta`, and reject zero/positive values. ED reports `non_negative_C_J` on rejection. Ground-state regressions at (N,g)=(4,.95),(5,.90), full Lmax=N-1, check the negative sign, `ok` status, dimension between 1.5 and 2.6, and equality between ED and analysis reconstruction. Synthetic current roots use nonnegative multipole powers and negative long-distance C_J; invalid sign points remain interpolation barriers.

Campaigns default to full Lmax=N-1; the sampling API's legacy defaults remain unchanged. `--fss-lmax` is an explicit positive-integer truncation override and is forwarded in plans. Analysis adds `full_spectrum_all_points`, per-point `full_spectrum`/`fss_lmax`, and a completeness-aware `spectrum_note`. Only projection-eligible points enter the completeness test. Existing truncated campaign data require their original `--fss-lmax 12` when resuming or analyzing, so fingerprints remain consistent.

`R_tilde` retains its collapse, crossings and whole-chain bootstrap as a finite-size diagnostic, but has no consensus vote. The dimensionless family is exactly R_perp and R_iso. A regression forces intermittent R_tilde fit failures and checks that the entire consensus summary is unchanged.

`analyze_calibration(..., collapse_n_min=None)` and CLI `--collapse-n-min` optionally restrict primary collapses and pairwise crossings, including their bootstrap, to N>=cut. RG sliding fits and sensitivity windows retain the full eligible size range; each sensitivity window applies its own N_min. Reports record the cut and its scope. Slurm supplies its allocation-sized worker default only if neither `--workers VALUE` nor `--workers=VALUE` was supplied; explicit plan workers remain part of the sampling fingerprint. A shell regression executes the template against an argument-printing stub for all three cases; it submits no jobs.

Correction verification used workspace-local Windows CPython 3.12.13 with NumPy/SciPy:

- FSS observable and Strang regression modules: **18 passed**, including both ground-state ED regressions.
- Cluster suite: **16 passed, 0 skipped, 0 failures**, including the actual Bash template argument checks; see `results/strang4_fss/corrections_cluster_tests.json`.
- Synthetic report regenerated with 200 paired bootstrap draws: gc=1.0023540653, statistical SE=.0019146589; inverse nu=.6502173029, SE=.0010864858; DeltaPhi=.6234526808, SE=.0030728795; 177/200 valid consensus draws. Small differences from the earlier Linux report include numerical fit acceptance across runtimes.
- The requested WSL allocation-audit rerun was attempted but blocked before Python launched by `Wsl/Service/E_ACCESSDENIED` under the current execution permissions. The earlier 132/132 audit and six extended parity passes above are historical, not rerun evidence for this correction. No native ABI or C++ sources changed. When WSL access is restored, run `OPENBLAS_NUM_THREADS=1 DQCP_AUDIT_NEW=1 python -m unittest cpp_cpu.test_strang4_fss -v` from the repository root with the built audit library.
- The slow 18-case MC benchmark was not rerun or edited. `benchmark.json` SHA-256 remains `91211eb784e5d160bfb266c33d00f6b0ac2bc7f2fd7977f4b79643804bdd5662`. Any historical derived current status in that artifact predates the sign correction; its raw spectra remain unchanged.

Correction files: `so5_sphere_qmc/angular.py`, `so5_sphere_qmc/test_fss_observables.py`, `cluster/fss_g_cal_analysis.py`, `cluster/run_cpp_fss_calibration.py`, `cluster/test_fss_g_cal.py`, `cluster/epyc9755_fss_g_cal.sbatch`, this document, regenerated `results/strang4_fss/synthetic_report.json`, and the correction test evidence. No Slurm jobs were submitted.

## Item 1b: frozen-bracket unequal-time spectroscopy

Added `cluster/run_cpp_bracket_spectroscopy.py`, `cluster/bracket_spectroscopy_analysis.py`, `cluster/epyc9755_bracket_spec.sbatch`, `cluster/analyze_bracket_spec.sbatch`, `cluster/submit_bracket_spec_epyc9755.sh`, `cluster/test_bracket_spectroscopy.py`, `cluster/test_bracket_analysis.py`, `cluster/test_bracket_runner.py`, and `scripts/verify_bracket_spectroscopy.py`. Modified `cpp_cpu/operators.py` (additive `onebody_towers` factory), `cluster/run_cpp_high_rank_spectrum.py` (preset registration and non-sampling metadata exclusion), and `so5_sphere_qmc/parallel.py` (midpoint anisotropy from authoritative exact FSS chain sums). The four legacy preset function bodies are byte-for-byte unchanged. No C++ source, export, ABI struct, checkpoint schema, or protected FSS file changed.

The lightweight preset returns the requested 13 channels when N>=5, with existing minimum-N gates. It excludes PairSingletBlock/PairStress/PairStressGEVP evaluation. Historical tensor_T/t3/t4 spin-raising definitions and normalizations are preserved; the campaign name does not turn these composite operators into bilinears.

Campaign suites are `bracket_smoke`, `bracket_onebody`, `bracket_full`, and `bracket_large`. Production defaults use full Lmax=N-1, dt=.04, Theta rounded to even slices from 2.6 sqrt(N), and eight exact reflection-symmetric anchors. Smoke defaults to Theta=.64 and two anchors. `--c-theta` can override either. Fixed .04 physical lag/anchor grids require an even anchor count; infeasible overrides fail rather than clipping anchors. `--fss-lmax` clamps per N. `--dual-dt --dual-dt-n 12 16` adds matched physical dt/2 insertions only for those sizes; analysis writes separate reports per dt, without asserting a time-step convergence power.

Frozen FSS files are validated and their path, SHA-256, summary and branch are fingerprinted in task provenance. Explicit manual brackets are restricted to smoke or a documented `--local-test-reason`; the production submitter rejects manual/ED modes. Unsharded, checkpoint/resumed and shard/merge paths reuse the existing raw-chain machinery. Per-task/per-shard manifests avoid shared-file writes. Plans pin workers even when the CLI default is used. Submission scripts use 256 cores/240G, descending-N order and one strict afterok dependency covering every production job; analysis uses four cores/32G and preserves sampling workers. Metadata goes to stderr. No jobs were submitted during implementation.

The analyzer reuses existing gap, tail and Theta diagnostics and requires the midpoint anisotropy gate. It reports alpha_J=E_J/2, descendant GLS alpha_eff, r=alpha_eff/alpha_J, both dimension normalizations, post-hoc stress checks, 1/sqrt(N) fits, adjacent shifts, branch flow classifications, coupling curvature and calibration uncertainty at each N and infinity. Existing alpha_qmc=2/E_J is a time scale, the inverse of the new alpha_J. Shared-parent and current-normalization covariance are included. A complete valid gap covariance matrix is used when supplied; missing/incomplete covariance falls back to a diagonal fit model with conservative gradient-based error bounds, explicitly flagged. Combined FSS/unequal-time production summaries now enable `calibration_diagnostics` automatically and export measured delete-one-chain `gap_covariance`, per-channel `eff_gap_covariance`, and `self_calibrated.dimension_covariance`, including scalar-only tower plans and shard merges. Standalone scalar summaries retain the default `calibration_diagnostics=False`; stress GEVP block plans continue to enable calibration automatically. Covariance labels follow public operator aliases. Empty or invalid gap sets remain explicitly unavailable to the analyzer. Chi-square under the fallback is a working-model diagnostic. Unresolved slopes take precedence over nominal opposite signs; convergence is not a fixed-point certificate. ED files are opened only in explicit `--ed-reference ... --frozen-spec ...` mode after strict freeze checks, with both normalization comparisons kept separate.

Verification artifacts are in `results/bracket_spectroscopy/`:

- Windows Python 3.12.13 / NumPy 2.5.5 / SciPy 1.18.1: **217 passed, 4 skipped, no failures** across 221 tests (all so5 Python modules plus bracket, FSS, operator DSL, high-rank runner and g_cal regressions). Two Torch modules were unavailable; two native bracket tests require Linux. Seven other native regression cases are explicitly excluded and named in the JSON.
- Final Item 1b suite on actual Python 3.9.25 / NumPy 2.0.2 / SciPy 1.13.1: **34 passed, 2 native skips**. This includes shell execution against stubs, isolated submitter DRY_RUN, covariance/r=1.2 recovery, three flow regimes and exact legacy-preset checks.
- The broader 3.9 run had **211 passed, 4 skipped, 1 error** (216 tests at that checkpoint). The unchanged existing `test_repeated_dataset_uncertainty_calibration` fails because synthetic seed 59 returns R_perp status `failed_or_boundary_fit`, then the old test accesses absent `gc`. It reproduces with only existing FSS modules imported; details and protected-source hash are in `legacy_fss_scipy113_diagnostic.json`. No protected analyzer or old test was changed to hide this version-dependent fitting result.
- `synthetic_bracket_report.json` demonstrates r=1.2 and bracketed fan-out under both calibrations. `synthetic_plan.json` is an explicitly synthetic 15-task planning example, not a production estimate or submission.

Run from the repository root:

```bash
python scripts/verify_bracket_spectroscopy.py --output results/bracket_spectroscopy/tests.json
OPENBLAS_NUM_THREADS=1 DQCP_AUDIT_NEW=1 python -m unittest cluster.test_bracket_spectroscopy.NativeBracketIntegrationTests -v
python cluster/run_cpp_bracket_spectroscopy.py --suite bracket_onebody --frozen-fss PATH_TO_FROZEN_FSS --out-dir results/bracket_onebody --workers 256 --chains 256 --write-plan results/bracket_plan.json
DRY_RUN=1 bash cluster/submit_bracket_spec_epyc9755.sh --frozen-fss PATH_TO_FROZEN_FSS --out-dir results/bracket_onebody
```

The two new native tests exercise both presets with Strang/FSS/unequal-time measurements, exact checkpoint resume, pooled shard parity, smoke CLI analysis and runner shard merge. They are supplied for the requested WSL allocation-audit follow-up; native execution was not claimed on Windows. The previous 18-case MC benchmark was neither rerun nor modified.


### Item 1b audit corrections (Turn 4)

- Native checkpoint comparisons select `C_matrix` for matrix channels and `C` for scalar channels; resume remains exact, and reversed shard merges retain `atol=2e-13`.
- Added keyword-only `calibration_diagnostics=False` to both correlator summary entrypoints. Combined FSS/unequal-time aggregation opts in for both Python and compiled plans, including checkpoint/resume and shard merges. Valid gap jackknives export a labeled measured `gap_covariance`; scalar-only towers also receive effective-gap and dimension covariance. Public alias renaming updates both channel covariance label lists. Legacy scalar summaries and fit windows remain unchanged with the default flag.
- Analysis and merge now write `bracket_analysis_manifest.json` and `bracket_merge_manifest.json`; neither rewrites production per-task/per-shard manifests. The submitter uses `PQMC_BRACKET_SHARDS` (default 1) only when neither explicit shard-count spelling is present.
- Tests verify covariance marginal errors, independent weighted leave-one-chain cross-channel fits, analyzer acceptance as `measured`, public aliases, legacy defaults, matrix block summaries, manifest preservation on success/failure, and dry-run shard-count precedence. Python/native combined integration tests check covariance presence and validate measured covariance whenever gaps are accepted.

Turn 4 Windows verification (actual runtimes, `OPENBLAS_NUM_THREADS=1`):

| Suite | Python 3.12.13 / NumPy 2.5.5 / SciPy 1.18.1 | Python 3.9.25 / NumPy 2.0.2 / SciPy 1.13.1 |
| --- | --- | --- |
| Focused bracket suite (39 tests) | 37 passed, 2 native skips | 37 passed, 2 native skips |
| Broad regression suite (227 tests) | 223 passed, 4 skips | 222 passed, 4 skips, 1 existing FSS error |

The four broad skips are two unavailable Torch modules and two native bracket tests. Another 23 Linux-only regression cases are explicitly excluded and named in the result JSON; this includes native stress/high-rank cases. All Windows-runnable stress, g_cal, high_rank, and bracket regressions passed on both runtimes. The existing SciPy 1.13.1 FSS `test_repeated_dataset_uncertainty_calibration` again raises `KeyError: 'gc'`; its prior seed-59 failed/boundary-fit diagnosis is documented above. Protected equal-time FSS source hashes remain unchanged. This is not a claim that the full Python 3.9 suite is green.

Evidence: `results/bracket_spectroscopy/turn4_bracket_py312.json`, `turn4_bracket_py39.json`, `turn4_all_py312.json`, `turn4_all_py39.json`, and the exact incremental `turn4_changes.patch` / `turn4_changes.json`. No C++ source/ABI changes, native audit rerun, cluster submission, or slow MC benchmark rerun occurred in Turn 4. The user will run the WSL allocation audit:

```bash
OPENBLAS_NUM_THREADS=1 DQCP_AUDIT_NEW=1 python -m unittest cluster.test_bracket_spectroscopy -v
```
