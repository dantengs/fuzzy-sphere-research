# N10 beta_v0.3.3 SO(5) target + ARPACK end-to-end contract

Date: 2026-09-22. Scope: read-only source/contract review and implementation plan. No runtime edits, remote changes, submission, or new performance measurement were made for this review.

## Decision and acceptance boundary

The primary integration must solve in complete SO(5) target coordinates, assemble `Hd` and `Hp` there, and use ARPACK on `Hd + (-0.9437) Hp`. The scalar L0 pilot is only the first gate. It does not establish the other three bases, full CFT pipeline readiness, or end-to-end acceleration. An exact-L + ARPACK implementation can be retained as a separately named comparison; it is not a substitute for the requested target-space workflow.

The original four-sector files contain all Casimir channels within their selected exact-L/discrete-symmetry sector. The new physical target set is C2=0 in scalar, descendant, stress and C2=2 in vector. `experiments/n8_pipeline.jl:79` (`scalar_projection`) explicitly selects the three C2=0 channels. `experiments/dqcp_sector_pipeline.jl:242` selects `channel(vector,2)` for the vector insertion. Thus target-only states can reproduce the requested K/OPE observables. They cannot reproduce the original unfiltered `summary.states`, state budgets, or multi-Casimir tracking tables. Comparisons must filter the original by the same target C2 and physical energy cutoff and record omitted channels explicitly.

## Source contracts inspected

All paths below are relative to `X:/research/fuzzy sphere计算优化/`.

* `alpha_0.2.0_forecast_fresh/results/forecast_fresh_n10/submission.json`: latest local record maps basis=2672, scalar initial=2673, stress initial=2682 (2674 superseded), descendant initial=2675, vector initial=2676, windows=2677–2680, analysis=2681, scalar prefetch=2683, predicted scalar/stress/descendant/vector=2684–2687. This file is a submission record, not a current scheduler query.
* `review/alpha020_fresh_submission.json`: original initial receipt; it still names stress initial 2674 and lacks the later stages. Do not use it alone as the final DAG identity.
* `alpha_0.2.0_forecast_fresh/cluster/submit_dqcp_dag.py`: basis → four initial stages; each window depends on its own initial and scalar/stress initials; analysis depends on all four windows. Later prefetch/prediction jobs are additions not represented by this original submitter. Capture their actual dependencies from the deployed receipt/scheduler before comparison.
* `alpha_0.2.0_forecast_fresh/experiments/dqcp_sector_pipeline.jl` and `beta_v0.3.3/experiments/dqcp_sector_pipeline.jl` have identical inspected SHA256 `41de85f0344fbf5239a368679552d33ee31131b8f9bc32ddb06aea661e763c73`.
* Both versions of `experiments/raw_coordinates.jl` have inspected SHA256 `026495d39a6b134ab8632ab21286f4c9419bce2740da42c23f6e7e748cc96e83`.
* `beta_v0.3.3/research/N10_arpack_target_20260922/pipeline.jl` currently implements complete extraction/assembly/solve only for scalar L0. The additional raw-space component witnesses correctly distinguish exhaustive small-N columns from two deterministic N10 probes; ARPACK info now preserves `complete=false`.

The alpha deployment location recorded in local evidence is `/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921`, with `code/` and `results/n10/`. Revalidate live branch/hash and output hashes when producing the final comparison. No status or result here is inferred from `PROCESS_DONE` alone.

## Four target spaces and construction gaps

Independent counts come from `beta_v0.3.3/research/N10_group_theory_20260921/sector_contract.json`, `local_branching.json`, and `projector_spectrum_audit.json`.

| Sector | L | q | C, X | Target C2 | Original compact dimension | Character source | Complete target rank |
|---|---:|---|---|---:|---:|---:|---:|
| scalar | 0 | (0,0) | +,+ | 0 | 119999 | 41359 | 8270 |
| descendant | 1 | (0,0) | −,+ | 0 | 346928 | 118059 | 23138 |
| stress | 2 | (0,0) | +,+ | 0 | 569440 | 194588 | 38579 |
| vector | 0 | (1,1) | −,− | 2 | 394353 | 99937 | 22242 |

For singlets the local SU(2)13 and SU(2)24 kernels enforce the local highest-weight constraints; the complete remaining root is E14+E23. `singlet_projector_test.jl` uses K=F†F and nonzero spectra {5,14,27,44,65} for L0 and {5,14,27,44} for L1/L2. Generalize the new scalar driver by sector, preserving the corresponding C sign, orbital L, independent rank and source hashes. A rank-8270 result is not evidence for L1/L2.

Vector must use `vector_projector_test.jl:build_weights`, `VectorGram`, `gram!` and `physical_checks`: K=F†WF/2=C2−2, with nonzero polynomial roots {4,7,13,18,26,33,43,52}. W acts on the target cluster24 coordinates, with eigenvalues 1 and 3. The full q20 target includes `ker(E24^2)` / `Q_upto1`, not only spin zero. Do not apply source X− to the single q20 target: X sends q20 to q02. `SingletGram` and the current extraction routine's direct `K.image/K.root` access are not a vector interface; make projector action and uncompressed root witness explicit operations before sharing extraction.

For every sector require rank equal to its integer character multiplicity, full Gram orthogonality, normalized raw lifts, uncompressed remaining-root annihilation for each accepted basis column, C/X checks, and physical exact-L H/C2 residuals for every exported state. Original-space independent Hd/Hp action agreement should retain the stated exhaustive/probe scope. Do not interpret a compressed C2 residual as a complete raw-space witness.

Storage is an implementation gate: W has `8 * character_source * target_rank` bytes, and Hd+Hp have `16 * target_rank^2` bytes before workspaces. Stress W alone is about 60.1 GB decimal; its two components add about 23.8 GB. These are static payload estimates, not peak RSS. Original-space construction and witnesses add costs. Profile each sector rather than extrapolating scalar's success.

## Preserve physical coordinates and serialized data

`raw_coordinates.jl:raw_basis` creates one Tower and calls `prepare_highest_weights!` before saving `basis.jls`. All sector workers load that seed. A fresh target run must use one frozen Tower for Q, root factors, character basis, W, H and all cross-sector operators. Existing group-theory payloads can be consumed only if their tower hash equals that run's seed. Otherwise regenerate them in the new seed gauge; do not silently relabel a different saved Tower as the run basis.

The safest first adapter preserves the existing physical analysis coordinates:

1. Save ordinary `sector_coordinates.jls` with the exact original channels, groups, and finite-symmetry U from `raw_coordinates(p,"dqcp")`. Save target metadata separately: representation, rank, character basis, W, Q, component hashes, Tower hash, coupling-independent family identity and solver version.
2. ARPACK returns target z. Lift it with the composition `r = raw_lift(W*z)` using group keys, cluster24-fastest vec order and the saved Q. Export `v_old = U_old† r` to the standard labelled-state file, retaining target z in a separate target cache.
3. Check `norm(r)=norm(v_old)=1`, `norm(U_old*v_old-r)`, and full original H/C2 residuals, using target C2=0 or 2 rather than only a measured Rayleigh quotient. Check original exact-L L²/Casimir evidence consistently with the baseline acceptance gate.
4. Keep the `sector.jls` schema consumed by `load_states`: model, N, theta, sector, E, V, C2, C2_residuals, relative residuals, absolute_residuals, window_cutoff, guard_states. Add `window_closed`, solved_states, target representation and provenance without dropping existing fields. Current `load_states` reconstructs only a subset of info; extend it to retain the closure evidence.
5. Keep `_initial_cache`, `_prefetch_cache`, `_predicted_cache` explicitly in target coordinates with schema/basis hashes. Do not feed these to an original-dimension `SpectrumCache`, and do not confuse the standard physical output V with target cache z. Reject gauge/dimension/coupling/family hash mismatches before reuse.

Only solved vectors need conversion; do not build a dense original-compact-by-target embedding solely to preserve the analysis interface. `raw_restore` intentionally recreates channels/groups/Tower/U with empty H task lists, because transition operators regenerate RMEs from the saved seed. Its use for descendant/vector analysis can remain unchanged.

If the new seed differs from the historical alpha seed, direct coefficient overlaps are not physical overlaps. Either perform a matched rerun in a common saved gauge, or explicitly map local basis gauges before comparing raw vectors. Energy lists and absolute OPE ratios remain gauge invariant; matrix elements and vector overlaps require consistent state phases/subspace gauges.

## Solver routing: every spectral call, including analysis

Existing `packages/FuzzySphereCore/src/solvers.jl:267` (`cached_lowest!`) hard-calls `lowest_states`. `experiments/n8_pipeline.jl:8` (`cached_window`) uses that cache. `experiments/n8_reuse.jl:19` (`exercise_reuse`) uses cached training solves and direct `lowest_states` for independent holdouts. Merely changing the initial sector call leaves old block iteration in windows, prediction and analysis.

Implement an explicit target solver dependency in the cache/window/reuse adapter, not a global redefinition of `lowest_states`. It must call `ReducedArpackSolver.lowest_arpack` on the assembled target family for initial, prefetch, predicted, true window, expanded windows, RBM training and independent holdouts. Map old maxspace controls deliberately to ARPACK ncv; do not forward incompatible keywords as if the algorithms had the same controls. Keep the small near-full-dimension dense fallback explicit because ARPACK requires nev < n−1.

For K/OPE, retain physical `spaces["scalar"]` and standard-coordinate states. Add a separate `target_reuse` argument containing the target affine family, target solver and target-to-physical export. `exercise_reuse(target_family, ...)` operates entirely in target coordinates, as do target C2=0 labels and principal-overlap tracking. Export holdout states for independent full-space residuals. Do not replace `spaces.scalar.family` with a target matrix while leaving its C2 and states in old compact coordinates: that mixes dimensions in the present `labelled` call.

The original reuse diagnostic uses training theta+[-.004,0,.004], holdouts theta+[-.0015,.0015], nev=3, snapshot_nev=6, and one boundary guard. Preserve these parameter points for a target-scoped comparison, but filter/redo the alpha reference in C2=0: its current lowest 3/6 all-C2 states are not necessarily the lowest 3/6 target states. Mark this diagnostic change in summary metadata. Tiny reduced RBM diagonalizations are analysis of a surrogate and should be reported separately from the physical ARPACK solves.

## Stage and window contract

Preserve the complete workflow: basis; four initials; scalar prefetch; four predicted windows; four true windows; analysis. The initial historical budgets are scalar/stress/descendant/vector = 12/12/48/12 (`dqcp_initial_budget.toml`); scalar prefetch uses 24 in the submission record. These are forecasts rather than physical target multiplicities. Retain requested nominal budgets for transparent stage comparison, but compute acceptance from target energy windows and guards.

* Scalar initial publishes vacuum E0 and second C2=0 scalar E_S. Stress initial publishes the lowest L2 C2=0 energy E_T. Require successful full residuals before publishing anchors.
* Use alpha=3/(E_T−E0), Delta_S=alpha(E_S−E0), Delta_target=max(5.5,Delta_S+3.5).
* True cutoffs: scalar/stress/vector E0+4.5/alpha; descendant E0+Delta_target/alpha. Expanded scalar E0+5/alpha; expanded descendant E0+(Delta_target+1)/alpha.
* Reproduce `cached_window`: include an entire energy cluster across cutoff using 5e−7 tolerance, retain at least two converged states above the included cluster, grow the request until closed, and fail at maxstates rather than silently truncate. At the full target dimension, use explicit full-spectrum evidence instead of artificial guards.
* Residual convergence alone does not certify no missed eigenpairs or complete degeneracy. For ARPACK window acceptance, compare small-N full spectra and repeat target-window solves with enlarged nev/ncv and an independent start; use cluster subspaces and boundary stability. State the resulting evidence scope; do not call this a full Hilbert-spectrum certificate.
* `dqcp_predict_window.jl` uses historical N9 alpha, the N8/N9 upper stress-gap envelope and margin 0.1; its outputs are provisional. It must not publish `telemetry/<sector>/COMPLETE`. The actual N10 stress anchor still closes all final windows.
* Serialize predicted/pre-fetch writers before a final window consumes their shared cache. A final window depends on own predicted stage plus verified scalar/stress anchors; analysis depends on all final/expanded windows. Keep the original initial, prefetch and predicted stage receipts and cache provenance, including cache-hit no-op stages.

## Physical analysis conventions to preserve

Use the existing physical operators from `raw_helpers.jl:physical_candidates` (`SO5DQCP.generator_candidates`, density_squared and pair_squared, Msource=Mtarget=0) and `vector_insertion` (`vector_tensor(:plus; two_rank=0, two_M_source=0, two_M_target=0)`). The adapter above lets their `IsometryAction(O,source.U,target.U)` contract remain intact.

`scalar_projection` forms the generator from coefficients [1,theta], chooses the C2=0 L1 descendant nearest Delta_S+1, and calibrates its S matrix element to sqrt(2 Delta_S). Preserve phase-consistent matrix elements. Build strict lowering via `lowering_matrix`, K² with weight 3, and the small-K threshold 0.25. Preserve both the raw and fitted-candidate branches, fit rank/condition/residual, independent unused vacuum rows, and raw/fitted vacuum leakage. Do not optimize away failed-fit diagnostics.

Hold the original raw_scale fixed for expanded target/source checks. The original summary records K2_target_window_difference, original/raw-projected/expanded-target/expanded-source OPEs, source-window OPE difference and vacuum/singlet fidelities. Keep all of them. The vector observable is `abs(<phi|O|S>/<phi|O|vac>)`, a microscopic ratio; Delta_T=3 is imposed by energy calibration. Neither is independent evidence for a continuum CFT result.

## Independent comparison and conditional freeze

Before freezing, require: (a) completed scalar N10 target basis/H/eigenstate gates and a measured matched acceleration result; (b) complete four-sector target construction with the ranks above; (c) small-N end-to-end comparison against the preserved original workflow, covering every cache/stage/analysis route; (d) full N10 target physical window and K/OPE comparison. If the user asks to freeze the scalar prototype after its acceleration gate, freeze it with that limited label; do not label that snapshot production four-sector acceptance.

Physics ledger: compare original states filtered to C2=0/2 at common absolute-energy and calibrated-dimension cutoffs; E0/E_S/E_T, alpha, Delta_S; complete retained cluster counts and guards; original-space H/C2/L² witnesses; phase-invariant overlaps/principal angles in a common gauge; generator matrices after cluster alignment; K² eigenvalues/projected subspaces; raw calibration, fit diagnostics, OPE ratios and both window extensions. Include explicit missing-state/multiplicity failures instead of forcing nearest-energy matches. The original unfiltered all-C2 summary remains an archived reference.

Performance ledger: record source and input hashes, Julia/Arpack/BLAS versions, cold/warm and compilation status, CPU model, actual physical cores, thread/BLAS settings, component-construction/basis extraction/H assembly/solve/export/analysis times, CPU-seconds/wall busy cores, peak measurement method and sample interval. Separate per-solve timing, each full stage, total consumed CPU, DAG critical path and queue wait. Charge fresh SO5 precomputation and cache construction to a cold end-to-end comparison; report amortized reuse separately. The historical DAG mixes Xeon96 and EPYC256, so unmatched ratios are observations, not solver speedups. Do not sum overlapping stage wall times as end-to-end elapsed time.

The current local `review/n10_physics_comparison_20260922/new/` files can seed the reference ledger, but are snapshots; verify the final alpha files and manifest before accepting a comparison. Preserve its baseline outputs, jobs and deployment. New submissions, when their stated gates are met, should use a new versioned beta deployment/results directory and a reviewable receipt with all dependencies. This review performed no submission.
