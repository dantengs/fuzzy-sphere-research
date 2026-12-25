# N11 atlas / KK / high OPE integration

This directory only writes independent analysis outputs. It never submits jobs or modifies frozen checkpoints.

`atlas_join.py` verifies all 84 signed Gamma2 edges (141,114 entries), the 18 frozen payload identities (739 states), residual/norm gates, equal-L Hermiticity and raw exchange selection rules. It reproduces the four established N11 phi-phi channels and exports all available s00 singlet scalars, C2=5 scalars and spin2 singlets. C2=5 is used only for this established SO(5) 14 channel convention; arbitrary C2 is not treated as a unique irrep.

The final historical join is `results_final/`, bound to `../audit/results_final/audit.json`. Its 28 raw tower rows contain 9 singlet scalars including vacuum, 11 internal-14 scalars and 8 spin2 singlets. Its 32 projected scalar rows use four KK thresholds, 0.05, 0.1, 0.25 and 0.5. Rank2 projected output is automatically enabled when the audited export includes L2 Q, using the same original source payloads.

The old scalar guard includes singlet source indices 1,5,12,14,20; indices 27,33,38,39 require a larger L1 target window. At threshold 0.25, nonidentity modes are:

| Delta | magnitude phi-phi proxy | H mixing / energy scale | K2 |
|---|---:|---:|---:|
| 2.8219284861 | 0.1962873505 | 2.2e-15 | 0 |
| 5.3211886606 | 2.07e-16 | 6.8e-15 | 3.6e-33 |
| 5.8883119567 | 0.0041627984 | 0.0008022 | 0.00911934 |

These remain finite-window candidates. The near-zero coupling candidate is retained. No S-prime/S-double-prime name is assigned by energy order. Only two nonzero candidates are established in this old guard. First enlarge targets enough to guard all original sources; request deeper scalar source spectra only conditionally after that result.

## Usage

From the repository root (use a new output directory each time):

```text
python n11_complete_20261010/ope/atlas_join.py --atlas .agent-worktrees/ZhouN11FullDensityAtlas_v0.0.1/Zhou_v0.0.1/ope_full_atlas/results --anchors ope_route/results/n11_gstar --kk n11_complete_20261010/audit/results_final --output NEW_OUTPUT
```

`--kk` consumes merged `original_states.csv`, `projected_states.csv`, `projection_coefficients.csv` and `audit.json` or `export_manifest.json`. The manifest must be `numerical_pass_finite_window`, have schema `n11-job3043-independent-audit-v1` or `n11-complete-kk-export-v1`, pin original run/basis SHA and contain `output_sha256` for all exported files. Source state keys are compared exactly against the original-state table. Original states must contain the frozen 739 identities; new target identities belong in a separate table. Q is independently checked for orthonormality, Casimir purity, energy and H mixing residual. All contractions use complex conjugation and complete embedded Q.

`descendant_paths.py` exports raw one-step diagnostics and coherent two-step m=0 paths from audited `generator_links.csv`; these are saved-space evidence, not complete descendant norms. Historical outputs identify the four unguarded original singlets explicitly.

Use `descendant_results_CG_corrected/` for historical two-step evidence. The earlier `descendant_results_final/` mislabeled the product of two reduced matrices as an m=0 amplitude. The corrected files preserve that reduced product and separately apply the Clebsch–Gordan product `−1/√3` for `L0,m0 → L1,m0 → L0,m0`; squared norms acquire a factor `1/3`. K² weights and all phi-phi OPE outputs are unaffected.

## Verification and limits

`verify_small_physics.py` reconstructs K2/projectors and 44 projected couplings from actual archived N4/N6 action matrices and independently checks contractions with nested scalar sums. It replays the actual odd-N5 four-flavor versus segment oracle for vacuum, phi11, T_F and J11, and N4/N6 current/14 regressions. `small_physics_replay.json` explicitly records that these are real archived calculations, not newly run many-body jobs. The odd-N parity map is limited to the checked roles; raw segment exchange is not globally promoted to physical parity.

`test_join_negative.py` rejects ten mutations of real N11 export bundles, including unbound Q edits, invalid run/basis identities, duplicate indices and Python zero/negative-index wraparound.

Existing singlet-core SSS and singlet-insertion STT are replayed in `singlet_core_replay/` and `singlet_tensor_replay/`. Their archived measurements contain anchor responses/diagonals, not full inserted-operator matrices. High SSS/STT/TTT cannot be obtained by substituting Gamma2 or assigning an anchor diagonal to a mixed state: they need their own selected insert-operator edges and normalization. The integer Gamma2 atlas also cannot provide a higher half-integer current tower. Gamma2 full-image Gram data are absent, so no external-window capture fraction is claimed.

Earlier `results_join_v1` is a deliberately preserved failed attempt caused by the exporter state-key delimiter. Use only `results_final` for formal lineage; other numbered directories are development snapshots.

## New target gauge and final postprocessing entry point

After `audit/audit_new.py` has validated the new production export into an independent directory, run:

```text
python n11_complete_20261010/ope/run_postprocess.py --kk AUDITED_NEW_DIRECTORY --atlas .agent-worktrees/ZhouN11FullDensityAtlas_v0.0.1/Zhou_v0.0.1/ope_full_atlas/results --anchors ope_route/results/n11_gstar --output NEW_FINAL_DIRECTORY
```

This consumes the authenticated `target_basis_maps.csv` and `edge_metrics.csv` added by the independent auditor. `B = V_target† V_original` maps each newly solved L1/L2 target gauge to the original source gauge. L0 uses an identity map only when the auditor has proved inheritance of the exact frozen vectors. Equal indices and nearby energies never serve as a mapping. The original 739 source identity table remains unchanged.

The single entry point produces:

- `identity/finite_N_identity_master.csv`: all 739 original states, complete saved-target raw K², angular coverage, low-K subspace weights at all four thresholds, anchored roles, measured raw exchange and explicit physical-parity limitations.
- `identity/projection_identity_master.csv`: mixed-state K², H mixing residual and coherent captured-target remainder outside the old catalogue.
- `identity/newtarget_coverage_and_remainders.csv`: per-source full image norm, captured norm, mapped old-space norm and orthogonal captured-target remainder. L3 has no old source catalogue; its full captured component outside that catalogue is not called a physical defect.
- `identity/mapped_original_gauge_lowering_links.csv` and `mapped_singlet_two_step_paths.csv`: authenticated `B† K_new` links and coherent two-step paths through the mapped old L1 subspace. The first-step complement is quantified; its second action is unavailable and never filled with zero.
- `ope/`: original and projected scalar/14/spin2 singlet towers using the immutable Gamma2 atlas.
- `scalar_candidate_sensitivity.csv`, `scalar_threshold_identity_overlaps.csv`, `completion.json`: thresholds in K², nonzero coupling and H mixing, plus candidate matching by Q overlap. The decision about a third nonzero candidate remains conditional finite-N evidence and never assigns S′/S″ by ordering.

`new_target_identity.py --kk AUDITED_LOWN --smoke --output NEW_DIRECTORY` supports actual N4/N6 smoke bundles. Production N11 use requires all original L0/L1/L2 maps, all angular targets and a numerical-pass manifest. Every postprocessing output uses a new directory and contains input SHA provenance.

Actual new-target N4 integration from Job3262 passes in `new_smoke_N4_identity_final/`: 34 original states, 7 angular edges, 54 projected modes. `new_smoke_N4_negative_v2/report.json` records nine rejected mutations of that actual bundle. Its vacuum combined Gram contraction is `−1.3877787807814457e−17`, with captured norm `2.292802080535553e−30`; the candidate-term absolute sum `0.19828521859174952` gives the derived contraction rounding bound `γ12 sum|c_i G_ij c_j| = 5.283379562961433e−16`. The raw negative value remains in the output and is marked roundoff limited. Values below the derived negative bound are rejected; no constant negative-norm tolerance was introduced.

`new_target_map_algebra_tests_v2.json` additionally verifies complex target rephasing, conjugation, orthogonal-remainder norms and the two-step m=0 CG product using SymPy's independent angular-momentum implementation. These small matrix tests supplement the actual many-body smoke evidence.

Actual new-target N6 integration from Job3263 independently passes in `new_smoke_N6_identity_final/`: 74 original states, 7 angular edges, 87 projected modes. All nine actual-bundle mutation tests also pass in `new_smoke_N6_negative_final/`. The same production identity script SHA was used for the final N4 and N6 replays.

The final `original739_finite_window_analysis_complete` label is emitted only after a production N11 numerical-pass manifest, exactly 739 authenticated original states, every angular target guard and the same audited Q bundle SHA in both identity and OPE outputs have been checked. If the third nonzero candidate is absent at the stated thresholds, `completion.json` explicitly leaves it unresolved and requests consideration of a separately scoped deeper source window.
