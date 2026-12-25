# beta_v0.3.3 — ARPACK target-space solver

Created from untouched beta_v0.3.2 on 2026-09-22. Copied historical reports retain their original scope; they are not new measurements. SOURCE_MANIFEST.json is inherited baseline provenance.

The saved-payload entrypoints solve_saved.jl and solve_saved_irrep.jl now use arpack_adapter.jl. Default: assemble Hd+g*Hp once, then ARPACK on that target matrix. SOLVER_ACTION_MODE=components selects the matched two-component action. External residual and orthogonality checks remain mandatory. No numerical sparse dropping.

Runtime: Arpack.jl 0.5.4 with official Fortran Arpack_jll 3.5.2, not the FuzzifiED GetEigensystem wrapper. Instantiate solver_env/Project.toml on a networked Julia installation and use --project=solver_env. On this cluster, JULIA_LOAD_PATH includes /nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/vendor, an isolated offline package directory. Official Linux artifact SHA256: dbee12536d767f611747e795fb6cc9c6a4114f5d216efcf0eb61a8bd8b163f39 (verified).

The generic core block_ritz remains available as a baseline. Historical full Exact-L production entrypoints have not silently become SO(5) target pipelines.

New measurements and scripts: parent workspace review/arpack_solver_20260922. N8 checks reuse existing target matrices and do not certify new target-basis completeness. N10 alpha solver timing uses an existing Exact-L operator and is separate from the new target path.

research/N10_arpack_target_20260922 implements independently gated target construction and assembly. A bounded basis pilot is not a full target basis or N10 spectrum. Consult actual reports for completion and physical evidence.

Completed matched N10 solver-only test (job 2711): 12 states of the same 119999-dimensional scalar operator, two reversed execution orders. ARPACK took 80.965/78.564 seconds versus block_ritz 426.738/417.170 seconds (5.271/5.310 times faster). Both runs passed independent residual and subspace checks; maximum paired energy difference was 1.35e-13. This excludes operator preparation and does not establish cold SO(5) end-to-end acceleration.

The four-sector N6 target-construction test (job 2715) passed complete-spectrum and original-coordinate component/Casimir checks. research/so5_cft_e2e_20260922 adds the target-only CFT pipeline, with guarded optional integration into the original analysis code. N6 complete target and preserved-reference CFT computations ran in job 2724; a validator syntax error was repaired and validation alone rerun successfully in job 2726. Six physical windows matched to 1.60e-14 in energy, OPE to 2.39e-15, and K2 eigenvalues matched. Geometry-only coordinate bridge validation passed in job 2725.

Source release is fixed by FROZEN_SOURCE_MANIFEST.json and RELEASE_STATUS.json. N10 four-target construction and subsequent production CFT/KK/OPE acceptance remain pending and are not implied by source freeze. N11/N12 group-theory source supplies local coefficients, root factors and intermediate characters; it does not construct complete physical target bases or spectra at those sizes.
