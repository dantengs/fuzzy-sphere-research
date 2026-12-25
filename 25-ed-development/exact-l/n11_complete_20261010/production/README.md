# N11 full saved-window target/KK preparation

This independent extension preserves all 739 Job 2946 source vectors and original state keys. It completes the missing L2 angular action through L1, L2 and L3 targets and also closes the previously truncated L0/L1 source windows. Six pairs are `(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)`.

## Source and package

`profile.toml` pins the original run and basis payload SHAs and N11 coupling. The accepted physical package is source tree `673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1`; the unfinished 20261010 KK performance candidate is not used. Run this code using the accepted package's Julia project. Local `env/` is a convenience manifest for the Windows source copy, not the cluster deployment environment.

`common.jl` imports the original serialized basis without relabeling its producer. Before reusing any source state, the target stage evaluates original H and C2 actions on **every** frozen vector and checks residuals, norms, orthogonality and equality of recomputed C2 labels. No original file is written.

## Required work

`target_plan.csv` was computed from the audited original frontier CSV. All six L0 target windows already exceed every saved L1 source energy; they can be reused after the compatibility check. L1/L2 targets need expansion, and all six L3 targets are missing. The global cutoff is conservative across C2: no unmatched channel is silently counted as zero unless the entire lowest target window is guarded above the source energy.

`extend_targets.jl PROFILE a b` executes one pair. The state request grows from 48 by max(k+8,ceil(1.5k)), bounded at 256; those values are resource bounds, not completion criteria. An accepted target must reach the required source frontier plus a guard and end with a separated terminal eigenvalue, or cover the full Hilbert block. Numerical failures stop immediately. Exhausted state/memory bounds leave explicit incomplete attempts. Fresh windows use unfiltered `:SR` in the full composite basis and repeat the full accepted prefix with an independent deterministic random seed. Both energy agreement and subspace singular values are checked. Small blocks use exact dense diagonalization. Casimir is resolved within energy-degenerate clusters before the H/C2 residual checks.

`run_kk.jl PROFILE a b` computes all seven angular edges for that pair. The source always includes all original saved states. It keeps actual candidate overlaps and full-image Gram data, applies residual-aware strictly lowering masks, and uses weights `(2Lf+1)/(2Li+1)` including same-L terms. It exports Q in original source coordinates, projected energies, H mixing residuals and sensitivity to thresholds 0.05, 0.1, 0.25 and 0.5. N11 calibration must reproduce the historical coefficient/scale/leakage witness; the exact original coefficients are then used. Output checkpoints bind profile, full Julia code tree, package, source and target hashes. An unavailable angular edge remains incomplete.

Per-pair small exports live in `results/kk/exports/sA_sB/`. Original source rows are not replaced by expanded target rows; target states have a separate table. The independent audit worker owns the final merged CSVs and the manifest accepted by the OPE worker.

## Execution and resources

Only run the shell smoke wrapper inside the root job's allocation; it has no submission command. Root reserves idle `example-node-384-2`, exclusive, all 256 physical cores and all memory. This code starts with **one pair process at a time**, native build 8, build BLAS 32, action 64; those are conservative initial settings, not a claimed EPYC optimum. Do not launch six processes concurrently without measured aggregate RSS evidence. The root job must enforce its aggregate memory ceiling. In addition, the driver refuses estimated vector workspaces above 200 GiB before allocation.

```sh
bash "$ROOT/production/tests/smoke.sh"
"$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=128 "$ROOT/production/code/extend_targets.jl" "$ROOT/production/profile.toml" 0 0
"$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=128 "$ROOT/production/code/run_kk.jl" "$ROOT/production/profile.toml" 0 0
```

Repeat the last two commands serially for the other five pairs after smoke and independent audit gates pass. The smoke wrapper accepts `SMOKE_ROOT` so each repaired snapshot writes a separate job directory.

## Acceptance scope

The N4/N6 smoke validates fresh target generation, original-vector action compatibility, complete pair00 source coverage, direct magnetic CG sums (L2 weights 3/5, 1, 7/5), actual reverse candidate actions for L2↔L1/L2/L3, and exported projection algebra. Compute-node execution and independent audit are required before production. The first local Julia executable attempted in this session exited without output even on `--version`; no local Julia numerical pass is claimed.

Completing the full original scalar window may recover the third nonzero singlet candidate: the old guarded KK result excluded four high original singlets. If the third nonzero candidate is still absent after full-window KK/OPE, deeper **source** L0 expansion and fresh Gamma2 actions are necessary. This driver does not fabricate that candidate or assert that k=256 suffices. Threshold stability, physical parity, repeated SO(5) copies and continuum CFT identity remain distinct from numerical action completeness.
