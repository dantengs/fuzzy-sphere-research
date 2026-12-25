# Step 2: matched systematic controls

This is a fixed 16-task diagnostic campaign, not a new coupling scan. It does
not estimate or freeze gc. Planning uses the blind Step 1 matched-window local
sensitivities and the independent blind audit sections 7–8; neither ED files nor
external critical parameters are inputs.

## Frozen matrix

Every production row has 256 independent chains, warmup=1500 and cumulative
measurement stages 800/1600/2400. Baselines are **fresh**, including both g=1.15
points whose older warmup=1000 runs are not matched controls. A stage resumes
the same checkpoint, never repeats warmup. Initial proposal step, bridge
parameters, tuning policy, workers and architecture are fixed within each (N,g).
Each arm has its own seed; equal row numbers across arms are not paired samples.

| N | g | Baseline/zero Θ | Half-dt Θ | Long Θ | Long slices | Long gΘ | Pool |
|---:|---:|---:|---:|---:|---:|---:|---|
|24|0.96|14.00|14.00|19.60|490|18.8160|96-core xeon84xx, v4|
|24|1.15|11.76|11.76|16.48|412|18.9520|128-core epyc7j13, v3|
|32|0.96|16.16|16.16|22.64|566|21.7344|256-core epyc9755, v4|
|32|1.15|13.60|13.60|19.04|476|21.8960|256-core epyc9755, v4|

Four suffixes at each point: `baseline`, `dt_half`, `theta_long`, `init_zeros`.
IDs are `s2_N24_g0.96_baseline`, etc. dt=0.04 except dt_half=0.02. Half-dt has
exactly the same stored physical Θ and twice the slices. Long Θ targets 1.4×;
nearest-even slices give a small documented rounding adjustment at some points.
Geometry metadata records nominal/effective dt, ULP error and actual multiplier.

0.96 provides usable R_perp/lambda sensitivities at both sizes and a shorter
projection than 0.90. The 1.15 anchor retains the supplied timing reference and
tests a weaker-sensitivity region. Its derivative is window dependent: the
independent max-post800 audit rejects fits that the fixed matched-window report
accepts. Propagated bounds therefore remain conditional diagnostics.

All N24 long runs remain within the previously observed gΘ<=19.84 range. The
N32 extensions exceed it, although far below earlier failure examples. They are
experiments, **not certified safe**. Every numerical failure, including prior
failed attempts, is counted and blocks the failure-free gate.

## Cost and scheduling

For N32, scale the supplied115min reference by `(1500+2400)/4200 * slices/340`.
Five-node longest-first scheduling then gives a **nominal284.55min** makespan.
Using a2.75× N24 speedup and ideal worker-count scaling gives nominal213.19min
for the three96-core nodes and134.31min for the three128-core nodes. These are
planning estimates, not heterogeneous-node benchmarks. Only about5.4% margin
remains under5h; queueing, g dependence, I/O or slower cores can exceed it.
The job limit is6h to retain useful checkpoints instead of assuming the estimate.

## Fixed gates and error interpretation

Primary window `[801..2400]`; report `[1601..2400]` separately. Temporal tests
compare B3−B2 and secondary−primary **within the same chains**. No endpoint or
window is selected after seeing whether it passes. There is no sequential early
success gate at800/1600.

- Independent-arm errors add in quadrature; temporal differences use paired
  whole-chain jackknife. Bootstrap independently resamples each arm, retaining
  all its windows/observables together. The same baseline draw is reused across
  all three control contrasts, preserving their covariance.
- Report `abs(difference)+2*SE` for all nine slow observables. Four mandatory
  propagation diagnostics are R_perp, R_tilde, Binder and lambda_pi2. R_tilde
  remains algebraically redundant, not an extra evidence vote. Binder uses the
  existing `<M5^4>/<M5^2>^2` convention.
- Single-curve bound divides by `abs(s)-2*SE_s`, recomputed from the frozen
  Step1 report. Nonpositive lower bound, missing rows or failed fit quality means
  **UNCONSTRAINED**, never zero systematic error. Budgets: dt<=0.003,
  Θ<=0.003, thermal<=0.003; absolute sum<=0.009.
- Thermal uses the maximum of the cold-versus-Gaussian contrast and every
  within-arm tail/window change. This is a screen, not a bound on an unobserved
  common initialization bias or longer hidden mode.
- Cross-size propagation uses the **difference of control shifts** and the
  lower bound on `abs(s32-s24)`, with uncertainty from both sizes. Its total
  equivalent-g budget is0.01. It cannot be replaced by either single-curve slope.
- Projection screen requires `abs(A_rel)+2*SE<0.01` in both windows. Completeness,
  failure-free numerical execution and every mandatory metric are required for
  GO. Missing stages/failed jobs are not discarded. A resolved screen that
  exceeds budget is NO_GO; an unresolved derivative is UNCONSTRAINED and blocks
  the overall GO. `tuning_frozen` is always false.
- These are conditional pointwise two-SE screens, not proven simultaneous
  confidence coverage. Two dt/Θ values do not establish an asymptotic power,
  Richardson extrapolation, mixed dt–Θ effects or a unique critical point.

Existing statistical errors are larger than several of these strict budgets.
The campaign can reject large shifts; equivalence may remain unconstrained.
Do not increase thresholds or drop Binder to manufacture a GO.

## Execution and recovery

Only `so5_sphere_qmc/parallel.py` needs a small Python hook:
`init_mode="gaussian"` preserves default RNG/results/checkpoint metadata;
`init_mode="zeros"` allocates zero fields **inside each worker** and passes them
through the existing low-level `initial_fields` argument. A resumed run uses
checkpoint fields and rejects a changed initialization mode. No C++ rebuild.

Upload the same reviewed Python dependencies to v4/v3; the submitter checks their
SHA256 equality and the existence of both frozen libraries before any job.
`PQMC_WORKDIR_V4`, `PQMC_WORKDIR_V3`, `PQMC_PYTHON` and `PQMC_STEP1_REPORT` override
the documented defaults. The Step1 input must have passed integrity checking.

```bash
export PQMC_WORKDIR_V4=/scratch/researcher/DQCP_PQMC_20261205_fss_cal
export PQMC_WORKDIR_V3=/scratch/researcher/DQCP_PQMC_20261205_fss_cal_v3
export PQMC_PYTHON=/scratch/researcher/dqcp_dmrg/venv_block2/bin/python
export PQMC_STEP1_REPORT="$PQMC_WORKDIR_V4/step1_fss_audit_v2.json"
cd "$PQMC_WORKDIR_V4"
DRY_RUN=1 bash cluster/submit_fss_step2_controls.sh
# Inspect step2_plan.json, submission_commands.sh, submission_receipt.json first.
DRY_RUN=0 bash cluster/submit_fss_step2_controls.sh
```

Default output is the **new** `campaigns/fss_step2_controls_20261207`. Analysis is
submitted with `afterany` across all recorded production IDs and writes
`reports/step2_control_report.{json,md}`. Failed controls produce exit2 with exact
failure/missing-file counts. A real receipt prevents duplicate resubmission;
concurrent submitters are blocked by an exclusive lock. A lost scheduler reply
has an unknown acceptance outcome: inspect Slurm before retrying.

Native smoke on each architecture uses a separate new directory:

```bash
OPENBLAS_NUM_THREADS=1 "$PQMC_PYTHON" -B cluster/run_cpp_fss_step2_controls.py \
  --smoke-only --out-dir campaigns/fss_step2_smoke_v4
# Run the same command from v3 with output campaigns/fss_step2_smoke_v3.
```

Forced termination may leave task/checkpoint locks. Verify the owning job has
ended before manually removing a stale lock; never auto-delete a live lock or
discard checkpoints to restart warmup. Completed stages are fingerprint checked
before reuse. A missing checkpoint after a completed stage is a hard failure.
Reanalysis requires a new/empty report directory; historical inputs are never
rewritten.

Local acceptance:

```text
python -m unittest cluster.test_fss_step2_controls so5_sphere_qmc.test_parallel -v
```
