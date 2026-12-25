# Fixed-g Delta_S scan: reviewable design, not production results

This independent campaign plans exactly 70 fresh points: N = 8, 12, 16, 20, 24,
28, 32 at g = 0.3, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5, 3.0, 4.0. All 70 production
points remain unrun. No production job is submitted by the design or local tests.
Existing Step 1/2/refinement outputs are not continued or copied into this scan.
Seeds derive deterministically from campaign version and task identity; stages of
one point share its checkpoint lineage, while different points are independent.

## Operators and sampling

The exact existing operator definitions are reused, in this order:
`PairSingletBlock('singlet_S')`, `current_J`, `phi_perp`, `dphi`, `ddphi`, `dJ`,
`tensor_T`, `dT`, `phi_para`. The production singlet block has V0/V2/V4 width three;
its two-point matrix has nine entries. Eight scalar channels give total compiled
width 17. N=3 smoke uses V0/V2 width two and total compiled width 12. These are
the existing tensor normalization conventions, not newly normalized operators.

Production uses `engine=cpp`, `backend=banded`, `method=pcn`, `propagator=strang4`,
256 chains, batch size 50, cumulative production stages 800/1600/2400, measurement
every sweep, spatial averaging, `fss_lmax=2`, automatic step tuning, bridge weight
0.25 and bridge angle 0.9. Warmup is 1000 for N<=12, 1200 for N<=20, and 1500
otherwise. Initial step is the existing clipped N/dt rule. At g=4, the two
channel-0 Strang factors vanish: **5 N² fields per slice**, versus 7 N² elsewhere.

## Geometry and gates

Let `a_time = 0.20 sqrt(N)/g`, a time-window design heuristic. It is **not** an
energy velocity or the descendant energy scale inferred by analysis. Set
`tau_target = 0.95 a_time`. Use dt=0.04 through g=1.2, dt=0.02 at g=1.5 and 3,
and dt=0.01 at g=4. For g<=1.2 use stride `ceil(tau_target/(24 dt))`, at least one;
the remaining couplings use stride one. The lag count is at least 12 intervals,
and the last lag rounds upward to cover tau_target. Lag zero is included.

The requested **total exterior depth** is

`D = max(3 sqrt(N)/g, 2.4 sqrt(N) if 0.7 <= g <= 1.5 else 0)`.

The 2.4 floor is checked against the historical refinement `C_THETA_MAP` floor
(g=1.04 through 1.45); here it protects the exterior alone, with the measurement
span added separately. The 3/g term dominates the low-g wing. One-side buffer
in slices is `ceil(D/(2 dt stride))*stride`. The total slice count is the smallest
multiple of `2 stride` at least `2 buffer + max_lag + 6 stride`.

The actual `build_time_pairs` implementation verifies six distinct, untrimmed,
reflection-symmetric anchors at every lag. All 70 designs satisfy:

- `g Theta <= 23` and `g dt <= 0.06`;
- `g (2 buffer dt)/sqrt(N) >= 2.8` (construction actually gives >=3);
- uniform lag grid and at least 12 lag intervals;
- insertion endpoints remain within the exterior buffers.

These geometry gates do not certify thermalization or a reliable fit. In
particular, a long low-g path is intentional: N=32,g=0.3 has L=1536, not a
shortened path of a few hundred slices. The GEVP has separate training and
held-out lags; synthetic tests check compatibility with the actual public GEVP.

## Resource accounting and limits

Memory is a source-based reservation model, **not measured peak RSS**. Native
source was inspected read-only. Each active chain retains dense layers, its
upper matrices, two full bare cut stacks and two half-length bridge cut stacks.
Each worker additionally retains one shared JointMeasurement containing two
full opposite-valley cut stacks, its upper matrices, endpoint densities, eight
Green-function work matrices and coordinates. The singlet/legacy path retains
four Effective objects per endpoint, each with two dense matrices, and its
N²-by-mode and mode-by-mode workspaces. All chains, not just worker count, enter
the native-chain payload calculation.

The model also includes Python field storage plus old-field/serialization
copies; native binary128/frame/Strang/BLAS workspace reserves; Python operator
tables and construction temporaries; conservative exact-reduction backing
storage; batch outputs and accumulators; 128 MiB runtime per worker; a 2 GiB
parent/merge reserve; and 35% allocator headroom. Dense-payload terms are labeled
`exact`; workspace and Python terms are explicitly `reserve`. The production
streaming API does not allocate a full random-noise tape. Introducing a replay
tape invalidates this model. Unused reduction reserves remain conservative.

The largest estimate is N=32,g=0.3: about 280.41 GiB, rounded to a 288G Slurm
request. **This does not establish that measured usage is far below 376 GB**, nor
prove an allocator-level maximum. Host GB versus GiB and scheduler memory must
also be distinguished. Inspect real peak RSS and available node memory in the
first native smoke/production batches before treating the estimate as calibrated.

## Three pools and timing uncertainty

The production planner uses five immediate EPYC 9755 nodes (256 workers, v4),
three EPYC 7J13 nodes (128 workers, v3) expected about five hours later, and three
Xeon nodes (96 workers, v4) at the same expected delay. Exact constraints are
`epyc9755`, `epyc7j13`, and `xeon8474c|xeon8488c`, matching the Step 2 contract.
N=28/32 and N>=24,g=0.3 stay on EPYC 9755. Remaining points use deterministic
longest-processing-time order with earliest predicted finish assignment.

`node_slot`, release times and start/finish fields are **planning predictions**.
The submitter creates 70 independent jobs, rather than binding jobs to physical
nodes or enforcing dependency chains. The expected +5h comes from existing
work releasing capacity, and does not force otherwise idle machines to wait.
Actual Slurm priority, other users and job placement can differ from ideal LPT;
neither node availability nor the planned makespan is reserved or guaranteed.

The only timing anchor is the user-reported 115 minutes for N=32,L=340,4200
total sweeps and 256 chains/workers with equal-time measurements. The model
scales as N³ L times warmup+production sweeps, chains/workers, assumed hardware
penalties (1,1.6,1.8), and an **uncalibrated** full-measurement multiplier of 3
with a broad range 1.5 to 8. Unequal-time singlet matrices can change this factor
substantially. Production timing has not been measured.

| Pool | Points | Nodes × workers | Assumed release | Total nominal node-hours | Largest bound GiB | Nominal last finish h |
|---|---:|---|---:|---:|---:|---:|
| EPYC 9755 v4 | 41 | 5 × 256 | 0 h | 171.88 | 280.41 | 34.39 |
| EPYC 7J13 v3 | 17 | 3 × 128 | 5 h | 88.13 | 91.62 | 34.39 |
| Xeon 84xx v4 | 12 | 3 × 96 | 5 h | 87.81 | 60.46 | 34.28 |

Holding these assignments fixed and changing only the measurement factor gives
an illustrative makespan of roughly **19.7 to 91.7 hours**, with nominal 34.4 h.
This is not a confidence interval, deadline, or completion promise. Hardware
penalties, N³ scaling, queueing, checkpoint I/O and native conditioning can all
invalidate it. Slurm requested walltimes use 1.2 times the high task estimate,
rounded upward; unusually long limits may conflict with site limits and must
be reviewed by the user before submission.

## Output and analysis contract

Stages produce atomic JSON snapshots and SHA-256 manifest entries. Only each
point's own checkpoint is resumed, without repeated warmup; a checkpoint that
has passed a missing snapshot is rejected because lost cumulative history cannot
be reconstructed. Failures, including unresolved bare cuts, remain explicit.

The portable raw export contains recorded cumulative weighted numerators,
weights, exponents, chain identities and operator metadata. Cumulative snapshots
are subtracted as exact integer dyadics **of the recorded floating-point values**
before taking ratios. This does not restore rounding already lost during native
or Python accumulation; subtracting normalized means is not used. Paired
jackknife replicas preserve cross-channel and cross-window covariance.

The only two opt-in Python summary hooks are `return_jackknife=False` on
`so5_sphere_qmc.correlators.summarize_correlators` and
`cpp_cpu.wrapper.summarize_plan_correlators`. Existing callers retain the default
behavior. The new analysis requests replicas; no native C++ API or library change
is needed for these hooks.

Analysis reports each fixed-g trajectory, all stage windows, paired late-window
drift, raw gaps, `DeltaS_J = 2 E_S/E_J`, descendant GLS calibration and
`DeltaS_desc = E_S/alpha_eff`. Here alpha_eff is **energy per descendant level**,
so conversion to scaling dimension divides by alpha_eff. Its covariance includes
shared-primary and cross-channel fluctuations. A_rel and its uncertainty are
reported, with the explicit projection gate `abs(A_rel) < 0.01`. Unavailable or
failed projection/GEVP/conditioning/fit gates remain unavailable or invalid;
do not pick whichever fit or window produces a preferred Delta_S. Geometry
choices and finite-size trajectories alone do not establish a critical coupling.

The reported singlet is the lowest **resolved within the chosen Hahn operator
subspace**, not a proof that no lower SO(5) singlet exists. At general fixed g,
these are calibrated finite-size energy ratios; they become scaling dimensions
only with additional evidence for conformal behavior. Jackknife errors retain
chain covariance but are conditional on the selected fit/GEVP strategy, and do
not absorb all fit-window systematics. With `fss_lmax=2`, reconstructed angular
ratios are truncated diagnostics and are not used for conformal identification.
Per-task manifests also bind continuation to Python-source/native hashes and
the Python version; changed runtime/source identity is rejected rather than
silently mixing two lineages. `--resume-to 4800` saves additional 800-sweep
snapshots; the predeclared primary analysis remains 801..2400.

## Commands for review and user-controlled execution

Run from a synchronized project checkout. These commands assume its existing
Python dependencies and, for native execution, its frozen platform-compatible
library. They do not compile or alter a native library.

```bash
# Local/read-only planning, apart from the new plan output.
python cluster/run_cpp_delta_s_scan.py --list-tasks
python cluster/run_cpp_delta_s_scan.py --check-memory
python cluster/run_cpp_delta_s_scan.py --write-plan campaigns/delta_s_review/delta_s_plan.json

# Tiny N=3 Python end-to-end path, using its built-in correlators.
python cluster/run_cpp_delta_s_scan.py --smoke --engine python --out-dir campaigns/delta_s_python_smoke

# Native focus-nine smoke, only on a compatible host with the frozen library.
python cluster/run_cpp_delta_s_scan.py --smoke --out-dir campaigns/delta_s_native_smoke

# User reviews the two ISA trees, paths, constraints, time and RAM requests.
export PQMC_WORKDIR_V4=/scratch/researcher/DQCP_PQMC_20261205_fss_cal
export PQMC_WORKDIR_V3=/scratch/researcher/DQCP_PQMC_20261205_fss_cal_v3
export PQMC_PYTHON=/scratch/researcher/dqcp_dmrg/venv_block2/bin/python
DRY_RUN=1 bash cluster/submit_delta_s_scan.sh --out-dir /scratch/researcher/delta_s_review

# USER ONLY, after reviewing the generated plan/commands/receipt:
# DRY_RUN=0 bash cluster/submit_delta_s_scan.sh --out-dir /scratch/researcher/delta_s_production

# Resume one point along the same checkpoint lineage, e.g. to 3200 sweeps.
# python cluster/run_cpp_delta_s_scan.py --out-dir /scratch/researcher/delta_s_production --task-id ds_N32_g1.00 --resume-to 3200
python cluster/analyze_delta_s_scan.py --out-dir campaigns/delta_s_python_smoke
```

The submitter hashes synchronized Python files in both ISA trees and records
the separate frozen native-library hashes, BLAS thread limits and library paths.
Dry-run writes commands and a receipt but calls no sbatch. Real submissions are
user-controlled; the downstream analysis uses afterany so failed tasks are still
reported. All 70 production points remain unrun at preparation time.

Native allocation-audited acceptance on a compatible node (no rebuild):

```bash
OPENBLAS_NUM_THREADS=1 DQCP_AUDIT_NEW=1 "$PQMC_PYTHON" -B -m unittest \
  cluster.test_delta_s_scan.NativeSmokeTests -v

# USER ONLY: request one compatible compute node rather than assuming the
# login node supports the frozen v4 instruction set.
cd "$PQMC_WORKDIR_V4"
export LD_LIBRARY_PATH="$PQMC_WORKDIR_V4/cpp_cpu/runtime_libs:$PQMC_WORKDIR_V4/cpp_cpu:${LD_LIBRARY_PATH:-}"
srun --partition=normal --constraint=epyc9755 --nodes=1 --ntasks=1 \
  --cpus-per-task=1 --threads-per-core=1 --hint=nomultithread --mem=8G --time=00:30:00 \
  env OPENBLAS_NUM_THREADS=1 DQCP_AUDIT_NEW=1 "$PQMC_PYTHON" -B -m unittest \
  cluster.test_delta_s_scan.NativeSmokeTests -v
```

This covers `strang4 + focus9 + fss_lmax=2` at g=1 and g=4. Local Python tests
cannot certify this Linux native path. The smoke campaign has only four chains
and six production sweeps, so failed physics/fit gates in its analysis are
expected and must not be relabeled as successful physics calibration.

## Ten small/large-size geometry checks

These are design values from `build_tasks()`, not observed diagnostics. Buffer is one-side slice count; tau_max is physical maximum lag. N=8 and N=32 both cover g=0.3,1,1.5,3,4.

| N | g | dt | L | Theta | buffer | stride | lag intervals | tau_max | g Theta | fields/slice |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.3 | 0.04 | 768 | 30.72 | 354 | 2 | 23 | 1.84 | 9.216 | 448 |
| 8 | 1.0 | 0.04 | 234 | 9.36 | 107 | 1 | 14 | 0.56 | 9.360 | 448 |
| 8 | 1.5 | 0.02 | 364 | 7.28 | 170 | 1 | 18 | 0.36 | 10.920 | 448 |
| 8 | 3.0 | 0.02 | 160 | 3.20 | 71 | 1 | 12 | 0.24 | 9.600 | 448 |
| 8 | 4.0 | 0.01 | 234 | 2.34 | 107 | 1 | 14 | 0.14 | 9.360 | 320 |
| 32 | 0.3 | 0.04 | 1536 | 61.44 | 708 | 4 | 23 | 3.68 | 18.432 | 7168 |
| 32 | 1.0 | 0.04 | 468 | 18.72 | 214 | 2 | 14 | 1.12 | 18.720 | 7168 |
| 32 | 1.5 | 0.02 | 722 | 14.44 | 340 | 1 | 36 | 0.72 | 21.660 | 7168 |
| 32 | 3.0 | 0.02 | 308 | 6.16 | 142 | 1 | 18 | 0.36 | 18.480 | 7168 |
| 32 | 4.0 | 0.01 | 460 | 4.60 | 213 | 1 | 27 | 0.27 | 18.400 | 5120 |

## Complete 70-point plan

Times are nominal per task and are uncalibrated; memory is the rounded Slurm reservation, not measured RSS.

| Task | N | g | dt | L | Theta | Pool | CPUs | RAM | Nominal h | Requested limit |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| ds_N08_g0.30 | 8 | 0.3 | 0.04 | 768 | 30.72 | epyc9755 | 256 | 64G | 0.16 | 02:00:00 |
| ds_N08_g0.70 | 8 | 0.7 | 0.04 | 330 | 13.20 | epyc9755 | 256 | 56G | 0.07 | 02:00:00 |
| ds_N08_g0.80 | 8 | 0.8 | 0.04 | 290 | 11.60 | epyc9755 | 256 | 56G | 0.06 | 02:00:00 |
| ds_N08_g0.90 | 8 | 0.9 | 0.04 | 258 | 10.32 | epyc9755 | 256 | 56G | 0.06 | 02:00:00 |
| ds_N08_g1.00 | 8 | 1.0 | 0.04 | 234 | 9.36 | epyc9755 | 256 | 56G | 0.05 | 02:00:00 |
| ds_N08_g1.10 | 8 | 1.1 | 0.04 | 214 | 8.56 | epyc9755 | 256 | 56G | 0.05 | 02:00:00 |
| ds_N08_g1.20 | 8 | 1.2 | 0.04 | 196 | 7.84 | epyc7j13 | 128 | 32G | 0.13 | 02:00:00 |
| ds_N08_g1.50 | 8 | 1.5 | 0.02 | 364 | 7.28 | epyc9755 | 256 | 56G | 0.08 | 02:00:00 |
| ds_N08_g3.00 | 8 | 3.0 | 0.02 | 160 | 3.20 | epyc7j13 | 128 | 32G | 0.11 | 02:00:00 |
| ds_N08_g4.00 | 8 | 4.0 | 0.01 | 234 | 2.34 | epyc9755 | 256 | 56G | 0.05 | 02:00:00 |
| ds_N12_g0.30 | 12 | 0.3 | 0.04 | 948 | 37.92 | epyc7j13 | 128 | 48G | 2.19 | 08:00:00 |
| ds_N12_g0.70 | 12 | 0.7 | 0.04 | 402 | 16.08 | epyc7j13 | 128 | 40G | 0.93 | 03:00:00 |
| ds_N12_g0.80 | 12 | 0.8 | 0.04 | 354 | 14.16 | xeon84xx | 96 | 32G | 1.23 | 04:00:00 |
| ds_N12_g0.90 | 12 | 0.9 | 0.04 | 316 | 12.64 | epyc7j13 | 128 | 40G | 0.73 | 03:00:00 |
| ds_N12_g1.00 | 12 | 1.0 | 0.04 | 284 | 11.36 | xeon84xx | 96 | 32G | 0.98 | 04:00:00 |
| ds_N12_g1.10 | 12 | 1.1 | 0.04 | 260 | 10.40 | epyc7j13 | 128 | 40G | 0.60 | 02:00:00 |
| ds_N12_g1.20 | 12 | 1.2 | 0.04 | 238 | 9.52 | xeon84xx | 96 | 32G | 0.82 | 03:00:00 |
| ds_N12_g1.50 | 12 | 1.5 | 0.02 | 444 | 8.88 | epyc9755 | 256 | 64G | 0.32 | 02:00:00 |
| ds_N12_g3.00 | 12 | 3.0 | 0.02 | 192 | 3.84 | epyc9755 | 256 | 56G | 0.14 | 02:00:00 |
| ds_N12_g4.00 | 12 | 4.0 | 0.01 | 284 | 2.84 | epyc9755 | 256 | 64G | 0.21 | 02:00:00 |
| ds_N16_g0.30 | 16 | 0.3 | 0.04 | 1086 | 43.44 | xeon84xx | 96 | 64G | 9.45 | 31:00:00 |
| ds_N16_g0.70 | 16 | 0.7 | 0.04 | 472 | 18.88 | epyc7j13 | 128 | 48G | 2.74 | 09:00:00 |
| ds_N16_g0.80 | 16 | 0.8 | 0.04 | 406 | 16.24 | xeon84xx | 96 | 40G | 3.53 | 12:00:00 |
| ds_N16_g0.90 | 16 | 0.9 | 0.04 | 362 | 14.48 | epyc9755 | 256 | 72G | 0.66 | 03:00:00 |
| ds_N16_g1.00 | 16 | 1.0 | 0.04 | 326 | 13.04 | epyc9755 | 256 | 72G | 0.59 | 02:00:00 |
| ds_N16_g1.10 | 16 | 1.1 | 0.04 | 298 | 11.92 | epyc9755 | 256 | 64G | 0.54 | 02:00:00 |
| ds_N16_g1.20 | 16 | 1.2 | 0.04 | 272 | 10.88 | epyc9755 | 256 | 64G | 0.49 | 02:00:00 |
| ds_N16_g1.50 | 16 | 1.5 | 0.02 | 512 | 10.24 | xeon84xx | 96 | 48G | 4.45 | 15:00:00 |
| ds_N16_g3.00 | 16 | 3.0 | 0.02 | 220 | 4.40 | epyc9755 | 256 | 64G | 0.40 | 02:00:00 |
| ds_N16_g4.00 | 16 | 4.0 | 0.01 | 326 | 3.26 | epyc9755 | 256 | 64G | 0.59 | 02:00:00 |
| ds_N20_g0.30 | 20 | 0.3 | 0.04 | 1212 | 48.48 | epyc7j13 | 128 | 96G | 13.73 | 44:00:00 |
| ds_N20_g0.70 | 20 | 0.7 | 0.04 | 524 | 20.96 | xeon84xx | 96 | 56G | 8.90 | 29:00:00 |
| ds_N20_g0.80 | 20 | 0.8 | 0.04 | 460 | 18.40 | epyc7j13 | 128 | 56G | 5.21 | 17:00:00 |
| ds_N20_g0.90 | 20 | 0.9 | 0.04 | 404 | 16.16 | epyc7j13 | 128 | 56G | 4.58 | 15:00:00 |
| ds_N20_g1.00 | 20 | 1.0 | 0.04 | 364 | 14.56 | epyc9755 | 256 | 80G | 1.29 | 05:00:00 |
| ds_N20_g1.10 | 20 | 1.1 | 0.04 | 332 | 13.28 | xeon84xx | 96 | 48G | 5.64 | 19:00:00 |
| ds_N20_g1.20 | 20 | 1.2 | 0.04 | 304 | 12.16 | epyc9755 | 256 | 72G | 1.08 | 04:00:00 |
| ds_N20_g1.50 | 20 | 1.5 | 0.02 | 574 | 11.48 | xeon84xx | 96 | 56G | 9.75 | 32:00:00 |
| ds_N20_g3.00 | 20 | 3.0 | 0.02 | 246 | 4.92 | epyc7j13 | 128 | 48G | 2.79 | 09:00:00 |
| ds_N20_g4.00 | 20 | 4.0 | 0.01 | 364 | 3.64 | epyc9755 | 256 | 80G | 1.29 | 05:00:00 |
| ds_N24_g0.30 | 24 | 0.3 | 0.04 | 1336 | 53.44 | epyc9755 | 256 | 168G | 8.85 | 29:00:00 |
| ds_N24_g0.70 | 24 | 0.7 | 0.04 | 576 | 23.04 | epyc7j13 | 128 | 80G | 12.21 | 40:00:00 |
| ds_N24_g0.80 | 24 | 0.8 | 0.04 | 504 | 20.16 | xeon84xx | 96 | 64G | 16.03 | 52:00:00 |
| ds_N24_g0.90 | 24 | 0.9 | 0.04 | 452 | 18.08 | xeon84xx | 96 | 64G | 14.37 | 46:00:00 |
| ds_N24_g1.00 | 24 | 1.0 | 0.04 | 398 | 15.92 | xeon84xx | 96 | 56G | 12.66 | 41:00:00 |
| ds_N24_g1.10 | 24 | 1.1 | 0.04 | 364 | 14.56 | epyc7j13 | 128 | 64G | 7.72 | 25:00:00 |
| ds_N24_g1.20 | 24 | 1.2 | 0.04 | 334 | 13.36 | epyc7j13 | 128 | 64G | 7.08 | 23:00:00 |
| ds_N24_g1.50 | 24 | 1.5 | 0.02 | 626 | 12.52 | epyc7j13 | 128 | 80G | 13.27 | 43:00:00 |
| ds_N24_g3.00 | 24 | 3.0 | 0.02 | 268 | 5.36 | epyc7j13 | 128 | 56G | 5.68 | 19:00:00 |
| ds_N24_g4.00 | 24 | 4.0 | 0.01 | 398 | 3.98 | epyc7j13 | 128 | 64G | 8.44 | 28:00:00 |
| ds_N28_g0.30 | 28 | 0.3 | 0.04 | 1440 | 57.60 | epyc9755 | 256 | 216G | 15.15 | 49:00:00 |
| ds_N28_g0.70 | 28 | 0.7 | 0.04 | 616 | 24.64 | epyc9755 | 256 | 128G | 6.48 | 21:00:00 |
| ds_N28_g0.80 | 28 | 0.8 | 0.04 | 544 | 21.76 | epyc9755 | 256 | 120G | 5.72 | 19:00:00 |
| ds_N28_g0.90 | 28 | 0.9 | 0.04 | 484 | 19.36 | epyc9755 | 256 | 112G | 5.09 | 17:00:00 |
| ds_N28_g1.00 | 28 | 1.0 | 0.04 | 440 | 17.60 | epyc9755 | 256 | 112G | 4.63 | 15:00:00 |
| ds_N28_g1.10 | 28 | 1.1 | 0.04 | 392 | 15.68 | epyc9755 | 256 | 104G | 4.12 | 14:00:00 |
| ds_N28_g1.20 | 28 | 1.2 | 0.04 | 360 | 14.40 | epyc9755 | 256 | 104G | 3.79 | 13:00:00 |
| ds_N28_g1.50 | 28 | 1.5 | 0.02 | 676 | 13.52 | epyc9755 | 256 | 144G | 7.11 | 23:00:00 |
| ds_N28_g3.00 | 28 | 3.0 | 0.02 | 290 | 5.80 | epyc9755 | 256 | 96G | 3.05 | 10:00:00 |
| ds_N28_g4.00 | 28 | 4.0 | 0.01 | 430 | 4.30 | epyc9755 | 256 | 104G | 4.52 | 15:00:00 |
| ds_N32_g0.30 | 32 | 0.3 | 0.04 | 1536 | 61.44 | epyc9755 | 256 | 288G | 24.12 | 78:00:00 |
| ds_N32_g0.70 | 32 | 0.7 | 0.04 | 660 | 26.40 | epyc9755 | 256 | 160G | 10.36 | 34:00:00 |
| ds_N32_g0.80 | 32 | 0.8 | 0.04 | 580 | 23.20 | epyc9755 | 256 | 152G | 9.11 | 30:00:00 |
| ds_N32_g0.90 | 32 | 0.9 | 0.04 | 516 | 20.64 | epyc9755 | 256 | 136G | 8.10 | 26:00:00 |
| ds_N32_g1.00 | 32 | 1.0 | 0.04 | 468 | 18.72 | epyc9755 | 256 | 128G | 7.35 | 24:00:00 |
| ds_N32_g1.10 | 32 | 1.1 | 0.04 | 428 | 17.12 | epyc9755 | 256 | 128G | 6.72 | 22:00:00 |
| ds_N32_g1.20 | 32 | 1.2 | 0.04 | 384 | 15.36 | epyc9755 | 256 | 120G | 6.03 | 20:00:00 |
| ds_N32_g1.50 | 32 | 1.5 | 0.02 | 722 | 14.44 | epyc9755 | 256 | 176G | 11.34 | 37:00:00 |
| ds_N32_g3.00 | 32 | 3.0 | 0.02 | 308 | 6.16 | epyc9755 | 256 | 112G | 4.84 | 16:00:00 |
| ds_N32_g4.00 | 32 | 4.0 | 0.01 | 460 | 4.60 | epyc9755 | 256 | 128G | 7.22 | 24:00:00 |

## Design validation

Final local integration verification (2026-12-07):

- Python 3.14: all four new test modules, **129 passed, 1 native-only skipped**.
- Python 3.9.25: all ten new/modified Python files passed `py_compile`; three
  unittest modules ran **26 passed, 1 native-only skipped**. NumPy 2.0.2 /
  SciPy 1.13.1 were used for this runtime check.
- Windows-compatible existing correlator/operator/high-rank-runner/g-cal/
  stress/bracket regressions: **94 passed, 18 subtests passed**; nine
  native-dependent methods deselected. An earlier unscreened regression attempt
  confirmed that Linux `.so` loading fails on Windows (`WinError 193`); it is
  not native verification.
- Bash syntax and a real `DRY_RUN=1` invocation against deliberately unloadable
  mock libraries verified 70 commands, afterany dependency, two-ISA source
  hashes, receipt/lock handling, and no actual submission.
- Real N=3 Python g=1/g=4 staged sampling, paired window reconstruction and
  final-field/singlet-accumulator bit-exact continuation passed. Reviewable
  artifacts are in `campaigns/delta_s_validation_20261207/`: the production plan
  and `python_smoke/delta_s_scan_report.{json,md,csv}`. The tiny smoke has two
  statistically invalid points, zero missing/failed points; this is intentional.

Reproduce the complete new tests:

```bash
OPENBLAS_NUM_THREADS=1 python -B -m pytest -p no:cacheprovider -q \
  cluster/test_delta_s_scan.py cluster/test_delta_s_design.py \
  cluster/test_delta_s_chain_data.py cluster/test_delta_s_analysis.py
```

The dedicated design suite has 103 parametrized checks: all 70 geometry points, deterministic identities and scheduling, heavy-task pool restrictions, native-layout field counts including g=4, actual compiled operator-plan layouts, memory accounting, smoke shape, and synthetic held-out GEVP fits. Eleven additional cases run the full public focus-nine summary at N=8 for every coupling, plus N=32,g=0.3. These supply actual synthetic matrix curves with nonzero VEVs and a remaining constant pedestal, verify the point-split difference removes that pedestal, and require valid held-out `gevp_ps_diff` fits at the unchanged default `fit_tau_min=0.05`. The production difference shift begins at three lag indices and may become two to preserve anchor parity. No gap output is mocked. The suite passed under Python 3.12. Separately, Python 3.9 parsed both files and executed all 70 geometry/operator/field-layout/synthetic-GEVP checks plus deterministic scheduling. No native library was loaded for these design checks. They do not replace native smoke or production evidence.

