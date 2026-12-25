# N=6 multi-sector O(5) affine RBM pilot

This isolated bundle implements the frozen design in `DESIGN.md` and
`design.json`. It is intended for one audited Slurm job and has not been
submitted.

The scheduler-visible name is `o5_rbm_n6_ar2609_11675_v3` (model, RBM method,
system size, arXiv 2609.11675, version); the collision-free run ID remains
`o5_rbm_n6_20260912T082250Z_v3` and is recorded in every receipt/result root.

Frozen provenance is branch `codex/o5-rbm-pilot`, production-source SHA-256
`16750f5b91f8ec99a4eabb1e5976a20d427d8b43618c47305c62bfd48218e380`,
remote `Project.toml` SHA-256
`906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514`, and
remote `Manifest.toml` SHA-256
`228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d`.
`deployment_manifest.sha256` freezes the worker, Slurm harness, helper, design
documents, and an isolated read-only copy of that exact production source
because the remote Julia project does not contain the O(5) driver. The batch
receipt records these hashes again with Julia,
FuzzifiED, CPU allocation, node, BLAS, and thread settings.

The cluster run uses all ten production highest-weight sectors and reconstructs
the same deduplicated levels and `identify_cft_data` outputs as
`o5_vector_scan.jl`. Direct and RB timing queries are identical and are split
into five seeded, interleaved A/B blocks. Snapshot construction, matched online
timing, holdout validation, total workflow timing, and amortized break-even are
reported separately.

Run the local smoke test with the locked workspace Julia/depot:

```powershell
$env:JULIA_DEPOT_PATH = (Resolve-Path '..\..\..\.julia-depot').Path
$smokeId = Get-Date -AsUTC -Format 'yyyyMMddTHHmmssZ'
& '..\..\..\.runtime\julia-1.10.12\bin\julia.exe' --startup-file=no `
  --compiled-modules=no --threads=1 --project='..\..' `
  '.\o5_n6_multisector_rbm.jl' --mode=smoke --num-th=1 `
  --outdir=".\local_smoke\smoke_$smokeId"
```

Smoke mode is deliberately N=4 and uses dense Hermitian diagonalization to
check the affine/RB/observable pipeline; it is not evidence for the Linux
Julia 1.11.7 iterative eigensolver path. The final completed smoke is
`local_smoke/smoke_20260912T160000Z`: every smoke gate passed, including affine
action, adaptive multiplet-safe cutoffs, Ritz residuals, protected data, labels,
and slopes.

Exact deployment sequence for the main agent:

```powershell
Set-Location 'E:\CodeXFiles\fuzzy sphere技术学习\dqcp_reproduction\o5_run\rbm_n6_multisector_pilot_20260912'
.\deploy_submit.ps1 -Mode prepare
.\deploy_submit.ps1 -Mode test-only
.\deploy_submit.ps1 -Mode real -ConfirmRunId 'o5_rbm_n6_20260912T082250Z_v3'
```

`prepare` requires both remote deployment and result roots to be absent and
publishes through a unique staging directory. `test-only` verifies payload
hashes, deployed source/project hashes, Julia 1.11.7, FuzzifiED 1.3.0, module
state, and `sbatch --test-only`. `real` refuses to run without the test-only
receipt and exact run-ID confirmation, then submits exactly one non-array job.

The job writes machine-readable summaries, raw spectra/validation/timing CSVs,
minimal launch/runtime metadata, the Julia process memory snapshot when
available, final `sacct`, and a SHA-256 output manifest. Optional memory
telemetry is never a prerequisite for the physics calculation. It never
installs packages or changes the production project.
