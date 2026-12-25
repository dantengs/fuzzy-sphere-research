# Submit the raw Exact-L calculation

Run this command on a Slurm login node inside the deployed repository (Python 3.9 or newer):

```sh
python3 cluster/submit_raw.py --model dqcp --N 8 --V0 -0.8904 --output /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/dqcp-n8-raw --plan
```

`--plan` is an optional preview. Remove it to submit the entire eight-job dependency graph in one command; no separate approval step is required. `--plan` queries partition availability but writes no output and submits no jobs. Couplings are always explicit; `V0=-0.8904` above is a requested calculation point, not an automatically selected critical coupling. The O5 equivalent is:

```sh
python3 cluster/submit_raw.py --model o5 --N 8 --U1 0.197 --h1=-0.0985 --output /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/o5-n8-raw
```

The raw workflow covers four physical sectors, not every Hilbert-space sector. It saves basis data, eigensystems, and two operator transitions; it does not run KK fitting or infer physical assignments from fitted gaps.

| Job | Required completed jobs |
|---|---|
| basis | none |
| sector scalar | basis |
| sector descendant | basis |
| sector stress | basis |
| sector vector | basis |
| transition generator | scalar, descendant |
| transition vector_insertion | scalar, vector |
| collect | all four sectors and both transitions |

The jobs invoke `experiments/raw_pipeline.jl CONFIG_PATH STAGE [ITEM]`. Independent sector jobs can run concurrently; each job receives a separate CPU and memory allocation. Dependency edges use `afterok` and `--kill-on-invalid-dep=yes`, so failed prerequisites cause waiting dependent jobs to be canceled by Slurm.

## State window and numerical controls

Defaults are `--initial-nev 24 --min-states 24 --guard 2 --max-states 512 --tol 1e-8 --atol 1e-7`. Each sector independently obtains at least the requested state count and adaptively closes its spectral boundary with guard states, including degenerate states at that boundary. `--guard` must be at least one. Optional `--energy-gap X` is measured from **that sector's own ground energy**, in raw Hamiltonian energy units, rather than from a common ground energy across sectors.

`--initial-nev` and `--max-states` are execution budgets. If the maximum budget is insufficient, the scientific stage retains partial raw states and fails; its manifest must not claim completion. Increasing the budget on an explicit resume permits further work on the same target window.

## Placement and resources

By default the submitter queries `sinfo` and explicitly requests **all UP partitions** whose maximum time accommodates the job. It does not merely rely on the cluster's default partition. For example, the normal and long partitions are both selected for a one-day request when both are UP and accept that time. An eight-day job automatically excludes a seven-day partition.

Use `--partition normal,long` to specify a comma-separated list, or `--nodelist NODE` to request a machine. Every explicitly requested partition must be UP and accept the requested time; incompatible explicit requests fail before submission.

Defaults per job are `--cpus 8 --mem 16G --time 1-00:00:00`. These are configurable allocations, not predictions of the memory required at a given N. Literal `--mem 0` (or `--sector-mem 0`) requests all memory on the allocated node under Slurm semantics; it is an allocation request, not a memory-use prediction. Basis, sector, and transition jobs also accept `--basis-cpus/--basis-mem/--basis-time`, `--sector-cpus/--sector-mem/--sector-time`, and `--transition-cpus/--transition-mem/--transition-time`. Collect uses the global allocation. Julia threads default to each job's CPU allocation; `--julia-threads` overrides this and cannot exceed an allocation. BLAS defaults to one thread (`--blas-threads 1`).

`--deploy /path/to/repository`, `--julia /path/to/julia`, and `--depot /path/to/depot` make runtime paths explicit. The default Julia executable is `/cluster/releases/current/software/julia/1.11.7/bin/julia`; the default depot is `DEPLOY/depot`. Paths are passed as quoted positional arguments without shell command interpolation.

Each job uses the existing `cluster/measure.py` wrapper. Resource records are written under `OUTPUT/telemetry/STAGE_ITEM/job-JOBID`, and Slurm stdout under `OUTPUT/scheduler/`. These wrapper CPU/RSS measurements do not require Slurm accounting or an available Slurm MaxRSS field.

## Resume and saved outputs

The submitter writes `OUTPUT/raw_config.toml` and updates `OUTPUT/scheduler_jobs.json` before and after each submission. To continue an interrupted submission or retry missing/failed work once:

```sh
python3 cluster/submit_raw.py --model dqcp --N 8 --V0 -0.8904 --output /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/dqcp-n8-raw --resume --max-states 768
```

A stage is reused when its `OUTPUT/manifests/KEY.toml` contains `complete = true` and the matching `scientific_config_sha256`. Keys are `basis`, `sector_scalar`, `sector_descendant`, `sector_stress`, `sector_vector`, `transition_generator`, `transition_vector_insertion`, and `collect`. The fingerprint covers model, N, couplings, minimum state count, guards, tolerances, and optional energy window. It excludes initial/max state budgets and resource settings, allowing those to change on resume. Changing a scientific target requires a new output directory.

Resume checks `squeue` for existing active jobs, including a job whose submission succeeded but whose reply was lost, and avoids duplicate submissions. It requires a successful queue query. If an active dependent job still references failed or replaced parents, wait for Slurm's invalid-dependency cancellation and resume again. A local advisory lock prevents concurrent submitters for the same output. There are no automatic unlimited retries or automatic resource increases. Completed manifests, rather than scheduler exit codes alone, establish scientific completion.

The flat TOML fields are `model`, `N`, model couplings (`V0` or `U1`, `h1`), `initial_nev`, `min_states`, `guard`, `max_states`, `tol`, `atol`, optional `energy_gap`, `output`, `julia_threads`, `blas_threads`, and `scientific_config_sha256`. Per-job Julia thread allocation is additionally passed by the batch launcher.

## Cheap scheduler tests

```sh
python3 -B -m unittest discover -s test -p test_submit_raw.py
```

These tests use fake `sinfo`, `squeue`, and `sbatch` responses with real temporary receipts. They cover the dependency graph, automatic/explicit partitions, node/resource options, partial submissions, active-job reuse, a lost submission response, complete-manifest reuse, larger execution budgets, and rejection of changed scientific targets. They never contact Slurm or run a physical calculation.

## Raw data for later KK analysis

`basis.jls` freezes the local highest-weight bases, including multiplicity-space gauges. Each `sectors/NAME_coordinates.jls` stores the actual coupled basis order and, for DQCP, the actual symmetry isometry. `sectors/NAME.jls` contains all solved labelled states, `published_indices`, the cutoff, and guards. Guards are retained for reuse; the last guard multiplet need not be complete, so its C2 residual is recorded without being advertised as a validated published state.

`transitions/generator.jls` and `transitions/vector_insertion.jls` contain complex matrices with target states as rows and source states as columns, including all saved guard vectors. They are uncalibrated: no fitted coefficients, lowering mask, KK threshold, or OPE ratio has been applied. Later analysis can select the published indices and perform those physical choices separately.

These Julia serialization artifacts must be read with the same Julia/package code version. Keep the deployed code frozen for a run and its resume. The current raw transition implementation can hold several candidate operators at once; stage memory requests must cover that allocation. The task graph is a scheduling capability, not a claim of 256-core speedup within one sector.
