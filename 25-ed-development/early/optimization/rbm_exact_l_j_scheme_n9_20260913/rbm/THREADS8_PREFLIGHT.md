# N=9 exact-L outer-threading preflight

Date: 2026-09-14

## Implementation scope

`exact_l_n9_minimal_ec.jl` accepts `--solve-mode=serial|threads`; serial is the
default.  Threaded mode creates exactly five independent Julia tasks after the
single compact backend build: four four-state snapshot eigensolves in the
fixed coupling order `[-0.920,-0.9175,-0.9125,-0.910]`, followed by the
five-state query at `-0.915`.  All tasks are queued before fetch, and results
are fetched and consumed by immutable job index.  Snapshot basis construction,
RBM/EC projection, artifact writes, and every individual BlockLazy action
remain serial.

Each solve owns its Lanczos basis and temporary arrays.  The shared compact
backend is read-only during this phase; `CompactOperator` lift/restrict and
`BlockLazyOperator.mul!` allocate their work buffers per call.  Deployment
forces BLAS, OpenMP, MKL, and BLIS to one thread, avoiding nested parallelism.

The v5 summary adds `[solve_parallelism]` plus:

- concurrent exact-solve phase wall and process CPU;
- phase CPU/wall and summed-solve-wall/phase-wall ratios;
- sum of all five solve walls and the four snapshot solve walls;
- fixed task counts, configured concurrency, and start/finish Julia thread IDs;
- peak RSS immediately after the concurrent solve phase.

The physical sector, snapshot/query grids, adaptive 80-to-120 fallback,
four-state RBM/EC scope, fifth-state boundary check, and all certification gates
are unchanged.

## Local deterministic equivalence

The inexpensive harness wraps the real N=6 FourTower components in the same
matrix-free Lanczos contract used by N=9.  It compiles the shared path once,
then compares complete serial and threaded five-job batches and both resulting
reduced models.

```powershell
$env:JULIA_DEPOT_PATH='X:\research\SO5 DQCP fuzzy sphere\.julia-depot-write;X:\research\fuzzy sphere技术学习\.julia-depot'
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=8 `
  --project='optimization\science_first_repo_20260910\dqcp_reproduction' `
  'optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\test_exact_l_outer_threads.jl'
```

Result: 34/34 tests passed in 9.9 s.  The five threaded tasks started on Julia
threads `[2,3,6,7,4]`; serial/threaded exact energies were bitwise identical,
the maximum threaded normalized residual was `2.7504e-11`, and the minimum
paired subspace fidelity was `0.9999999999999956`.  The warmed small-N phase
walls were 0.1113 s serial and 0.1370 s threaded, with a threaded solve-wall
sum of 0.4086 s and process-CPU/wall ratio 2.280.  These tiny-system timings
validate execution and accounting only; they are not an N=9 speedup estimate.

## Isolated cluster-example submission

`clusterseu_exact_l_n9_threads8.slurm.sh` uses the create-only namespace
`dqcp_exactl_rbm_ec_n9_20260914_threads8_v1`, requests one task/eight physical
cores/64 GiB/four hours, and executes Julia/BLAS/OMP as `8/1/1`.  It passes
`--solve-mode=threads`, hashes the deployed control and sources, and requires
the result summary to report eight Julia threads, five solve tasks, at least
two observed task-start threads, disabled inner BlockLazy threading, and
`physics_pass=true`.

The control contains neither job 2257 nor its deployment/result namespace.
Independent review passed, `JULIA_EXCLUSIVE=0` leaves affinity under Slurm's
fat core mask, and remote Bash/runtime/source-hash preflights passed. The
submission command from the new deployment was executed exactly once:

```bash
sbatch /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/deployments/dqcp_exactl_rbm_ec_n9_20260914_threads8_v1/clusterseu_exact_l_n9_threads8.slurm.sh
```

Slurm returned job `2269`; its immediate state was `PENDING (Priority)`. No
continuous monitoring was performed.

Completion update: job 2269 later completed PASS with verified hashes and
empty stderr.  Runner/exact-phase walls were 358.481/88.716 s, process CPU was
670.100 s, and `Sys.maxrss()` was 7.150 GiB.  The follow-up bounded campaign
uses five rather than eight requested CPUs; see `../OPTIMIZATION_BRANCH_REPORT.md`.
