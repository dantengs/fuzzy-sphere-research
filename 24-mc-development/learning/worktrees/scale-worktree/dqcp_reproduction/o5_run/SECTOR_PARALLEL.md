# O(5) ED sector/block parallel pipeline

This pipeline is independent of the monolithic `o5_vector_scan.jl` entry
point.  It does not alter or stop an already running ED job.

## Execution units

Two compatible workers write the same output format:

- `o5_sector_task.jl`: one of the 10 highest-weight/Ry sectors per task.
  This exposes the most scheduling parallelism, but the two Ry sectors in a
  charge block construct duplicate `Confs` objects.
- `o5_block_task.jl`: one of the 5 charge blocks per task, with its two Ry
  sectors processed sequentially while sharing `Confs`.  This is the default
  production route because configuration construction is expensive and the
  largest memory object is not duplicated within a task.

Print deterministic manifests before submitting work:

```bash
julia --project=. o5_run/o5_sector_task.jl \
  --nm=10 --sector-mode=highest --list=true

julia --project=. o5_run/o5_block_task.jl \
  --nm=10 --sector-mode=highest --list=true
```

Each point is computed with only one large operator matrix resident at a
time: construct/solve/release `H`, then construct/measure/release `L2`, then
construct/measure/release `C2`.  The eigenvectors remain resident across the
three phases.  This lowers the peak relative to holding all three matrices
simultaneously and makes two block workers on one large-memory node more
plausible.

## Atomic checkpoints and merge contract

For a highest-weight `N_orb=10` run, task output is

```text
<outdir>/sector_parts/nm10_highest/
  sector_01/point_0001.csv
  sector_01/point_0001.done
  ...
  sector_10/point_0001.csv
  sector_10/point_0001.done
```

Both files are written through a temporary file followed by a same-directory
rename.  A worker skips a point only when both the CSV and completion marker
exist **and** the v2 marker passes all checks.  Its stable run signature covers
`states`, eigensolver tolerance and `ncv`, the model/worker/cross-N source
SHA-256 values, `Manifest.toml`, Julia and FuzzifiED versions, seed noise, and
the cross-N source contract.  The marker also records the completed CSV's
SHA-256.  Before skipping, the worker re-parses the marker and validates its
signature, CSV digest, sector/point identity, couplings, quantum numbers, and
row count.  Thus a restart recomputes at most the interrupted sector/point and
does not trust a partial, stale, or mismatched CSV.  Use `--force=true` only
when intentionally recomputing completed parts.

The merge is strict: it fails on a missing marker, missing part, changed
coupling, changed sector index, or unexpected schema.  It then invokes the
same `deduplicate_levels`, `identify_cft_data`, `write_scan`, and
`write_spectrum` functions as the monolithic route:

```bash
julia --project=. o5_run/o5_merge_sectors.jl \
  --nm=10 --sector-mode=highest \
  --states=14 --eig-tol=1e-9 --ncv=36 --seed-noise=1e-6 \
  --u-values=0.197 --h-values=-0.0985 \
  --outdir=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/results/nm10_block_array
```

Merge first verifies that every marker has the locally expected signature and
that all parts carry one identical signature; mixing results from a different
code, environment, solver configuration, or seed source fails closed.  Final
`scan`, `spectrum`, and `best` CSVs are each published by a same-directory
temporary-file rename, so an interrupted merge cannot leave a truncated final
file.

This is a completed-sector/point restart, not a continuation of an ARPACK
Krylov iteration.  An interruption during an eigensolve still recomputes that
one sector/point.

With `--save-ground=true`, a worker also atomically saves the most recent
ground vector under `<outdir>/worker_checkpoints/canonical_seeds/`.  It is
reused as the ARPACK initial vector for the next coupling point or a later
restart with the same physical sector.  The persisted coordinates are not raw
`Basis` indices: each group stores a representative bit configuration and its
physical amplitude.  On restart they are projected into the rebuilt Basis,
so arbitrary group signs/phases and ordering changes are handled safely.  The
seed accelerates convergence but is not itself treated as a completed result.
Before any seeded eigensolve requesting more than one eigenstate, the worker
adds a deterministic relative perturbation (`--seed-noise=1e-6` by default)
and renormalizes.  This prevents an exact ground-state seed from trapping a
multi-state Krylov solve in a one-dimensional invariant subspace.  If a seed
was saved but the CSV/marker publication was interrupted, the missing marker
forces recomputation and the saved seed is used for that retry.

For a cross-size start, first produce `N-2` ground seeds with the scanner's
checkpoint mode, then pass its checkpoint root:

```bash
--cross-n-checkpoint-dir=/path/to/n8_checkpoint \
--cross-n-relative-sign=1.0
```

The worker validates the source model/sector, projects a canonical worker seed
into the rebuilt `N-2` basis, and calls `o5_cross_n_seed.jl` to embed the
low-size state by an SO(5)-singlet rotational scalar pair.  For compatibility,
it can also read a scanner ground seed when that seed's strict Basis
fingerprint matches.  A missing/incompatible source seed falls back to a
random ARPACK start with a warning.  The production Slurm scripts expose the
same contract through `O5_CROSS_N_CHECKPOINT_DIR` and
`O5_CROSS_N_RELATIVE_SIGN`; cross-size seeding stays disabled when the former
is unset.

## Slurm route

`slurm_n10_block_array_node1.sh` is the recommended array.  Its checked-in
resource values (5 tasks, concurrency 2, 24 CPUs and 230 GiB per task) are a
starting profile, not a universal memory guarantee.  First run with `%1`,
record `MaxRSS`, and raise concurrency to `%2` only if two measured peaks fit
comfortably within the node's usable memory.  Every `#SBATCH` value remains
overridable with `sbatch` options.

The worker keeps Julia at one thread and uses FuzzifiED's OpenMP pool
explicitly:

```text
JULIA_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1
OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
OMP_DYNAMIC=false
OMP_PROC_BIND=close
OMP_PLACES=cores
OMP_WAIT_POLICY=PASSIVE
O5_SEED_NOISE=1e-6
```

The conservative submission and dependent merge are:

```bash
export O5_PROJECT_DIR=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/versions/dqcp_reproduction_<commit>
cd "$O5_PROJECT_DIR/o5_run"
O5_ARRAY_SPEC=1-5%1 ./submit_n10_sector_pipeline.sh
```

All Slurm entry points honor `O5_PROJECT_DIR`; set it to an immutable
version directory so an array cannot mix source revisions while it is queued.

For `N_orb=10`, the block worker, sector fallback, and merge now use
`$job_root/results/nm8_seed_source_accel/worker_checkpoints` as the default
cross-N canonical seed source.  Set `O5_CROSS_N_CHECKPOINT_DIR` to override
it.  Submission and each Slurm stage fail explicitly when the selected seed
directory is missing; `O5_REQUIRE_CROSS_N_SEED=false` is the only opt-out and
permits a clearly logged random start.  This keeps the worker and merge run
signatures on the same seed-source contract.

Generate that canonical N=8 source independently with:

```bash
export O5_PROJECT_DIR=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/versions/dqcp_reproduction_<commit>
cd "$O5_PROJECT_DIR/o5_run"
bash submit_n8_seed_array.sh
```

`slurm_n8_seed_array_node1.sh` is a `node1long` array `1-5%1` with 16 CPUs,
80 GiB, and a 24-hour limit per block.  It runs `N_orb=8`, `states=14`,
`tol=1e-9`, `ncv=36` at `(0.197,-0.0985)`, saves canonical ground seeds under
`$job_root/results/nm8_seed_source_accel/worker_checkpoints`, and deliberately
does not use cross-N initialization.  The equivalent direct submission is
`sbatch slurm_n8_seed_array_node1.sh`.

After a measured single-worker run, use `O5_ARRAY_SPEC=1-5%2`.  The merge is
submitted with `afterok`, so incomplete arrays cannot silently generate a
partial spectrum.  The one-sector fallback is
`slurm_n10_sector_array_node1.sh` and accepts an override such as
`sbatch --array=1-10%1 ...`.

## Small-size equivalence check

The strict comparison uses identical parameters on both entry points:
`N_orb=4`, highest-weight mode, `states=14`, `tol=1e-9`, `ncv=36`,
`num_th=2`, and `(U1,h1)=(0.197,-0.0985)`.  Both produced 111 raw rows.  The
monolithic and merged results respectively gave
`Q=0.08345240529956255`/`0.08345240529956043` and
`alpha=13.830133082995149`/`13.830133082995243`.  The first 42 common unique
levels had maximum differences `1.50e-15` in energy, `1.33e-14` in L2,
`1.78e-14` in C2, and no spin/representation/parity mismatch.

The independent ARPACK calls selected different vectors at the requested
14-state cutoff in one degenerate sector: one run reported 52 unique rows and
the other 53, with the sole extra row at energy `0.4454435266218306`
(`ell=3`, `C2=6`).  This is cutoff-subspace nondeterminism, not a worker or
merge transformation; it does not affect the identified low CFT data.  The
regression in `test/test_sector_parallel.jl` therefore computes each
eigensystem once and feeds the exact same vectors through the conventional
three-matrix classification and the phased low-memory classification.  It
checks all 111 raw rows, 53 unique rows, quantum labels, and CFT observables;
the current run passes all 1496 assertions.

The checkpoint-contract regression adds 12 assertions for signature changes,
CSV tampering, seed-without-marker recovery, deterministic noise, malformed
seed payload fallback, and cross-N construction failure fallback.  A complete
five-block `N_orb=4`, `states=8` CLI run and strict merge produced 64 raw rows,
36 unique rows, and `Q=0.083452`; changing the core source made merge reject
the old parts, after which workers recomputed them.  Removing one marker while
leaving its seed and CSV caused only that sector to hot-start and recompute.
