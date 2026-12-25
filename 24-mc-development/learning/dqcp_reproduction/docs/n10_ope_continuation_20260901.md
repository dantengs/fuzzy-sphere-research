# N=10 SO(5) DQCP blocked-OPE continuation audit — 2026-09-01

## Scope and outcome

This audit covers only the N=10 four-flavour, half-filled Sp(4) `~= SO(5)`
blocked-OPE pipeline rooted at
`/scratch/ed/fuzzy_sphere_so5_dqcp_20260830`.  It does not alter the
spectrum pipeline, unrelated jobs, or any existing `.jls` checkpoint.

Remote checkpoint verification was unavailable. Local host diagnostics omitted.

## Last verified checkpoint and safe resume boundary

The retained 2026-08-31 checkpoint declares the following reusable remote
outputs:

- `results/nm10_ope_block/zero.csv`;
- `weight11_sector_{1,2,3}.csv` and the matching compact `.jls` files;
- `weight11_sector_{1,2,3}_states.jls` (large full-vector checkpoints).

The published SHA-256 manifest is
`dqcp_reproduction/docs/n10_checkpoint_sha256_20260831.txt`; it pins the
three completed sector CSV files, `zero.csv`, and the relevant source/scripts.
The large state-vector `.jls` files are intentionally preserved and are not
listed in that manifest.  Before any restart, verify this manifest from the
remote project root:

```bash
sha256sum -c project/dqcp_reproduction/docs/n10_checkpoint_sha256_20260831.txt
```

The only checkpoint-supported restart boundary is the serial array range
`4-8%1`.  Sector 4 had no resumable mid-operator state when the previous run
was stopped; sectors 5--8 were pending.  Do not rerun sectors 1--3, delete
their `.jls` files, or overwrite them.  Once the queue is reachable, first
inspect `squeue`/`sacct` and the final files for sectors 4--8.  Submit the
following only if none of those sectors is already running or complete:

```bash
cd /scratch/ed/fuzzy_sphere_so5_dqcp_20260830/project
OPE_JOB=$(sbatch --parsable --array=4-8%1 dqcp_analysis/slurm_so5_dqcp_ope_block_n10_array.sh)
OPE_MERGE=$(sbatch --parsable --dependency=afterok:$OPE_JOB dqcp_analysis/slurm_so5_dqcp_ope_block_n10_merge.sh)
OPE_ATLAS=$(sbatch --parsable --dependency=afterok:$OPE_MERGE dqcp_analysis/slurm_so5_dqcp_ope_atlas_n10_array.sh)
sbatch --dependency=afterok:$OPE_ATLAS dqcp_analysis/slurm_so5_dqcp_ope_atlas_n10_build.sh
```

The standard scripts write stable results under
`results/nm10_ope_block/{atlas_edges,ope_atlas}`.  A future rerun should use a
new sibling directory only if results already exist and must be retained; do
not overwrite a completed atlas without an explicit comparison/audit.

## Output classification (code audit)

| Output | Classification | Basis for the classification |
|---|---|---|
| `atlas_edges/density_edges_nm10_*.csv`: `raw_matrix_element_*` fields | Raw microscopic density (`GAMMA2`) matrix-element edge | Direct operator matrix element; no normalization applied to these fields. |
| Same edge files: `matrix_element*` and `abs_value` fields | Convention-normalized finite-size matrix-element edge | Divided only by `abs(<phi_00|n_00|vacuum>)`, labelled `density_phi00_vacuum_abs`. |
| `ope_atlas/ope_edges.csv` and `coverage.csv` | Provenance-preserving atlas of the convention-normalized edges | The Python builder copies the values and reports forward/backward Hermitian closure; it adds no CFT coefficient. |
| `zero.csv` `f_phi_phi_s*` and `f_phi_phi_stress*` | Code-defined finite-size convention estimator | They use the same density normalization; the stress field additionally carries the explicit `sqrt(15/8)` convention factor. |
| `so5_dqcp_ope_nm10_blocked.csv` | Convention-normalized blocked finite-size summary | Its `f` fields additionally use hard-coded `sqrt(2)`, `sqrt(3)`, or `sqrt(15/8)` factors.  The column value `normalization=paper_unit_2pt` is an implementation convention, not a demonstrated CFT/bootstrapped normalization. |

None of the above is a bootstrap-normalized OPE coefficient.  The extractor
sets `cft_prefactor_applied=false`, `primary_inference=none`, and provenance
ending in `no_CFT_prefactor`; the builder only copies any bootstrap fields
supplied in input and never invents a primary or bootstrap match.  Consequently
no CFT prefactor or primary label may be attached without a separate derivation.

## Intended merge/closure validation once remote work completes

1. Require `zero.csv`, compact sector `.jls`, full-state sector `.jls`, and
   sector CSV files for every sector 1--8; require matching `nm`, coupling,
   sector label, finite normalized states, and basis dimensions.
2. Run the merge only after all eight sector files exist.  It validates the
   expected target-sector assignments for the selected phi/current/tensor
   candidates.
3. Run all 80 atlas tasks (`8` sources x `L=0..9`).  The GAMMA2 rule maps
   `(P,X,Ry)` to `(-P,-X,(-1)^L Ry)`, so each declared pair should receive its
   reverse direction from the corresponding source task.
4. Build the atlas and require every edge to have both computed directions,
   `hermitian_error_kind=complex_conjugacy`, and finite residuals.  Treat a
   missing direction as missing data, never as zero.

## Local validation performed

`python -m unittest test_build_ope_atlas` ran in
`dqcp_reproduction/dqcp_analysis`: 6 tests passed.  This validates the local
fail-closed builder behaviour (endpoint resolution, direction pairing,
Hermitian comparison, and coverage reporting); it is not evidence that the
remote N=10 computations have completed.
