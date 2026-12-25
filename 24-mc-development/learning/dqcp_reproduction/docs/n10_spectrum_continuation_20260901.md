# SO(5) DQCP N=10 spectrum continuation audit — 2026-09-01

## Status

**Blocked before remote mutation.**  No spectrum job was submitted, cancelled, or
modified.  This is intentional: the required hash validation and Slurm inspection
cannot be performed from the current network location, so a resume would risk
duplicating an externally resumed task or overwriting a completed sector.

## Scope and invariants

- Model: four-flavor, half-filled `Sp(4) ~= SO(5)` DQCP at `N_orb=10` and
  `V/U=0.9437` (`v0=-0.9437` in the worker).
- Do **not** substitute any six-flavor O(5) vector-model fitted generator or
  coefficient data.
- Preserve the established `sector_01.csv`--`sector_12.csv` and every `.jls`.
- Completion requires 20 nonempty sector CSVs, each with 50 data rows, followed
  by the supplied merge and ordinal, representation/spin/parity comparison.

Remote checkpoint verification was unavailable. Local host diagnostics omitted.

## Mandatory recovery sequence (run only on a Slurm login/compute host that mounts the project)

```bash
cd /scratch/ed/fuzzy_sphere_so5_dqcp_20260830

# 1. Stop immediately if any checkpoint artifact has changed.
sha256sum -c project/dqcp_reproduction/docs/n10_checkpoint_sha256_20260831.txt

# 2. Establish the exact 20-sector manifest and look for external resumes.
find results/nm10_spectrum/sectors -maxdepth 1 -type f -name 'sector_*.csv' \
  -printf '%f %s bytes\n' | sort
squeue -h -o '%i|%j|%T|%a|%M|%l|%N|%R' -u "$USER"
sacct -n -X -S 2026-08-31 -o JobID,JobName%30,State,ExitCode,Start,End

# 3. For every sector CSV now present, require precisely 50 data rows before
#    treating it as complete; do not overwrite any existing output.
for n in $(seq -w 1 20); do
  f="results/nm10_spectrum/sectors/sector_${n}.csv"
  if [ -f "$f" ]; then
    printf '%s rows=' "$f"; awk 'END {print NR-1}' "$f"
  else
    printf '%s MISSING\n' "$f"
  fi
done
```

Only if the integrity check passes and no external job is running/completing a
missing sector, resume the exact missing index set.  With the checkpoint state
unchanged, that set is `13-20` and the authorized commands are:

```bash
cd /scratch/ed/fuzzy_sphere_so5_dqcp_20260830/project
SPEC_JOB=$(sbatch --parsable --array=13-20%1 dqcp_analysis/slurm_so5_dqcp_spectrum_n10_array.sh)
SPEC_MERGE=$(sbatch --parsable --dependency=afterok:$SPEC_JOB dqcp_analysis/slurm_so5_dqcp_spectrum_n10_merge.sh)
SPEC_COMPARE=$(sbatch --parsable --dependency=afterok:$SPEC_MERGE dqcp_analysis/slurm_so5_dqcp_spectrum_n10_compare.sh)
printf 'spectrum_array=%s merge=%s compare=%s\n' "$SPEC_JOB" "$SPEC_MERGE" "$SPEC_COMPARE"
```

When all three stages exit successfully, preserve the original result directory
and copy (not move) these stable artifacts into a timestamped distinct directory
such as `results/nm10_spectrum_continuation_20260901/`:

- the 20-sector manifest (filename, byte count, SHA-256, data-row count),
- `so5_nm10_full_spectrum.csv`,
- `so5_nm10_full_spectrum_comparison.csv`, and
- `so5_nm10_full_spectrum_summary.csv` plus the sector terminal residual lines.

The comparison script uses a fixed `group_energy_ordinal` pairing within each
`(SO(5) representation, spin, particle-hole parity)` group; report matched,
missing, and extra counts and the all-row mean/RMS/max absolute dimension
residuals.  Do not use nearest-neighbour rematching.

## No conclusions yet

There is no 20-sector manifest, merged spectrum, Table-VI comparison, or new
residual/convergence diagnostic because the remote artifacts cannot currently
be accessed.  No git commit was made.
