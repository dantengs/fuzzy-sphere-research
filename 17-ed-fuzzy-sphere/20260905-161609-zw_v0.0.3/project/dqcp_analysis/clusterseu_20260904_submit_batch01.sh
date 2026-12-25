#!/usr/bin/env bash
# Fixed first wave only: spectrum 14..20 afterok chain, and OPE 5/6.
# OPE 7/8 require a later independent review and are NOT submitted here.
set -euo pipefail
[[ $# -eq 0 ]] || { echo 'This fixed batch submitter takes no arguments' >&2; exit 2; }
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
scripts="$project_dir/dqcp_analysis"
batch=20260904_batch01
excluded=example-node-384-4
receipt="$job_root/logs/clusterseu_prod_${batch}_submissions.tsv"
deployment="$project_dir/docs/clusterseu_20260904_batch01_deployment.sha256"
cd "$job_root"
sha256sum -c "$deployment"
[[ ! -e "$receipt" && ! -L "$receipt" ]] || { echo "REFUSE existing submission receipt: $receipt" >&2; exit 2; }
for sector in 14 15 16 17 18 19 20; do
  candidate="$job_root/results/clusterseu_prod_${batch}_spec_s${sector}"
  [[ ! -e "$candidate" && ! -L "$candidate" ]] || { echo "REFUSE existing run: $candidate" >&2; exit 2; }
  [[ ! -e "$job_root/results/nm10_spectrum/sectors/sector_${sector}.csv" ]] || { echo "REFUSE duplicate spectrum $sector" >&2; exit 2; }
done
for sector in 5 6 7 8; do
  candidate="$job_root/results/clusterseu_prod_${batch}_ope_s${sector}"
  [[ ! -e "$candidate" && ! -L "$candidate" ]] || { echo "REFUSE existing run: $candidate" >&2; exit 2; }
  for suffix in .csv .jls _states.jls; do
    [[ ! -e "$job_root/results/nm10_ope_block/weight11_sector_${sector}${suffix}" ]] || { echo "REFUSE duplicate OPE $sector" >&2; exit 2; }
  done
done

sbatch --test-only --kill-on-invalid-dep=yes --exclude="$excluded" \
  --export="ALL,SECTOR=14,RUN_ROOT=$job_root/results/clusterseu_prod_${batch}_spec_s14" \
  "$scripts/clusterseu_20260904_spectrum.slurm.sh"
sbatch --test-only --exclude="$excluded" \
  --export="ALL,SECTOR=5,RUN_ROOT=$job_root/results/clusterseu_prod_${batch}_ope_s5" \
  "$scripts/clusterseu_20260904_ope.slurm.sh"

# Reserve the receipt with noclobber before any real submission; never retry a
# partially submitted batch by running this file again. Inspect this receipt.
set -o noclobber
exec 3> "$receipt"
printf 'kind\tsector\tjob_id\trun_root\tpredecessor_job\texcluded_node\n' >&3
previous_job=''
previous_root=''
for sector in 14 15 16 17 18 19 20; do
  run_root="$job_root/results/clusterseu_prod_${batch}_spec_s${sector}"
  export_spec="ALL,SECTOR=$sector,RUN_ROOT=$run_root"
  dependency=()
  if [[ -n "$previous_job" ]]; then
    export_spec+=",PREV_RUN_ROOT=$previous_root"
    dependency=("--dependency=afterok:$previous_job")
  fi
  raw_id=$(sbatch --parsable --kill-on-invalid-dep=yes --exclude="$excluded" \
    --job-name="dqcp_prod_spec_s${sector}" --export="$export_spec" \
    "${dependency[@]}" "$scripts/clusterseu_20260904_spectrum.slurm.sh")
  job_id="${raw_id%%;*}"
  [[ "$job_id" =~ ^[0-9]+$ ]] || { echo "Ambiguous submission response: $raw_id; inspect queue, do not retry" >&2; exit 3; }
  printf 'spectrum\t%s\t%s\t%s\t%s\t%s\n' "$sector" "$job_id" "$run_root" "$previous_job" "$excluded" >&3
  printf 'SUBMITTED spectrum sector=%s job_id=%s predecessor=%s run_root=%s\n' "$sector" "$job_id" "$previous_job" "$run_root"
  previous_job="$job_id"
  previous_root="$run_root"
done
for sector in 5 6; do
  run_root="$job_root/results/clusterseu_prod_${batch}_ope_s${sector}"
  raw_id=$(sbatch --parsable --exclude="$excluded" --job-name="dqcp_prod_ope_s${sector}" \
    --export="ALL,SECTOR=$sector,RUN_ROOT=$run_root" "$scripts/clusterseu_20260904_ope.slurm.sh")
  job_id="${raw_id%%;*}"
  [[ "$job_id" =~ ^[0-9]+$ ]] || { echo "Ambiguous submission response: $raw_id; inspect queue, do not retry" >&2; exit 3; }
  printf 'ope\t%s\t%s\t%s\t\t%s\n' "$sector" "$job_id" "$run_root" "$excluded" >&3
  printf 'SUBMITTED ope sector=%s job_id=%s run_root=%s\n' "$sector" "$job_id" "$run_root"
done
exec 3>&-
printf 'FIRST_WAVE_SUBMITTED receipt=%s excluded_node=%s\n' "$receipt" "$excluded"
