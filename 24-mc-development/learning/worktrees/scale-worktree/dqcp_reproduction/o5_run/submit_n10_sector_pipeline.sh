#!/usr/bin/env bash

# Submit the charge-block array and a strict afterok merge.  The array
# shares Confs between the two Ry sectors of each block, avoiding the largest
# duplication in the one-sector-per-task fallback.  Concurrency
# can be overridden without editing the Slurm script, for example:
#   O5_ARRAY_SPEC=1-5%1 ./submit_n10_sector_pipeline.sh

set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
array_spec=${O5_ARRAY_SPEC:-1-5%2}
job_root=${O5_SCALE_ROOT:-/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829}
cross_n_checkpoint_dir=${O5_CROSS_N_CHECKPOINT_DIR:-$job_root/results/nm8_seed_source_accel/worker_checkpoints}
require_cross_n_seed=${O5_REQUIRE_CROSS_N_SEED:-true}
case "${require_cross_n_seed,,}" in
  true|1|yes) require_cross_n_seed=true ;;
  false|0|no) require_cross_n_seed=false ;;
  *) echo "ERROR: O5_REQUIRE_CROSS_N_SEED must be true or false" >&2; exit 2 ;;
esac
if [[ -d "$cross_n_checkpoint_dir" ]]; then
  cross_n_checkpoint_dir=$(cd "$cross_n_checkpoint_dir" && pwd -P)
  export O5_CROSS_N_CHECKPOINT_DIR="$cross_n_checkpoint_dir"
elif [[ "$require_cross_n_seed" == true ]]; then
  echo "ERROR: required N=8 canonical seed checkpoint directory is missing: $cross_n_checkpoint_dir" >&2
  echo "Set O5_CROSS_N_CHECKPOINT_DIR to override, or O5_REQUIRE_CROSS_N_SEED=false to allow a random start." >&2
  exit 2
else
  echo "WARNING: N=8 seed directory missing; submitting with random starts because O5_REQUIRE_CROSS_N_SEED=false: $cross_n_checkpoint_dir" >&2
fi
export O5_REQUIRE_CROSS_N_SEED="$require_cross_n_seed"

array_job=$(sbatch --parsable --array="$array_spec" "$script_dir/slurm_n10_block_array_node1.sh")
array_job=${array_job%%;*}
merge_job=$(sbatch --parsable --dependency="afterok:$array_job" "$script_dir/slurm_n10_merge_node1.sh")
merge_job=${merge_job%%;*}

echo "sector_array_job=$array_job"
echo "merge_job=$merge_job dependency=afterok:$array_job"
