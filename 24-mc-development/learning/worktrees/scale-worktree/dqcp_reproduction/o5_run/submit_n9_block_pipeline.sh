#!/usr/bin/env bash

# Submit the dedicated N_orb=9 block array and strict afterok merge.  Neither
# stage passes cross-N options because the N=7 -> N=9 mapping is not certified.

set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

array_job=$(sbatch --parsable "$script_dir/slurm_n9_block_array_node1.sh")
array_job=${array_job%%;*}
merge_job=$(sbatch --parsable --dependency="afterok:$array_job" "$script_dir/slurm_n9_merge_node1.sh")
merge_job=${merge_job%%;*}

echo "n9_block_array_job=$array_job"
echo "n9_merge_job=$merge_job dependency=afterok:$array_job"
