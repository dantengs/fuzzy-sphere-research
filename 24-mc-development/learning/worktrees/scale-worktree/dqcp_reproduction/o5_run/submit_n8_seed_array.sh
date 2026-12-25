#!/usr/bin/env bash

# Submit only the N_orb=8 canonical-seed source array.  This deliberately has
# no dependency on lower-N checkpoints and never passes cross-N seed options.

set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
seed_job=$(sbatch --parsable "$script_dir/slurm_n8_seed_array_node1.sh")
seed_job=${seed_job%%;*}

echo "n8_seed_array_job=$seed_job"
echo "canonical_seed_root=${O5_N8_SEED_RESULT_DIR:-${O5_SCALE_ROOT:-/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829}/results/nm8_seed_source_accel}/worker_checkpoints"
