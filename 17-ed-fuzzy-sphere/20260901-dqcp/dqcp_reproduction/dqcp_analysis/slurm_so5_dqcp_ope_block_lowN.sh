#!/usr/bin/env bash
#SBATCH --job-name=dqcp_ope_block_test
#SBATCH --partition=node0long
#SBATCH --nodelist=node0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope_block_test_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope_block_test_%j.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/node2/ssd/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
nm="${NM:-6}"
states="${NSTATES:-8}"
save_all_states="${SAVE_ALL_STATES:-false}"
result_dir="$job_root/results/block_ope_nm${nm}_job${SLURM_JOB_ID}"
script="$project_dir/dqcp_analysis/so5_dqcp_ope_block.jl"
original="$project_dir/dqcp_analysis/so5_dqcp_ope.jl"

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores

mkdir -p "$result_dir"
echo "job_id=$SLURM_JOB_ID node=$(hostname) N=$nm states=$states save_all_states=$save_all_states threads=$SLURM_CPUS_PER_TASK"
echo "blocked_sha256=$(sha256sum "$script" | awk '{print $1}')"
raw_resources="$result_dir/resources_process.csv"
printf 'stage,wall_seconds,peak_rss_kib,exit_code\n' > "$raw_resources"

run_timed() {
  local label="$1"
  shift
  local start_ns end_ns pid rss peak_rss rc wall_seconds
  echo "stage=$label started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  start_ns="$(date +%s%N)"
  "$@" &
  pid=$!
  peak_rss=0
  while kill -0 "$pid" 2>/dev/null; do
    rss="$(ps --no-headers -o rss= -p "$pid" | tr -d ' ' || true)"
    if [[ "$rss" =~ ^[0-9]+$ ]] && (( rss > peak_rss )); then
      peak_rss="$rss"
    fi
    sleep 0.2
  done
  set +e
  wait "$pid"
  rc=$?
  set -e
  end_ns="$(date +%s%N)"
  wall_seconds="$(awk -v start="$start_ns" -v end="$end_ns" 'BEGIN { printf "%.6f", (end-start)/1e9 }')"
  printf '%s,%s,%s,%s\n' "$label" "$wall_seconds" "$peak_rss" "$rc" >> "$raw_resources"
  echo "stage=$label finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  return "$rc"
}

run_timed monolithic \
  "$julia_bin" --threads=1 --startup-file=no --project="$project_dir" \
  "$original" --nm="$nm" --states="$states" --num-th="$SLURM_CPUS_PER_TASK" \
  --out="$result_dir/so5_dqcp_ope_nm${nm}_monolithic.csv"

run_timed zero \
  "$julia_bin" --threads=1 --startup-file=no --project="$project_dir" \
  "$script" --stage=zero --nm="$nm" --states="$states" \
  --num-th="$SLURM_CPUS_PER_TASK" --outdir="$result_dir"

for sector in 1 2 3 4 5 6 7 8; do
  run_timed "sector_${sector}" \
    "$julia_bin" --threads=1 --startup-file=no --project="$project_dir" \
    "$script" --stage=sector --nm="$nm" --states="$states" \
    --sector-index="$sector" --num-th="$SLURM_CPUS_PER_TASK" \
    --save-all-states="$save_all_states" \
    --outdir="$result_dir"
done

run_timed merge \
  "$julia_bin" --threads=1 --startup-file=no --project="$project_dir" \
  "$script" --stage=merge --nm="$nm" --states="$states" \
  --num-th="$SLURM_CPUS_PER_TASK" --outdir="$result_dir"

csv_value() {
  local path="$1"
  local key="$2"
  awk -F, -v key="$key" '
    NR == 1 { for (i=1; i<=NF; i++) if ($i == key) column=i; next }
    NR == 2 { if (!column) exit 2; print $column; exit }
  ' "$path"
}

mono_csv="$result_dir/so5_dqcp_ope_nm${nm}_monolithic.csv"
block_csv="$result_dir/so5_dqcp_ope_nm${nm}_blocked.csv"
resources="$result_dir/resources.csv"
printf 'nm,variant,stage,wall_seconds,peak_rss_kib,basis_dimension,nnz\n' > "$resources"
while IFS=, read -r stage wall peak exit_code; do
  [[ "$stage" == "stage" ]] && continue
  if [[ "$stage" == "monolithic" ]]; then
    variant=monolithic
    basis_dimension="$(csv_value "$mono_csv" basis_weight11_dim)"
    nnz="$(csv_value "$mono_csv" h_nnz_weight11)"
  elif [[ "$stage" == "zero" ]]; then
    variant=blocked
    even_dim="$(csv_value "$result_dir/zero.csv" basis_even_dim)"
    phi_dim="$(csv_value "$result_dir/zero.csv" basis_phi00_dim)"
    basis_dimension=$(( even_dim > phi_dim ? even_dim : phi_dim ))
    even_nnz="$(csv_value "$result_dir/zero.csv" h_nnz_even)"
    phi_nnz="$(csv_value "$result_dir/zero.csv" h_nnz_phi00)"
    nnz=$(( even_nnz > phi_nnz ? even_nnz : phi_nnz ))
  elif [[ "$stage" == sector_* ]]; then
    variant=blocked
    sector="${stage#sector_}"
    basis_dimension="$(csv_value "$result_dir/weight11_sector_${sector}.csv" basis_dim)"
    nnz="$(csv_value "$result_dir/weight11_sector_${sector}.csv" h_nnz)"
  else
    variant=blocked
    basis_dimension="$(csv_value "$block_csv" max_weight11_sector_dim)"
    nnz=0
  fi
  printf '%s,%s,%s,%s,%s,%s,%s\n' \
    "$nm" "$variant" "$stage" "$wall" "$peak" "$basis_dimension" "$nnz" >> "$resources"
done < "$raw_resources"

echo "result_dir=$result_dir"
