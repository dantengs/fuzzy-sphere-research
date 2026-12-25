#!/usr/bin/env bash
# Run from the deployed source directory with: bash dqcp_v2/submit_current_repair.sh submit OUTDIR
set -euo pipefail

mode=${1:?expected submit, arm, or report}
output=$(realpath -m "${2:?expected campaign directory}")
script=$(realpath "$0")
py=${DQCP_V2_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD"

case "$mode" in
  arm)
    point=${3:?expected point}
    chains=${4:?expected chain count}
    arms=(main dt_half theta_deep)
    arm=${arms[${SLURM_ARRAY_TASK_ID:?}]}
    export NUMBA_CACHE_DIR="${TMPDIR:-/tmp}/so5_current_${USER}_${SLURM_JOB_ID}"
    mkdir -p "$NUMBA_CACHE_DIR"
    "$py" -u -B -m dqcp_v2.cluster_stage1_campaign --mode warmup-jit
    "$py" -u -B -m dqcp_v2.current_campaign --point "$point" --arm "$arm" --print-plan --chains "$chains"
    exec "$py" -u -B -m dqcp_v2.current_campaign --point "$point" --arm "$arm" \
      --out-dir "$output" --workers "${SLURM_CPUS_PER_TASK:?}" --chains "$chains"
    ;;
  report)
    point=${3:?expected point}
    exec "$py" -u -B -m dqcp_v2.current_reanalysis --campaign-root "$output" --point "$point" \
      --output "$output/reports/${point}_current.json"
    ;;
  submit)
    mkdir -p "$output/logs" "$output/reports"
    exec 9>"$output/submission.lock"
    flock -n 9
    receipt="$output/submission.tsv"
    touch "$receipt"
    submit_once() {
      local key=$1 id
      shift
      id=$(awk -v k="$key" '$1 == k {print $2}' "$receipt")
      if [[ -z "$id" ]]; then
        id=$(sbatch --parsable --partition=normal --nodes=1 --ntasks=1 --chdir="$PWD" "$@") || return 1
        id=${id%%;*}
        [[ "$id" =~ ^[0-9]+$ ]] || return 1
        printf '%s\t%s\t%s\n' "$key" "$id" "$(date -Is)" >> "$receipt" || return 1
      fi
      [[ "$id" =~ ^[0-9]+$ ]] || return 1
      printf '%s\n' "$id"
    }
    for point in N12_g1.0 N8_g1.0; do
      if [[ "$point" == N12_g1.0 ]]; then chains=1536; else chains=1024; fi
      jobs=$(submit_once "$point" --array=0-2 --job-name="ej_${point}" --cpus-per-task=96 \
        --hint=nomultithread --mem=96G --time=2-00:00:00 \
        --output="$output/logs/${point}_%A_%a.out" --error="$output/logs/${point}_%A_%a.err" \
        "$script" arm "$output" "$point" "$chains")
      submit_once "${point}_report" --dependency="afterany:$jobs" --job-name="ej_sum_${point}" \
        --cpus-per-task=1 --mem=3G --time=01:00:00 --output="$output/logs/${point}_report_%j.out" \
        "$script" report "$output" "$point"
    done
    cat "$receipt"
    ;;
  *) echo "unknown mode: $mode" >&2; exit 2 ;;
esac
