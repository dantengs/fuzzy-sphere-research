#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --exclude=example-node-384-0
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=exact-l-probe-%j.out
#SBATCH --error=exact-l-probe-%j.err

# One task per invocation; select 8/16/32 CPUs and the same node model at submission.
set -euo pipefail
[[ "$#" -eq 2 ]] || { echo 'usage: sbatch exact_l_resource_probe.sbatch DEPLOY OUTPUT_BASE' >&2; exit 2; }
[[ "${SLURM_JOB_ID:-}" =~ ^[0-9]+$ ]] || { echo 'Slurm allocation required' >&2; exit 2; }
[[ "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]] || exit 2
CORES="$SLURM_CPUS_PER_TASK"
[[ "${SLURM_NNODES:-1}" -eq 1 && "${SLURM_NTASKS:-1}" -eq 1 ]] || { echo 'one node and one task required' >&2; exit 2; }
if scontrol show hostnames "${SLURM_JOB_NODELIST:?}" | grep -Fxq example-node-384-0; then
    echo 'protected node is excluded from this probe' >&2; exit 2
fi
DEPLOY="$(realpath -e -- "$1")"
OUTPUT_BASE="$(realpath -m -- "$2")"
case "$OUTPUT_BASE/" in "$DEPLOY/"*) echo 'output must be outside deployment' >&2; exit 2;; esac
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
MEASURE="$DEPLOY/cluster/measure.py"
DRIVER="$DEPLOY/experiments/exact_l_resource_probe.jl"
[[ -x "$JULIA" && -f "$MEASURE" && -f "$DRIVER" && -f "$DEPLOY/Manifest.toml" ]] || exit 2
mkdir -p -- "$OUTPUT_BASE"
OUTPUT_BASE="$(realpath -e -- "$OUTPUT_BASE")"
case "$OUTPUT_BASE/" in "$DEPLOY/"*) echo 'resolved output must be outside deployment' >&2; exit 2;; esac
RUN_DIR="$OUTPUT_BASE/probe_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID:-single}_r${SLURM_RESTART_COUNT:-0}"
mkdir -- "$RUN_DIR"
mkdir -- "$RUN_DIR/depot" "$RUN_DIR/telemetry"
export JULIA_DEPOT_PATH="$RUN_DIR/depot:${EXACT_L_PROBE_DEPOT:-$DEPLOY/depot}:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:"
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_EXCLUSIVE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{
    date -u
    hostname
    lscpu
    scontrol show job "$SLURM_JOB_ID"
    sha256sum -- "$DRIVER" "$DEPLOY/Manifest.toml" "$DEPLOY/packages/FuzzySphereCore/src/solvers.jl"
    printf 'probe_n=%s\nprobe_l=%s\nprobe_nev=%s\nrepetitions=%s\n' \
        "${EXACT_L_PROBE_N:-6}" "${EXACT_L_PROBE_L:-0}" "${EXACT_L_PROBE_NEV:-12}" "${EXACT_L_PROBE_REPETITIONS:-3}"
} > "$RUN_DIR/node.txt" 2>&1
set +e
srun --exact --nodes=1 --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
    python3 "$MEASURE" --bind-physical --output "$RUN_DIR/telemetry" --cpus "$CORES" -- \
    "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
    --project="$DEPLOY" "$DRIVER" "$RUN_DIR/results" > "$RUN_DIR/process.log" 2>&1
RC=$?
set -e
printf 'exit_code=%s\nfinished_utc=%s\n' "$RC" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$RUN_DIR/process_status.txt"
exit "$RC"
