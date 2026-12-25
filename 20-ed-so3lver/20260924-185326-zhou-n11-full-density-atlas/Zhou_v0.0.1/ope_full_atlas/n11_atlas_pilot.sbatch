#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --job-name=ZhouN11AtlasPair
#SBATCH --output=/nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924/results/pilot-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924/results/pilot-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PAIR=$(printenv PAIR || true)
if [ -z "$PAIR" ]; then PAIR=s1_s1; fi
case "$PAIR" in
  s0_s0|s0_s1|s0_s2|s1_s1|s1_s2|s2_s2) ;;
  *) echo "invalid PAIR: $PAIR" >&2; exit 2 ;;
esac
mkdir -p "$ROOT/results/edges" "$ROOT/locks"
exec 9>"$ROOT/locks/$PAIR.lock"
flock -n 9 || { echo "PAIR_BUSY $PAIR"; exit 1; }
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
echo "PAIR=$PAIR NODE=$(hostname) JOB=$SLURM_JOB_ID SCRIPT_SHA=$(sha256sum "$ROOT/scripts/n11_density_atlas.jl" | cut -d' ' -f1)"
start_epoch=$(date +%s)
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=32 \
  "$ROOT/scripts/n11_density_atlas.jl" "$SOURCE/checkpoints/n11_gstar_k40" \
  "$ROOT/results" "$PAIR" 32 &
julia_pid=$!
sampled_hwm_kib=0
while kill -0 "$julia_pid" 2>/dev/null; do
  hwm=$(awk '$1 == "VmHWM:" { print $2 }' "/proc/$julia_pid/status" 2>/dev/null || true)
  state=$(awk '$1 == "State:" { print $2 }' "/proc/$julia_pid/status" 2>/dev/null || true)
  if [[ "$hwm" =~ ^[0-9]+$ ]] && (( hwm > sampled_hwm_kib )); then
    sampled_hwm_kib=$hwm
  fi
  if [ "$state" = "Z" ]; then break; fi
  sleep 1
done
set +e
wait "$julia_pid"
julia_exit=$?
set -e
elapsed=$(( $(date +%s) - start_epoch ))
echo "PAIR_COST pair=$PAIR elapsed_s=$elapsed sampled_proc_VmHWM_kib=$sampled_hwm_kib julia_exit=$julia_exit"
if [ "$julia_exit" -ne 0 ]; then exit "$julia_exit"; fi
test -f "$ROOT/results/$PAIR.SUCCESS"
