#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --array=0-5%3
#SBATCH --job-name=ZhouOPEAtlas
#SBATCH --output=/nfs/work/researcher/ZhouOPE_v003_20260924/results/atlas-%A_%a.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_v003_20260924/results/atlas-%A_%a.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
ROOT=/nfs/work/researcher/ZhouOPE_v003_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PAIRS=(s0_s0 s0_s1 s0_s2 s1_s1 s1_s2 s2_s2)
PAIR=${PAIRS[$SLURM_ARRAY_TASK_ID]}
mkdir -p "$ROOT/locks" "$ROOT/results/n10_atlas_obs/edges"
exec 9>"$ROOT/locks/$PAIR.lock"
flock -n 9 || { echo "PAIR_BUSY $PAIR"; exit 1; }
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export OPE_OBS_RADIUS_SQUARED=10.0
echo "PAIR=$PAIR NODE=$(hostname) JOB=$SLURM_JOB_ID SCRIPT_SHA=$(sha256sum "$ROOT/scripts/ope_density_probe.jl" | cut -d' ' -f1)"
for rank in 0 1 2 3 4; do
  /usr/bin/time -f "RANK_COST pair=$PAIR rank=$rank elapsed_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S" \
  "$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=32 \
    "$ROOT/scripts/ope_density_probe.jl" 10 "$SOURCE/checkpoints/n10_g0p9437_k32" \
    "$ROOT/results/n10_atlas_obs" "$PAIR" "$rank" 32
done
count=$(find "$ROOT/results/n10_atlas_obs/edges" -maxdepth 1 -type f -name "${PAIR}_r*.csv" | wc -l)
test "$count" -eq 14 || { echo "EDGE_COUNT_FAIL $PAIR count=$count"; exit 2; }
sha256sum "$ROOT"/results/n10_atlas_obs/edges/"${PAIR}"_r*.csv > "$ROOT/results/n10_atlas_obs/${PAIR}.sha256"
printf 'status=complete\npair=%s\nedges=%s\nobservable_radius_squared=10\nscript_sha256=%s\n' \
  "$PAIR" "$count" "$(sha256sum "$ROOT/scripts/ope_density_probe.jl" | cut -d' ' -f1)" \
  > "$ROOT/results/n10_atlas_obs/${PAIR}.SUCCESS"
echo "PAIR_COMPLETE $PAIR edges=$count"
