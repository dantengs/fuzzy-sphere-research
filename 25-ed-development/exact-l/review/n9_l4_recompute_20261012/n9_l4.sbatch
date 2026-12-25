#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --mem=85G
#SBATCH --time=24:00:00
#SBATCH --job-name=Tcc_N9_L4_64c85G
#SBATCH --output=/nfs/work/researcher/Tcc_N9_L4_Recompute_20261012/logs/n9l4-%j.out
set -eo pipefail
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
set -u
R=/nfs/work/researcher/Tcc_N9_L4_Recompute_20261012
C=/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v0115/v0115/Tcc_v0.0.1
PY=/cluster/releases/current/software/python/3.13.15/bin/python3
cd "$R"
exec 9>"$R/.writer.lock"
flock -n 9 || exit 73
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=1 MKL_NUM_THREADS=16
unset JULIA_EXCLUSIVE
export TCC_GIT_COMMIT=6e2f75ef925f948d89c66496611316958bf7da47
test "$(cat /nfs/work/researcher/Tcc_v0.0.1_20261011/code_v0115/COMMIT)" = "$TCC_GIT_COMMIT"
test "$($PY "$C/tools/canonical_hash.py" tree "$C")" = b68f728b8a3fe9e59aad2f5691d292e78517b69a9390f2e9df50d952b360ecb7
sha256sum -c "$R/SHA256SUMS"
echo "N9_L4_START job=$SLURM_JOB_ID node=$SLURMD_NODENAME cpus=$SLURM_CPUS_PER_TASK mem=85G $(date -Is)"
for CASE in smoke_N4 smoke_N6 N9; do
  srun --ntasks=1 --cpus-per-task=64 --cpu-bind=cores "$PY" "$R/run_guard.py" --out "$R/telemetry/$CASE" --cores 64 --rss-gib 80 -- \
    /usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$R/recompute.jl" "$C" "$R/$CASE.toml" \
    > "$R/logs/$CASE-$SLURM_JOB_ID.log" 2>&1
  grep "L4_ALL_PASS" "$R/logs/$CASE-$SLURM_JOB_ID.log"
done
echo "N9_L4_DONE_NUMERICAL_GATES_PASS $(date -Is)"
