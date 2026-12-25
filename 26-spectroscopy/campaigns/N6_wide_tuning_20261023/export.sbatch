#!/bin/bash
#SBATCH --job-name=N6wide_export
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/nfs/work/researcher/Tcc_N6_wide_tuning_20261023/export-%j.out
#SBATCH --error=/nfs/work/researcher/Tcc_N6_wide_tuning_20261023/export-%j.err
set -euo pipefail
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
RUN=/nfs/work/researcher/Tcc_N6_wide_tuning_20261023
SRC=/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1
test "$(cat /nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/COMMIT)" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$RUN"
date -u +%FT%TZ > export_started_utc.txt
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=4 \
  "$RUN/code/export_n6_affine.jl" "$SRC" "$RUN/export"
date -u +%FT%TZ > export_completed_utc.txt
