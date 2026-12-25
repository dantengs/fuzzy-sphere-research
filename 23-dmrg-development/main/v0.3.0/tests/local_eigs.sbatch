#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=status-%j
set -euo pipefail
ulimit -c 0
umask 077
export PATH=/work/example/dqcp_dmrg/venv_block2/bin:/cluster/releases/current/software/julia/1.11.7/bin:$PATH
export PYTHONPATH="$PWD" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export JULIA_NUM_THREADS=1 JULIA_PKG_OFFLINE=true JULIA_LOAD_PATH=@:@stdlib JULIA_PROJECT=/work/example/dqcp_dmrg/v0.0.1
export JULIA_DEPOT_PATH=$PWD/isolated_depot:/work/example/dqcp_dmrg/depot:/work/example/fuzzy_sphere_o5_paper_scale_20260829/depot:/work/example/Zhou_v0.0.1/depot
mkdir -p isolated_depot
sha256sum --quiet -c inputs.sha256
root="local-$SLURM_JOB_ID"
python -Bu tests/local_eigs.py "$1" "$2" "$root" > "$root.log"
grep -a '^COMPLETE ' "$root.log"
