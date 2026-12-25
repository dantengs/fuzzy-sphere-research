#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
hostname
date -Iseconds
source /work/example/Tcc_env_20261112/environment.sh
export TCC_SOURCE_FILE=/work/example/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OUT="$PWD/$2-$SLURM_JOB_ID"
mkdir "$OUT"
sha256sum --quiet -c inputs.sha256
sha256sum inputs.sha256
if [[ "$1" == 10 ]];then sha256sum --quiet -c pilot.sha256; fi
"$JULIA" --version
/usr/bin/python3 -Bu timed.py "$2" -- "$JULIA" --startup-file=no --project="$TCC_PROJECT" \
    --threads="$SLURM_CPUS_PER_TASK" reference.jl "$@"
date -Iseconds
