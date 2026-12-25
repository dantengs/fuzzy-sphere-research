#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread --mem=100G
#SBATCH --exclude=epyc7j13-256-[0-2],xeon8474c-512-[0-1],xeon8488c-1536-0
#SBATCH --time=5-00:00:00
#SBATCH --job-name=Tcc_ope3_N11
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/ope3_20261012-%j-N11.out
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
export TCC_GIT_COMMIT="$(cat /nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/COMMIT)"
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
JL="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=64 /nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/bench/ope3_run.jl"
echo "== N11 $(date -Is)"; $T $JL /nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N11/coverage_run.toml /nfs/work/researcher/Tcc_v0.0.1_20261011/results/ope3_20261012/N11 /nfs/work/researcher/Tcc_v0.0.1_20261011/review/ope3_20261012/prod.toml > /nfs/work/researcher/Tcc_v0.0.1_20261011/logs/ope3_20261012-$SLURM_JOB_ID-N11.log 2>&1 && grep OPE3_DONE /nfs/work/researcher/Tcc_v0.0.1_20261011/logs/ope3_20261012-$SLURM_JOB_ID-N11.log || echo FAIL_N11
echo OPE3_JOB_END $(date -Is)
