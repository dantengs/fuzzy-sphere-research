#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread --mem=100G
#SBATCH --exclude=epyc7j13-256-[0-2],xeon8474c-512-[0-1],xeon8488c-1536-0
#SBATCH --time=4-00:00:00
#SBATCH --job-name=Tcc_N6_L4all
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/n59L4_20261016-N6-%j.out
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh; export TCC_GIT_COMMIT=$(cat /nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/COMMIT); T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
J="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=64"; C=/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1; LG=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/n59L4_20261016-N6-$SLURM_JOB_ID
exec 9>/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N6.writer.lock; flock -n 9 || { echo OUTPUT_LOCKED; exit 73; }
echo "START N6 $(date -Is) $(hostname)"
for a in 1 2 3; do $T $J $C/bench/coverage_run.jl /nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N6_L4.toml 6.0 400 >> $LG.cov.log 2>&1 && { OK=1; break; }; echo "cov attempt $a failed"; sleep 30; done
[ -n "$OK" ] || { echo FAIL_COV; exit 1; }; grep -E "COVERAGE_DONE|primary" $LG.cov.log | tail -2
$T $J $C/bench/ope3_run.jl /nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N6/coverage_run.toml /nfs/work/researcher/Tcc_v0.0.1_20261011/results/ope3_20261016/N6 /nfs/work/researcher/Tcc_v0.0.1_20261011/review/ope3_20261012/prod.toml > $LG.ope3.log 2>&1 && grep OPE3_DONE $LG.ope3.log || { echo FAIL_OPE3; exit 1; }
$J $C/bench/parity_run.jl /nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N6/coverage_run.toml /nfs/work/researcher/Tcc_v0.0.1_20261011/results/parity_20261016/N6 targets > $LG.par.log 2>&1 && grep -E 'PARITY_DONE' $LG.par.log | tail -1 || { echo FAIL_PAR; exit 1; }
python3 $C/tools/ope3_parity_join.py /nfs/work/researcher/Tcc_v0.0.1_20261011/results/ope3_20261016/N6 /nfs/work/researcher/Tcc_v0.0.1_20261011/results/parity_20261016/N6 /nfs/work/researcher/Tcc_v0.0.1_20261011/results/parity_20261016/N6/ope3_phiphi_spin_parity.csv | tail -1
echo "JOB_DONE N6 $(date -Is)"
