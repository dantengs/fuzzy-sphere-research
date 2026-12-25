#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --mem=85G
#SBATCH --time=96:00:00
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/cov-%j.out
# Tcc v0.1.14 full recomputation: tune -> spectrum (all SO(5) pairs, both exchange parities,
# L = 0..4, windows extended until Delta >= DCUT or the sector is complete) -> targets -> KK -> OPE
# -> summary / physics report.   usage: sbatch [--nodelist=...] --job-name=... cov.sbatch "N" THREADS
# shared node: 64 cores, 85 GB per job (several N run side by side)
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
R=/nfs/work/researcher/Tcc_v0.0.1_20261011; cd $R; C=$R/code_${TCC_CODE:-v0115}/${TCC_CODE:-v0115}/Tcc_v0.0.1
export TCC_GIT_COMMIT=$(cat $R/code_${TCC_CODE:-v0115}/COMMIT)
NS="$1"; TH=${2:-64}; DCUT=8.0; KMAX=3000
O=$R/results/cov_v0114; mkdir -p $O; L=$R/logs/cov-$SLURM_JOB_ID
JL="$JULIA --startup-file=no --project=$TCC_PROJECT"
for N in $NS; do
  case $N in 5) NEV=30;; 6) NEV=40;; 7) NEV=60;; 8) NEV=80;; *) NEV=120;; esac
  sed -e "s#__N__#$N#; s#__OUT__#$O/N$N#; s#__NEV__#$NEV#g; s#__KKCACHE__#$R/kk_cache#" $C/configs/coverage_template.toml > $O/N$N.toml
  echo "== N$N nev0=$NEV threads=$TH $(date)"
  /usr/bin/time -v $JL --threads=$TH $C/bench/coverage_run.jl $O/N$N.toml $DCUT $KMAX > $L-N$N.log 2>&1 || echo "FAIL N$N"
  grep -E "COVERAGE|STAGE_DONE|TUNE .*final|Maximum resident|Elapsed \(|ERROR" $L-N$N.log | tail -30
  grep -E "^(g|F|alpha|singlet_tower_Delta|primary_candidates) " $O/N$N/physics_report.toml
done
echo COV_DONE
