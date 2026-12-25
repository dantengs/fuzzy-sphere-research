#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=340G
#SBATCH --time=24:00:00
#SBATCH --job-name=Tcc_j5redo
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/j5redo-%j.out
# Re-run J5 of Job 3333 (N11 targets + KK with the legacy calibration gate + OPE on the J1 spectrum)
# with Tcc v0.1.15 (J5 failed under v0.1.11: Krylov dimension cap 100 < 108 states), then compare
# the KK projected states with the n11 production exports (Job 3270 flow).
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
R=/nfs/work/researcher/Tcc_v0.0.1_20261011; cd $R; C=$R/code_${TCC_CODE:-v0115}/${TCC_CODE:-v0115}/Tcc_v0.0.1
export TCC_GIT_COMMIT=$(cat $R/code_${TCC_CODE:-v0115}/COMMIT)
JL="$JULIA --startup-file=no --project=$TCC_PROJECT"; T="/usr/bin/time -v"
O=$R/results/final2_3333; L=$R/logs/j5redo-$SLURM_JOB_ID
PROD=${PROD:-/nfs/work/researcher/Zhou005_N11Complete_20261010/production/results}
$T $JL --threads=128 $C/bin/tcc.jl $O/n11.toml > $L-n11kk.log 2>&1 || echo "FAIL J5"
grep -E "STAGE_DONE|STAGE_SKIP|Maximum resident|Elapsed \(|ERROR" $L-n11kk.log
$JL $C/bench/cmp_kk.jl $O/n11 $PROD
grep -E "^(g|alpha|singlet_tower_Delta|f_phi_phi_J|f_phi_phi_T_half|primary_candidates) " $O/n11/physics_report.toml
echo J5REDO_DONE
