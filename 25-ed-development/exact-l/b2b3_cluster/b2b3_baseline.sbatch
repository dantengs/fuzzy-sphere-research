#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=0
#SBATCH --time=02:00:00
#SBATCH --nodelist=example-node-384-4
set -uo pipefail
DEPLOY=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round2_20260915
OUT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/b2b3_round3_20260916
mkdir -p $OUT
J=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=$DEPLOY/depot JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
{ date -u; hostname; md5sum $DEPLOY/models/O5Vector/src/exact_l.jl; } > $OUT/baseline_node.txt
echo "== baseline N=6 t16 =="
$J --startup-file=no --threads=16 --project=$DEPLOY $DEPLOY/o5_ab.jl 6 $OUT/o5_old6_t16.jls
echo "== baseline N=8 t16 =="
/usr/bin/time -v $J --startup-file=no --threads=16 --project=$DEPLOY $DEPLOY/o5_ab.jl 8 $OUT/o5_old8_t16_b2b3.jls > $OUT/o5_old8_t16.log 2> $OUT/time_old8_t16.txt
cat $OUT/o5_old8_t16.log
grep -E "Maximum resident|Elapsed" $OUT/time_old8_t16.txt
date -u > $OUT/BASELINE_COMPLETE
