#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --nodelist=example-node-384-4
set -uo pipefail
DEPLOY=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round2_20260915
OUT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/b2b3_round3_20260916
mkdir -p $OUT
J=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=$DEPLOY/depot JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
{ date -u; hostname; md5sum $DEPLOY/models/O5Vector/src/exact_l.jl; } > $OUT/post_node.txt
echo "== unit: o5_exact_l (t4) =="
$J --startup-file=no --threads=4 --project=$DEPLOY $DEPLOY/test/o5_exact_l.jl 2>&1 | grep -E -A2 "Test Summary|did not pass"
echo "== unit: o5_parallel_assembly (t4) =="
$J --startup-file=no --threads=4 --project=$DEPLOY $DEPLOY/test/o5_parallel_assembly.jl 2>&1 | grep -E -A2 "Test Summary|did not pass"
echo "== unit: o5 (t4) =="
$J --startup-file=no --threads=4 --project=$DEPLOY -e 'using Test, LinearAlgebra, O5Vector, FuzzySphereCore; include(ARGS[1])' $DEPLOY/test/o5.jl 2>&1 | grep -E -A2 "Test Summary|did not pass" 
echo "== unit: o5_operator_checkpoint (t2) =="
$J --startup-file=no --threads=2 --project=$DEPLOY $DEPLOY/test/o5_operator_checkpoint.jl 2>&1 | grep -E -A2 "Test Summary|did not pass"
echo "== new N=6 t16 =="
$J --startup-file=no --threads=16 --project=$DEPLOY $DEPLOY/o5_ab.jl 6 $OUT/o5_new6_t16.jls
echo "== new N=6 t1 =="
$J --startup-file=no --threads=1 --project=$DEPLOY $DEPLOY/o5_ab.jl 6 $OUT/o5_new6_t1.jls
echo "== cmp old6(t16) vs new6(t16) =="
$J --startup-file=no --threads=1 --project=$DEPLOY $DEPLOY/cmp_ab.jl $OUT/o5_old6_t16.jls $OUT/o5_new6_t16.jls
echo "== cmp old6(t16) vs new6(t1) =="
$J --startup-file=no --threads=1 --project=$DEPLOY $DEPLOY/cmp_ab.jl $OUT/o5_old6_t16.jls $OUT/o5_new6_t1.jls
echo "== new N=8 t16 =="
/usr/bin/time -v $J --startup-file=no --threads=16 --project=$DEPLOY $DEPLOY/o5_ab.jl 8 $OUT/o5_new8_t16_b2b3.jls > $OUT/o5_new8_t16.log 2> $OUT/time_new8_t16.txt
cat $OUT/o5_new8_t16.log
grep -E "Maximum resident|Elapsed" $OUT/time_new8_t16.txt
echo "== cmp old8(t16) vs new8(t16) =="
$J --startup-file=no --threads=1 --project=$DEPLOY $DEPLOY/cmp_ab.jl $OUT/o5_old8_t16_b2b3.jls $OUT/o5_new8_t16_b2b3.jls
date -u > $OUT/POST_COMPLETE
