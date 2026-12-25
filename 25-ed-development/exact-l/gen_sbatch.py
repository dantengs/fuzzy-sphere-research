import io, os
outdir = r"X:\research\fuzzy sphere计算优化\b2b3_cluster"
os.makedirs(outdir, exist_ok=True)

baseline = """#!/bin/bash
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
"""

post = """#!/bin/bash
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
$J --startup-file=no --threads=4 --project=$DEPLOY $DEPLOY/test/o5_exact_l.jl 2>&1 | grep -E "Test Summary|tests passed|Pass|Fail|Error" | tail -4
echo "== unit: o5_parallel_assembly (t4) =="
$J --startup-file=no --threads=4 --project=$DEPLOY $DEPLOY/test/o5_parallel_assembly.jl 2>&1 | grep -E "Test Summary|tests passed|Pass|Fail|Error" | tail -4
echo "== unit: o5 (t4) =="
$J --startup-file=no --threads=4 --project=$DEPLOY $DEPLOY/test/o5.jl 2>&1 | grep -E "Test Summary|tests passed|Pass|Fail|Error" | tail -4
echo "== unit: o5_operator_checkpoint (t2) =="
$J --startup-file=no --threads=2 --project=$DEPLOY $DEPLOY/test/o5_operator_checkpoint.jl 2>&1 | grep -E "Test Summary|tests passed|Pass|Fail|Error" | tail -4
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
"""

for name, content in (("b2b3_baseline.sbatch", baseline), ("b2b3_post.sbatch", post)):
    with io.open(os.path.join(outdir, name), "w", encoding="utf-8", newline="\n") as f:
        f.write(content)
    print("wrote", name, len(content))
