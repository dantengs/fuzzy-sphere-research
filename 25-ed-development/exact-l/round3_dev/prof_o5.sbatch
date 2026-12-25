#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=0
#SBATCH --time=03:00:00
#SBATCH --nodelist=example-node-384-4
set -uo pipefail
D=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round3_dev_20260916
OUT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/round3_dev_20260916/prof
mkdir -p $OUT
J=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=$D/depot JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_EXCLUSIVE=0
{ date -u; hostname; } > $OUT/node.txt
$J --startup-file=no --threads=16 --project=$D $D/prof_alloc_o5.jl 6 1.0 > $OUT/prof_n6.log 2>&1
$J --startup-file=no --threads=16 --project=$D $D/prof_alloc_o5.jl 7 0.2 > $OUT/prof_n7.log 2>&1
$J --startup-file=no --threads=4 --track-allocation=user --project=$D $D/track_alloc_o5.jl 6 > $OUT/track_n6.log 2>&1
date -u > $OUT/COMPLETE
