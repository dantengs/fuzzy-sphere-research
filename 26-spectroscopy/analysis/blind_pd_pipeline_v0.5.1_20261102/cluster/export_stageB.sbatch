#!/bin/bash
#SBATCH -J blindpd_exportB
#SBATCH -p normal
#SBATCH -N 1
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 03:00:00
#SBATCH -o /nfs/work/researcher/blind_pd_20261021/logs/exportB-%j.out
set -euo pipefail
J=/cluster/releases/current/software/julia/1.11.7/bin/julia
W=/nfs/work/researcher/blind_pd_20261021; R=/nfs/work/researcher/Tcc_XY_Missing_20261017/stageB
sha256sum $W/code/export_stageB.jl
for n in 5 6 7 8 9 10; do /usr/bin/time -f "half N$n %e s %M KB" $J --startup-file=no $W/code/export_stageB.jl $R/half/N$n $W/exportB/half/N$n; done
for n in 5 6 7; do /usr/bin/time -f "11 N$n %e s %M KB" $J --startup-file=no $W/code/export_stageB.jl $R/11/N$n $W/exportB/11/N$n; done
cd $W && tar czf exportB_half_11.tgz exportB && sha256sum exportB_half_11.tgz && ls -l exportB_half_11.tgz
echo EXPORT_B_DONE
