#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=175G
#SBATCH --distribution=block:block
#SBATCH --time=2-00:00:00
#SBATCH --job-name=stf_E3b
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025/logs/%x-%j.out
# Job E3b (example-node-384-3 socket1; submit after E3a):
#   phase 1, concurrently: main list N5-10 (32 cores, 40G) and N11 (96 cores, 120G), no queue;
#   phase 2, after both: N12-L work queue with the whole socket (128 cores).
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/st_supp_20261025; O=$B/results/stfig5_20261025
source $B/env.sh; source $R/numa_guard.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
J="$JULIA --startup-file=no --project=$TCC_PROJECT"
BIND="--ntasks=1 --hint=nomultithread --mem-bind=verbose,local"   # one hw thread per core, local memory (probes 5573-5576)
echo "STF_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID runner_sha=$(sha256sum $R/stfig5_runner_v2.jl | cut -c1-16)"
numa_guard || { echo "STF_NUMA_FAIL allocation spans more than one NUMA node -- not computing"; exit 3; }

( for n in 5 7 8 9 10; do
      echo "STF_MAIN_N_START N=$n $(date -Is)"
      srun $BIND --exact --cpus-per-task=32 --mem=40G $T $J --threads=32 $R/stfig5_runner_v2.jl $n \
           $R/stfig5_plan_main_v2.tsv=$O/N$n 2>&1 | grep --line-buffered -vE "^\[ Info" | sed -u "s/^/[main] /"
      echo "STF_MAIN_N_END N=$n rc=${PIPESTATUS[0]} $(date -Is)"
  done ) &
pm=$!
( echo "STF_N11_START $(date -Is)"
  srun $BIND --exact --cpus-per-task=96 --mem=120G $T $J --threads=96 $R/stfig5_runner_v2.jl 11 \
       $R/stfig5_plan_opt_N11_v2.tsv=$O/N11 2>&1 | grep --line-buffered -vE "^\[ Info" | sed -u "s/^/[N11] /"
  echo "STF_N11_END rc=${PIPESTATUS[0]} $(date -Is)" ) &
pn=$!
wait $pm $pn
echo "STF_PHASE1_DONE $(date -Is)"

export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt STF_CLAIM=$O/claims/round1
srun $BIND --cpus-per-task=128 $T $J --threads=128 $R/stfig5_runner_v2.jl 12 \
     $R/stfig5_plan_opt_N12_L_v2.tsv=$O/N12_L 2>&1 | grep --line-buffered -vE "^\[ Info" | sed -u "s/^/[N12L] /"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo STF_JOB_DONE $(date -Is) || { echo STF_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
