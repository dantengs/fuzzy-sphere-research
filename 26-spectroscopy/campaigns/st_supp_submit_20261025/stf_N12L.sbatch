#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=175G
#SBATCH --distribution=block:block
#SBATCH --time=2-00:00:00
#SBATCH --job-name=stf_N12L
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025/logs/%x-%j.out
# Jobs E1a, E1b (example-node-384-1) and E3a (example-node-384-3 socket0): one epyc socket each (128 cores, 175G, local NUMA
# memory), N12-L work queue (A0 + L1m + L2p + L2m, 16 points shared with E3b / X0 / X1 through STF_CLAIM).
# Submit with  sbatch --nodelist=<node> -J stf_E1a stf_N12L.sbatch  (socket0 job of a node first).
# Binding (probes 5573-5576): block:block gives one whole socket; the step uses one hw thread per core and binds memory locally.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/st_supp_20261025; O=$B/results/stfig5_20261025
source $B/env.sh; source $R/numa_guard.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
export STF_CLAIM=$O/claims/round1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "STF_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID name=$SLURM_JOB_NAME runner_sha=$(sha256sum $R/stfig5_runner_v2.jl | cut -c1-16)"
numa_guard || { echo "STF_NUMA_FAIL allocation spans more than one NUMA node -- not computing"; exit 3; }
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem-bind=verbose,local \
     $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $R/stfig5_runner_v2.jl 12 \
     $R/stfig5_plan_opt_N12_L_v2.tsv=$O/N12_L 2>&1 | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo STF_JOB_DONE $(date -Is) || { echo STF_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
