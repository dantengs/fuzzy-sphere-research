#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=175G
#SBATCH --distribution=block:block
#SBATCH --time=00:05:00
#SBATCH --job-name=stf_probe
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025/logs/stf_probe-%j.out
# Binding probe for the stfig5 epyc jobs: same allocation flags and the same srun binding line as stf_N12L.sbatch.
# Submit two per epyc node (sbatch --nodelist=<node>); they sleep 90 s so the pair overlaps and must land on
# different sockets.  No computation.
set -uo pipefail
R=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025
source $R/numa_guard.sh
echo "PROBE_START $(date -Is) $(hostname) job=$SLURM_JOB_ID"
numa_guard; echo "PROBE_GUARD rc=$?"
# (i) the production line: does a -c128 step get all 128 cores (256 hw threads) or only 64 cores?
echo "PROBE_STEP_i  srun -c128 --cpu-bind=cores --mem-bind=local"
srun --ntasks=1 --cpus-per-task=128 --cpu-bind=verbose,cores --mem-bind=verbose,local \
     bash -c "source $R/numa_guard.sh; numa_guard; numa_report; sleep 45"
echo "PROBE_STEP_i rc=$?"
# (ii) fallback line if (i) halves the cores: nomultithread hint instead of an explicit cpu-bind
echo "PROBE_STEP_ii srun -c128 --hint=nomultithread --mem-bind=local"
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem-bind=verbose,local \
     bash -c "source $R/numa_guard.sh; numa_guard; numa_report; sleep 45"
echo "PROBE_STEP_ii rc=$?"
echo "PROBE_DONE $(date -Is)"
