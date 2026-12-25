#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --hint=nomultithread --mem=32G
#SBATCH --time=02:00:00
#SBATCH --job-name=fig3_m2_N5_9
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/fig3_m2_20261023/fig3_m2_N5_9-%j.out
# Fig.3b/c first batch: m^2 and A_phi at g = .885 .895 .900 .905 for N = 5..9 (+ control at each g*(N)).
# Both L0 states re-solved in code_v027 (dims <= ~1e5); old cov_v0114 ground energies compared, never modified.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/fig3_m2_20261023; O=$B/results/fig3_m2_20261023
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
G="0.885,0.895,0.9,0.905"
declare -A GS=([5]=0.8642902899515241 [6]=0.8614354464649371 [7]=0.8715829719358338 [8]=0.8903705662882018 [9]=0.9149510000000001)
echo "FIG3_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/fig3_m2_runner.jl | cut -c1-16)"
rc=0
for n in 5 6 7 8 9; do
  /usr/bin/time -v $JULIA --startup-file=no --project=$TCC_PROJECT --threads=16 $R/fig3_m2_runner.jl $n $O/N$n "$G" ${GS[$n]} \
      $B/results/cov_v0114/N$n/tune/points 2>&1 | grep -vE "^\[ Info" || rc=1
done
[ $rc = 0 ] && echo FIG3_JOB_DONE $(date -Is) || { echo FIG3_JOB_FAIL $(date -Is); exit 1; }