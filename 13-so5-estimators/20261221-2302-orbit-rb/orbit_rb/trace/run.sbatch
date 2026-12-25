#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodelist=example-node-384-0
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=3G
#SBATCH --time=00:04:00
#SBATCH --job-name=orbit-trace
#SBATCH --no-requeue
#SBATCH --output=orbit_rb/%j.log
#SBATCH --error=orbit_rb/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=orbit_rb/$1
out=orbit_rb/job-$SLURM_JOB_ID
mkdir "$out" "$out/sealed"
echo "$2  $src/LOCK.sha256" | sha256sum -c --quiet
sha256sum -c --quiet "$src/LOCK.sha256"
sha256sum -c --quiet orbit_rb/v1/LOCK.sha256
cmp orbit_rb/job-43310/lock orbit_rb/v1/LOCK.sha256
(cd orbit_rb/job-43310 && sha256sum -c --quiet binaries)
(cd orbit_rb/job-43311 && sha256sum -c --quiet seal)
source p03/cluster/env.sh
export PYTHONPATH="$root/orbit_rb/v1:$root/core"
export ORBIT_RSS="$root/$out/engine_rss_kib"
unset OPENBLAS_CORETYPE
echo "$SLURMD_NODENAME"
[[ "$SLURMD_NODENAME" == example-node-384-0 ]]
cp "$src/LOCK.sha256" "$out/lock"
srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/trace.py" "$out" "$blas"
sha256sum -c --quiet "$src/LOCK.sha256"
(cd "$out" && sha256sum *.json *.csv engine_rss_kib sealed/* lock > seal && sha256sum --check --quiet seal)
echo COMPLETE
