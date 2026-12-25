#!/bin/bash
#SBATCH --partition=normal
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=1024M
#SBATCH --job-name=E-host
#SBATCH --output=estats_even/%j.log
#SBATCH --error=estats_even/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=estats_even
out=$src/job-$SLURM_JOB_ID
[[ "$2" =~ ^[0-9a-f]{64}$ ]]
echo "$2  $src/samehost.sha256" | sha256sum --check --quiet
sha256sum --check --quiet "$src/samehost.sha256"
sha256sum --check --quiet "$src/v1/LOCK.sha256"
(cd score/fresh01/aggregate && sha256sum --check --quiet seal)
source p03/cluster/env.sh
mkdir "$out"
case "$1" in
  pair)
    test "$#" = 2
    test "$SLURMD_NODENAME" = example-node-384-0
    entry=$src/samehost.py
    ;;
  legacy)
    test "$#" = 4
    [[ "$3" =~ ^[0-9]+$ && "$4" =~ ^[0-9a-f]{64}$ ]]
    test "$SLURMD_NODENAME" = epyc7j13-256-0
    test -f "$src/job-$3/complete"
    echo "$4  $src/job-$3/seal" | sha256sum --check --quiet
    (cd "$src/job-$3" && sha256sum --check --quiet seal)
    jq -e '.passed == true' "$src/job-$3/pair.json" >/dev/null
    entry=$src/v1/test.py
    ;;
  *) exit 64 ;;
esac
srun --cpu-bind=cores "$py" -B p08/cluster/timed.py "$out/cost.json" "$py" -B "$entry" "$out"
sha256sum --check --quiet "$src/samehost.sha256"
sha256sum --check --quiet "$src/v1/LOCK.sha256"
(cd "$out"; shopt -s nullglob; sha256sum *.json sealed/* > seal; chmod a-w *.json sealed/* seal; sha256sum --check --quiet seal)
touch "$out/complete"
echo COMPLETE
