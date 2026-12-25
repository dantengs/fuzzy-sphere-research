#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=2G
#SBATCH --job-name=E-even-audit
#SBATCH --output=estats_even/%j.log
#SBATCH --error=estats_even/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=estats_even/v1
out=estats_even/job-$SLURM_JOB_ID
[[ "$SLURMD_NODENAME" =~ ^example-node-384-[0-4]$ && "$SLURM_CPUS_PER_TASK" = 1 ]]
[[ "$2" =~ ^[0-9a-f]{64}$ ]]
echo "$2  $src/LOCK.sha256" | sha256sum --check --quiet
sha256sum --check --quiet "$src/LOCK.sha256"
source p03/cluster/env.sh
mkdir "$out"
case "$1" in
  test5)
    test "$#" = 2
    (cd score/fresh01/aggregate && sha256sum --check --quiet seal)
    execargs=("$src/test.py" "$out")
    ;;
  released8)
    test "$#" = 5
    [[ "$3" =~ ^[0-9]+$ && "$4" =~ ^[0-9a-f]{64}$ && "$5" =~ ^[0-9a-f]{64}$ ]]
    audit=estats_even/job-$3
    test -f "$audit/complete"
    echo "$4  $audit/seal" | sha256sum --check --quiet
    (cd "$audit" && sha256sum --check --quiet seal)
    jq -e '.passed == true' "$audit/legacy.json" >/dev/null
    jq -e --arg hash "$2" '.n == 5 and .lock == $hash' "$audit/receipt.json" >/dev/null
    agg=evenmc/mc/aggregate
    test -f "$agg/seal.complete"
    echo "$5  $agg/seal" | sha256sum --check --quiet
    sha256sum --check --quiet "$agg/seal"
    export STATS_RELEASE=released8
    execargs=("$src/audit.py" released8 "$out")
    ;;
  *) exit 64 ;;
esac
srun --cpu-bind=cores "$py" -B p08/cluster/timed.py "$out/cost.json" "$py" -B "${execargs[@]}"
sha256sum --check --quiet "$src/LOCK.sha256"
if [[ "$1" = released8 ]]; then sha256sum --check --quiet "$agg/seal"; fi
(cd "$out"; sha256sum *.json sealed/* > seal; chmod a-w *.json sealed/* seal; sha256sum --check --quiet seal)
touch "$out/complete"
echo COMPLETE
