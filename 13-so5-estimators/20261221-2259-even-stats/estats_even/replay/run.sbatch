#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --no-requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=3072M
#SBATCH --job-name=E-even-field
#SBATCH --output=estats_even/replay/%j.log
#SBATCH --error=estats_even/replay/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
base=estats_even/replay
src=$base/v1
out=$base/job-$SLURM_JOB_ID
[[ "$SLURMD_NODENAME" =~ ^example-node-384-[0-4]$ && "$SLURM_CPUS_PER_TASK" = 1 ]]
[[ "$2" =~ ^[0-9a-f]{64}$ ]]
echo "$2  $src/LOCK.sha256" | sha256sum --check --quiet
sha256sum --check --quiet "$src/LOCK.sha256"
sha256sum --check --quiet evenfield/v1/LOCK.sha256
source p03/cluster/env.sh
export PYTHONPATH="$root/core:$root/evenfield/v1"
unset OPENBLAS_CORETYPE
mkdir "$out"
cp "$src/LOCK.sha256" "$out/lock"
printf '%s\n' "$@" > "$out/contract"
verify() {
    [[ "$2" =~ ^[0-9a-f]{64}$ ]]
    test -f "$1/complete"
    echo "$2  $1/seal" | sha256sum --check --quiet
    (cd "$1" && sha256sum --check --quiet seal)
}
args=("$1" "$blas")
case $1 in
  test5)
    test "$#" = 2
    test "$SLURMD_NODENAME" = example-node-384-0
    (cd score/fresh01/aggregate && sha256sum --check --quiet seal)
    verify estats_even/job-43304 2cd14b4fc42351b88d796efbfc1d4fc322b76c2b41f8e5fcb47e5de8a7c7e4b6
    ;;
  select8|replay8)
    test "$#" = 7
    [[ "$3" =~ ^[0-9]+$ && "$5" =~ ^[0-9a-f]{64}$ && "$6" =~ ^[0-9]+$ ]]
    verify "$base/job-$3" "$4"
    cmp "$base/job-$3/lock" "$out/lock"
    jq -e '.passed==true and .n==5 and .checks.chain0_t1.field_match==true' "$base/job-$3/blind.json" >/dev/null
    agg=evenmc/mc/aggregate
    test -f "$agg/seal.complete"
    echo "$5  $agg/seal" | sha256sum --check --quiet
    sha256sum --check --quiet "$agg/seal"
    if [[ "$1" = select8 ]]; then
        verify "estats_even/job-$6" "$7"
    else
        verify "$base/job-$6" "$7"
        cmp "$base/job-$6/lock" "$out/lock"
        grep -qx select8 "$base/job-$6/contract"
        jq -e --arg host "$SLURMD_NODENAME" '.nodes | index($host) != null' "$base/job-$6/dispatch.json" >/dev/null
    fi
    args+=("$6")
    ;;
  *) exit 64 ;;
esac
srun --cpu-bind=cores "$py" -B p08/cluster/timed.py "$out/cost.json" "$py" -B "$src/replay.py" "${args[@]}"
sha256sum --check --quiet "$src/LOCK.sha256"
if [[ $1 != test5 ]]; then sha256sum --check --quiet "$agg/seal"; fi
(cd "$out"; sha256sum lock contract *.json sealed/*.json > seal; chmod a-w lock contract *.json sealed/*.json seal; sha256sum --check --quiet seal)
touch "$out/complete"
echo COMPLETE
