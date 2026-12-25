#!/bin/bash
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221/routeE
stage=$1
protocol=$2
task="$stage-$SLURM_JOB_ID"
mkdir "$task"
echo "$protocol  protocol.sha256" | sha256sum -c - > "$task/bind"
sha256sum -c protocol.sha256 > "$task/verified"
cp protocol.sha256 "$task/protocol.sha256"
cd ..
source p03/cluster/env.sh
cd routeE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
test "$SLURM_JOB_NODELIST" = example-node-384-3
test "$SLURM_CPUS_PER_TASK" = 1
date -u +"%FT%TZ" > "$task/start"
hostname > "$task/host"
timed() {
    local label=$1
    shift
    "$py" -B ../p08/cluster/timed.py "$task/$label.usage" "$py" -B "$@" \
        > "$task/$label.stdout" 2> "$task/$label.stderr"
}
case "$stage" in
    synthetic)
        timed synthetic selftest.py "$task/synthetic.json"
        ;;
    exact|mc)
        if [[ "$stage" = exact ]]; then
            prior="synthetic-$3"
        else
            prior="exact-$3"
            echo "$4  release.json" | sha256sum -c - > "$task/release"
            sha256sum --check "$prior/sealed.sha256" > "$task/verified_predictions"
        fi
        test -f "$prior/complete"
        cmp protocol.sha256 "$prior/protocol.sha256"
        echo "$prior" > "$task/parent"
        timed isolate handoff.py "$stage" "$task"
        timed fitting predict.py "$stage" "$task"
        sha256sum --check "$task/sealed.sha256" > "$task/products"
        ;;
    *) exit 2 ;;
esac
sha256sum --check protocol.sha256 > "$task/verified_end"
date -u +"%FT%TZ" > "$task/complete"
echo "FINISHED $stage $SLURM_JOB_ID"
