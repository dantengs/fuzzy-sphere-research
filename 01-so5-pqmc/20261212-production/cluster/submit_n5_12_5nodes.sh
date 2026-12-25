#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p results/n5_12_projection_scaled/logs results/n5_12_projection_scaled/shards

JOB_IDS=()
submit_job() {
    local jname="$1"
    shift
    local out
    out=$(sbatch --parsable --job-name="${jname}" cluster/epyc9755_n5_12_job.sbatch "$@")
    JOB_IDS+=("${out}")
    echo "${out} ${jname} $*"
}

# Wave 1: N=5..9 immediately saturate all 5 EPYC9755 nodes
for n in 5 6 7 8 9; do
    submit_job "dqcp_N0${n}" --only-n "${n}"
done

# Wave 2: N>=10 sharded jobs in LPT order (longest dt02 shards first -> dt04 shards -> diag)
for n in 12 11 10; do
    for s in 0 1 2; do
        submit_job "dqcp_N${n}_dt02_s${s}" --only-task "N${n}_gstar_dt02" --shard-index "${s}" --shard-count 3
    done
done

for n in 12 11 10; do
    for s in 0 1; do
        submit_job "dqcp_N${n}_dt04_s${s}" --only-task "N${n}_gstar_dt04" --shard-index "${s}" --shard-count 2
    done
done

submit_job "dqcp_N12_diag" --only-task "N12_gstar_Th0624_dt04"
submit_job "dqcp_N11_diag" --only-task "N11_gstar_Th0600_dt04"
submit_job "dqcp_N10_diag" --only-task "N10_gstar_Th0576_dt04"

DEP=$(IFS=:; echo "${JOB_IDS[*]}")
MERGE_ID=$(sbatch --parsable --dependency="afterok:${DEP}" cluster/merge_n5_12_shards.sbatch)
echo "${MERGE_ID} dqcp_n5_12_merge --dependency=afterok:${DEP}"
