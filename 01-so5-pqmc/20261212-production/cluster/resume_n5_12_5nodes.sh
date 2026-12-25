#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p results/n5_12_projection_scaled/logs results/n5_12_projection_scaled/shards

CPUS="${RESUME_CPUS:-192}"
MEM="${RESUME_MEM:-80G}"
JOB_IDS=()
submit_job() {
    local jname="$1"
    shift
    local out
    out=$(sbatch --parsable --job-name="${jname}" --cpus-per-task="${CPUS}" --mem="${MEM}" cluster/epyc9755_n5_12_job.sbatch "$@")
    JOB_IDS+=("${out}")
    echo "${out} ${jname} (cpus=${CPUS}, mem=${MEM}) $*"
}

# LPT-ordered resume of the exact remaining tasks/shards (reuses all 12 completed JSONs + N10_dt04_s1of2)
# Wave 1 (5 longest remaining jobs immediately fill all 5 EPYC9755 nodes)
submit_job "dqcp_N09_dt02" --only-task "N09_gstar_dt02"
submit_job "dqcp_N08_dt02" --only-task "N08_gstar_dt02"
submit_job "dqcp_N07_dt02" --only-task "N07_gstar_dt02"
submit_job "dqcp_N06_dt02" --only-task "N06_gstar_dt02"
submit_job "dqcp_N12_dt02_s0" --only-task "N12_gstar_dt02" --shard-index 0 --shard-count 3

# Wave 2 (remaining N=12, 11, 10 dt02 shards)
submit_job "dqcp_N12_dt02_s1" --only-task "N12_gstar_dt02" --shard-index 1 --shard-count 3
submit_job "dqcp_N12_dt02_s2" --only-task "N12_gstar_dt02" --shard-index 2 --shard-count 3
submit_job "dqcp_N11_dt02_s0" --only-task "N11_gstar_dt02" --shard-index 0 --shard-count 3
submit_job "dqcp_N11_dt02_s1" --only-task "N11_gstar_dt02" --shard-index 1 --shard-count 3
submit_job "dqcp_N11_dt02_s2" --only-task "N11_gstar_dt02" --shard-index 2 --shard-count 3
submit_job "dqcp_N10_dt02_s0" --only-task "N10_gstar_dt02" --shard-index 0 --shard-count 3
submit_job "dqcp_N10_dt02_s1" --only-task "N10_gstar_dt02" --shard-index 1 --shard-count 3
submit_job "dqcp_N10_dt02_s2" --only-task "N10_gstar_dt02" --shard-index 2 --shard-count 3

# Wave 3 (remaining dt04 tasks/shards + N12 diag tail fillers)
submit_job "dqcp_N09_dt04" --only-task "N09_gstar_dt04"
submit_job "dqcp_N12_dt04_s0" --only-task "N12_gstar_dt04" --shard-index 0 --shard-count 2
submit_job "dqcp_N12_dt04_s1" --only-task "N12_gstar_dt04" --shard-index 1 --shard-count 2
submit_job "dqcp_N12_diag" --only-task "N12_gstar_Th0624_dt04"
submit_job "dqcp_N11_dt04_s0" --only-task "N11_gstar_dt04" --shard-index 0 --shard-count 2
submit_job "dqcp_N11_dt04_s1" --only-task "N11_gstar_dt04" --shard-index 1 --shard-count 2
submit_job "dqcp_N10_dt04_s0" --only-task "N10_gstar_dt04" --shard-index 0 --shard-count 2

DEP=$(IFS=:; echo "${JOB_IDS[*]}")
MERGE_ID=$(sbatch --parsable --dependency="afterok:${DEP}" cluster/merge_n5_12_shards.sbatch)
echo "${MERGE_ID} dqcp_n5_12_merge --dependency=afterok:${DEP}"
