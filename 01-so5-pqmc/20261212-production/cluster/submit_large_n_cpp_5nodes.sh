#!/bin/bash
set -euo pipefail

cd "$(dirname "$0")/.."
mkdir -p results/large_n_cpp/logs results/large_n_cpp/shards results/large_n_cpp/checkpoints

PROD_IDS=()
submit_prod() {
    local jname="$1"
    shift
    local out
    out=$(sbatch --parsable --job-name="${jname}" cluster/epyc9755_large_n_cpp_job.sbatch "$@")
    PROD_IDS+=("${out}")
    echo "${out} ${jname} $*"
}

# 0. Real EPYC 9755 C++ vs Python speedup & zero-alloc audit (8 cores, fits immediately alongside 192-core jobs)
BENCH_ID=$(sbatch --parsable cluster/epyc9755_cpp_bench.sbatch)
echo "${BENCH_ID} dqcp_cpp_bench (8-core parity & speedup benchmark)"

# Wave 1 (5 jobs -> immediately saturates all 5 EPYC 9755 nodes = 960 physical cores)
# Longest tasks first (LPT): N=32 primary (3 shards -> 576 chains x 1200 sw) + N=24 primary (2 shards -> 384 chains x 1600 sw)
for s in 0 1 2; do
    submit_prod "dqcp_N32_p_s${s}" --only-task "N32_g100_Th1304_dt04" --shard-index "${s}" --shard-count 3
done
for s in 0 1; do
    submit_prod "dqcp_N24_p_s${s}" --only-task "N24_g100_Th1128_dt04" --shard-index "${s}" --shard-count 2
done

# Wave 2 (flows onto the 5 nodes in LPT order as Wave 1 finishes)
submit_prod "dqcp_N32_diag" --only-task "N32_g100_Th1024_dt04"
for s in 0 1; do
    submit_prod "dqcp_N20_p_s${s}" --only-task "N20_g100_Th1032_dt04" --shard-index "${s}" --shard-count 2
done
submit_prod "dqcp_N24_diag" --only-task "N24_g100_Th0888_dt04"
for s in 0 1; do
    submit_prod "dqcp_N16_p_s${s}" --only-task "N16_g100_Th0920_dt04" --shard-index "${s}" --shard-count 2
done
submit_prod "dqcp_N20_diag" --only-task "N20_g100_Th0808_dt04"
submit_prod "dqcp_N16_diag" --only-task "N16_g100_Th0720_dt04"

# Auto-merge dependent on all production jobs
DEP=$(IFS=:; echo "${PROD_IDS[*]}")
MERGE_ID=$(sbatch --parsable --dependency="afterok:${DEP}" cluster/merge_large_n_cpp.sbatch)
echo "${MERGE_ID} dqcp_large_n_merge --dependency=afterok:${DEP}"
