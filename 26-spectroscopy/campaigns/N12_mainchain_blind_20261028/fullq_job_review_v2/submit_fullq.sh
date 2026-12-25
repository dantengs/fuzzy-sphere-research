#!/bin/bash
# Review/plan is the default. Use submit only after explicit human authorization.
set -euo pipefail
mode=${1:-plan}
case "$mode" in plan|submit) ;; *) echo 'usage: submit_fullq.sh [plan|submit]' >&2; exit 2;; esac
P=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R=$B/results/supp_v0116_20261012/N12
PARITY=$B/results/parity_20261013/N12/parity_kk.csv
python3 -B "$P/check_inputs.py" --run "$R" --config "$R/coverage_run.toml" \
 --parity "$PARITY" --summary "$B/results/parity_20261013/N12/parity_summary.toml"
blocked=$(bash "$P/list_blocked_nodes.sh" | paste -sd, -)
args=()
test -z "$blocked" || args+=("--exclude=$blocked")
printf 'PROTECTED_PROJECT_EXCLUDE=%s\n' "${blocked:-none}"
printf 'RESOURCE_PLAN cpus=64 mem=350G wall_limit=12h parity=reuse3675 coverage=12/12\n'
if [ "$mode" = plan ]; then
    echo 'PLAN_ONLY: no sbatch call and no output-directory creation'
    exit 0
fi
exec 9>"$P/submission.lock"
flock -n 9 || { echo FAIL_CONCURRENT_SUBMIT >&2; exit 1; }
active=$(squeue -h -u "$(id -un)" -n N12_main_fullQ -o '%i')
test -z "$active" || { echo "FAIL_ACTIVE_JOB $active" >&2; exit 1; }
test ! -e "$B/results/fullQ_mainchain_20261028/N12" || { echo FAIL_NEW_OUTPUT_REQUIRED >&2; exit 1; }
sbatch --parsable "${args[@]}" "$P/fullq_mainchain.sbatch"
