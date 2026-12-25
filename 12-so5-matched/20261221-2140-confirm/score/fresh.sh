#!/bin/bash
# Dormant staged entry point. No scheduler call, trigger or spectral estimator.
# Run only under separate written release, one phase per approved Slurm allocation.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ "$SLURM_JOB_NODELIST" = example-node-384-2 && "$SLURM_JOB_PARTITION" = normal ]]
export PYTHONPATH="$root/core"
phase="$1"
out="$root/score/fresh01"
printf '%s  score/fresh.lock\n' "$2" | sha256sum --quiet -c -
sha256sum --quiet -c score/fresh.lock
sha256sum --quiet -c p04.sha256
sha256sum --quiet -c p05.sha256
timed() {
    "$py" -B p05/cluster/timed.py "$out/$phase.time" "$py" -B "$@" >"$out/$phase.log" 2>&1
}
case "$phase" in
    prepare)
        mkdir -m 700 "$out" "$out/chains"
        "$py" -B - "$out/plan.json" <<'PY'
import json,sys
from pathlib import Path
cfg = json.loads(Path("p03/plan.json").read_text())
if cfg["chains"]!=64 or cfg["blocks"]!=3 or cfg["mc"]["block_length"]!=96 or cfg["trace2_chains"]!=[0]:
    raise ValueError("unexpected plan")
cfg["mc"].update(root_seed=202612211800,task_id="so5_confirm_5g1_d1")
cfg["fit"] = None  # New-stream sampling plan only. No formal extraction selected.
with Path(sys.argv[1]).open("x") as f:
    json.dump(cfg,f,indent=2)
PY
        timed p04/mc/tasks.py prepare "$out" "$out/plan.json"
        (cd "$out" && sha256sum plan.json tables.npz inputs.json > input.lock &&
         chmod 400 plan.json tables.npz inputs.json input.lock && sha256sum input.lock)
        ;;
    run)
        test "$SLURM_CPUS_PER_TASK" -ge 64
        test -e "$out/prepare.complete"
        (cd "$out" && printf '%s  input.lock\n' "$3" | sha256sum --quiet -c - &&
         sha256sum --quiet -c input.lock)
        mkdir "$out/run-once"
        timed p04/mc/tasks.py run "$out" "$root/solver" "$blas" 0 1
        test -f "$out/part0.json"
        ;;
    aggregate)
        test -e "$out/run.complete"
        (cd "$out" && printf '%s  input.lock\n' "$3" | sha256sum --quiet -c - &&
         sha256sum --quiet -c input.lock)
        for i in {0..63}; do
            attempts=("$out/chains/$i/logs/"*.json)
            [[ -f "${attempts[0]}" && "${#attempts[@]}" = 1 ]]
            test ! -e "$out/chains/$i/failure_dumps"
        done
        mkdir "$out/aggregate"
        timed p05/mc/aggregate.py "$out" "$out/plan.json" "$out/aggregate" "$root/solver" "$blas"
        (cd "$out/aggregate" && sha256sum *.npz meta.json blind/mc.npz > seal &&
         chmod 400 *.npz meta.json blind/mc.npz seal && sha256sum seal)
        ;;
    *) exit 2 ;;
esac
touch "$out/$phase.complete"
