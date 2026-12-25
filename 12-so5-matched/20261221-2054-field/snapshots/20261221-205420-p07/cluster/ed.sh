#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"; job="$2"
out="$root/ed01"
sha256sum -c --quiet "$root/p03.sha256"
sha256sum -c --quiet "$root/p03run.sha256"
if [[ "$job" = cut ]]; then job="$SLURM_ARRAY_TASK_ID"; fi
exec 3>&1
exec > "$out/runtime/$job.log" 2>&1
trap 'echo "exit=$?" >&3' EXIT
date -u --iso-8601=seconds
hostname
run_ed() {
    "$py" -B "$root/p03run/cluster/timed.py" "$out/runtime/$job.time" "$py" -B "$@"
}
case "$job" in
    continuum)
        run_ed "$pkg/exact/continuous.py" "$out/continuum"
        (cd "$out/continuum" && sha256sum *.npz truth.json > seal)
        ;;
    outer|[0-9]|1[01]|merge)
        export PYTHONPATH="$pkg"
        if [[ "$job" = outer ]]; then mkdir "$out/step"; fi
        if [[ "$job" = merge ]]; then
            (cd "$out/step" && for name in outer {0..11};do sha256sum --quiet -c "$name.lock"; done)
        elif [[ "$job" != outer ]]; then
            (cd "$out/step" && sha256sum --quiet -c outer.lock)
        fi
        run_ed "$pkg/exact/lattice.py" "$out/step" "$job"
        case "$job" in
            outer) file=outer ;;
            merge) file=curve200 ;;
            *) file="cut$job" ;;
        esac
        (cd "$out/step" && sha256sum "$file.npz" "$job.status" > "$job.lock")
        ;;
    predict)
        (cd "$out/step" && sha256sum --quiet -c merge.lock)
        (cd "$out/continuum" && sha256sum --quiet -c seal)
        "$py" -B "$pkg/compare/stage.py" "$out" "$out/pred"
        cd "$out/pred"
        run_ed "$pkg/blind/predict.py"
        sha256sum *.npz *.json > seal
        chmod a-w *.npz *.json seal
        ;;
    gate)
        (cd "$out/continuum" && sha256sum --quiet -c seal)
        (cd "$out/pred" && sha256sum --quiet -c seal)
        run_ed "$pkg/compare/ed_gate.py" "$pkg/plan.json" "$out" "$out/pred" "$out/gate.json" >&3
        ;;
    *) exit 2;;
esac
date -u --iso-8601=seconds
touch "$out/runtime/$job.complete"
