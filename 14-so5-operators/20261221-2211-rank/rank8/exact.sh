#!/bin/bash
# Each invocation requires separate review and a new single-core allocation.
# ab       CODE AB
# ab_gate  CODE AB AB_SEAL TARGET_SHA
# c        CODE AB AB_SEAL AB_GATE_SEAL STEP_PATH STEP_SHA
# abc_gate CODE AB AB_SEAL AB_GATE_SEAL STEP_PATH STEP_SHA C_SEAL
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ $SLURM_JOB_NODELIST =~ ^example-node-384-[0-4]$ && $SLURM_JOB_PARTITION == normal && $SLURM_CPUS_PER_TASK == 1 ]]
stage=$1
out="$root/rank8/$stage"
truth=fuzz_sparse/r2/43224/start1.sealed.json
check() {
    [[ $1 =~ ^[0-9a-f]{64}$ ]]
    printf '%s  %s\n' "$1" "$2" | sha256sum --quiet -c -
}
prior() {
    (cd "rank8/$1" && test -e complete && check "$2" seal && sha256sum --quiet -c seal)
}
validate() {
    check "$2" rank8/exact.lock
    check "$3" rank8/ab.lock
    sha256sum --quiet -c rank8/exact.lock
    sha256sum --quiet -c rank8/ab.lock
    (cd routeE && sha256sum --quiet -c protocol.sha256)
    if [[ $stage != ab ]]; then prior ab "$4"; fi
    case $stage in
        ab) [[ $# == 3 ]] ;;
        ab_gate)
            [[ $# == 5 ]]
            check "$5" "$truth"
            ;;
        c|abc_gate)
            prior ab_gate "$5"
            grep -Fxq '  "passed": true,' rank8/ab_gate/review.json
            [[ "$6" =~ ^[a-zA-Z0-9_/.-]+\.npz$ && "$6" != /* && "$6" != *..* ]]
            check "$7" "$6"
            if [[ $stage == c ]]; then
                [[ $# == 7 ]]
            else
                [[ $# == 8 ]]
                prior c "$8"
                grep -Fxq "$7  $6" rank8/c/step.sha256
                sha256sum --quiet -c rank8/ab_gate/target.sha256
            fi
            ;;
        *) exit 2 ;;
    esac
}
validate "$@"
mkdir -m 700 "$out"
printf '%s\n' "$@" > "$out/contract"
exec 3>&1
exec > "$out/runtime.log" 2>&1
timed() {
    local name=$1
    shift
    "$py" -B "$root/score/rss.py" "$out/$name" "$py" -B "$@"
}
if [[ $stage == ab || $stage == c ]]; then
    mkdir "$out/inputs" "$out/pred"
    if [[ $stage == ab ]]; then
        timed handoff rank8/handoff.py ab
    else
        printf '%s  %s\n' "$7" "$6" > "$out/step.sha256"
        timed handoff rank8/handoff.py c "$6" "$7"
    fi
    (
        cd "$out"
        sha256sum inputs/*.npz > handoff.sha256
        chmod 400 inputs/*.npz handoff.sha256
        sha256sum --quiet -c handoff.sha256
        export PYTHONPATH="$root/routeE"
        timed predict "$root/rank8/predict.py" "$stage"
        sha256sum --quiet -c handoff.sha256
    )
else
    if [[ $stage == ab_gate ]]; then printf '%s  %s\n' "$5" "$truth" > "$out/target.sha256"; fi
    export PYTHONPATH="$root/p03/compare"
    timed gate rank8/gate.py "$stage" "$truth"
fi
validate "$@"
cd "$out"
shopt -s nullglob
files=(contract *.json *.sha256 *.rss.csv runtime.log inputs/*.npz pred/*.json)
sha256sum "${files[@]}" > seal
chmod 400 "${files[@]}" seal
sha256sum --quiet -c seal
touch complete
sha256sum seal >&3
