#!/bin/bash
# predict CODE CURVE_SEAL COMPLETE
# check   CODE CURVE_SEAL COMPLETE PREDICTION_SEAL TARGET
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ "$SLURM_JOB_NODELIST" =~ ^example-node-384-[0-4]$ && $SLURM_JOB_PARTITION == normal && $SLURM_CPUS_PER_TASK == 1 ]]
src=even7_cont/r1/attempt-43271
truth=even7_fuzz/r1/43270/start1.sealed.json
check() {
    [[ $1 =~ ^[0-9a-f]{64}$ ]]
    printf '%s  %s\n' "$1" "$2" | sha256sum --quiet -c -
}
verify() {
    check "$2" sameven/n7.lock
    sha256sum --quiet -c sameven/n7.lock
    check 41555c2bf3bb1fec4f3eca9708f8f78d3a0438f10ed4c26eef90a535742afff2 release_even7.sha256
    sha256sum --quiet -c release_even7.sha256
    sha256sum --quiet -c sameven/code.lock
    (cd sameven/replay5 && test -f complete && sha256sum --quiet -c seal &&
     grep -Fxq '  "passed": true,' synthetic.json && grep -Fxq '  "passed": true,' review.json)
    check "$3" "$src/sealed.json"
    check "$4" "$src/complete"
    case $1 in
        predict) [[ $# == 4 ]] ;;
        check)
            [[ $# == 6 ]]
            (cd sameven/n7pred && test -f complete && check "$5" seal && sha256sum --quiet -c seal)
            check "$6" "$truth"
            ;;
        *) exit 2 ;;
    esac
}
verify "$@"
if [[ $1 == predict ]]; then out="$root/sameven/n7pred"; else out="$root/sameven/n7checked"; fi
mkdir -m 700 "$out"
printf '%s\n' "$@" > "$out/contract"
exec 3>&1
exec > "$out/runtime.log" 2>&1
timed() {
    local name=$1
    shift
    "$py" -B "$root/score/rss.py" "$out/$name" "$py" -B "$@"
}
if [[ $1 == predict ]]; then
    mkdir "$out/inputs" "$out/pred"
    sha256sum "$src"/main/curve{200,300}.npz > "$out/curves.lock"
    timed pack sameven/n7pack.py "$src" "$out/inputs"
    (
        cd "$out"
        sha256sum inputs/{a,b}.npz > inputs.lock
        chmod 400 inputs/*.npz inputs.lock
        sha256sum --quiet -c inputs.lock
        export PYTHONPATH="$root"
        timed estimate -m sameven.n7predict
        sha256sum --quiet -c inputs.lock
    )
    sha256sum --quiet -c "$out/curves.lock"
else
    export PYTHONPATH="$root/rank8:$root/p03/compare"
    timed gate sameven/n7gate.py "$truth"
fi
verify "$@"
cd "$out"
shopt -s nullglob
files=(contract runtime.log *.json *.rss.csv *.lock inputs/*.npz pred/*.json)
sha256sum "${files[@]}" > seal
chmod 400 "${files[@]}" seal
sha256sum --quiet -c seal
touch complete
sha256sum seal >&3
