#!/bin/bash
# One manual release per allocation. No scheduler calls. All manifests are relative to $root.
# stage CODE PREDECESSOR [additional hashes or arguments]
# merge     CODE references_SHA
# step      CODE continuum_SHA relative_curve_path producer_seal_SHA
# c         CODE step_SHA
# gate      CODE c_SHA
# prepare   CODE gate_SHA release_even8_mc_SHA
# run       CODE input_SHA part
# aggregate CODE input_SHA part0_SHA part1_SHA part2_SHA part3_SHA part4_SHA
# predict   CODE aggregate_SHA
# raw       CODE prediction_SHA
# spectra   CODE raw_SHA
# resources CODE spectra_SHA
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
stage=$1
base=evenmc
mc=$base/mc
solver="$root/pqham/v04/build/combined"
export PYTHONPATH="$root/core:$root:$root/p03/compare:$root/p06/compare:$root/score"
[[ $SLURM_JOB_NUM_NODES == 1 && $SLURM_JOB_PARTITION == normal && $SLURM_JOB_NODELIST =~ ^example-node-384-[0-4]$ ]]
if [[ $stage != run ]]; then [[ $SLURM_CPUS_PER_TASK == 1 ]]; fi
check() {
    [[ $1 =~ ^[0-9a-f]{64}$ ]]
    printf '%s  %s\n' "$1" "$2" | sha256sum --quiet -c -
}
code() {
    check "$1" "$base/code.lock"
    sha256sum --quiet -c "$base/code.lock"
    sha256sum --quiet -c sameven/code.lock
}
code "$2"
parents=("$base/references.lock")
manifests=(continuum/seal step/seal c/seal gate/seal mc/input.lock mc/run{0..4}.lock
           mc/aggregate/seal mc/pred/seal raw/seal spectra/seal resources/seal)
case $stage in
    merge)     count=0; dest=$base/continuum ;;
    step)      count=1; dest=$base/step ;;
    c)         count=2; dest=$base/c ;;
    gate)      count=3; dest=$base/gate ;;
    prepare)   count=4; dest=$mc ;;
    run)       count=5; dest=$mc ;;
    aggregate) count=10; dest=$mc/aggregate ;;
    predict)   count=11; dest=$mc/pred ;;
    raw)       count=12; dest=$base/raw ;;
    spectra)   count=13; dest=$base/spectra ;;
    resources) count=14; dest=$base/resources ;;
    *) exit 2 ;;
esac
for ((i=0;i<count;i++)); do
    f="$base/${manifests[i]}"
    test -f "$f.complete"
    parents+=("$f")
done
previous() {
    for f in "${parents[@]}"; do sha256sum --quiet -c "$f"; done
}
previous
if [[ $stage == aggregate ]]; then
    [[ $# == 8 ]]
    check "$3" "$mc/input.lock"
    hashes=("${@:4}")
    for i in {0..4}; do check "${hashes[i]}" "$mc/run$i.lock"; done
else
    check "$3" "${parents[-1]}"
fi
extra=()
case $stage in
    merge)
        [[ $# == 3 ]]
        for d in sameven/n7checked evenmc/test pairanalysis/N8 evenfield/job-{43292..43295}; do
            (cd "$d" && sha256sum --quiet -c seal)
        done
        sha256sum --quiet -c evenfield/v1/LOCK.sha256
        ;;
    step)
        [[ $# == 5 && $4 =~ ^[a-zA-Z0-9_/.-]+/curve200\.npz$ && $4 != /* && $4 != *..* ]]
        src=$4
        producer=$(dirname "$src")
        check "$5" "$producer/seal"
        (cd "$producer" && sha256sum -c --quiet seal && grep -Eq '^[0-9a-f]{64}  (\./)?curve200\.npz$' seal)
        extra+=("$src" "$producer/seal")
        ;;
    prepare)
        [[ $# == 4 ]]
        check "$4" release_even8_mc.sha256
        sha256sum --quiet -c release_even8_mc.sha256
        extra+=(release_even8_mc.sha256)
        ;;
    run)
        [[ $# == 4 && $4 =~ ^[0-4]$ ]]
        part=$4
        [[ $SLURM_JOB_NODELIST == example-node-384-$part && $SLURM_CPUS_PER_TASK == $((13-(part==4))) ]]
        grep -qw avx512f /proc/cpuinfo
        for ((i=part;i<64;i+=5)); do test ! -e "$mc/chains/$i"; done
        ;;
    aggregate) ;;
    *) [[ $# == 3 ]] ;;
esac
if ((count>=4)); then grep -Fq '"passed":true' "$base/gate/review.json"; fi
if [[ $stage == run ]]; then
    mkdir "$mc/once$part"
    manifest="$mc/run$part.lock"
    contract="$mc/run$part.contract"
else
    mkdir -m 700 "$dest"
    manifest="$base/${manifests[count]}"
    contract="$dest/contract"
fi
printf '%s\n' "$@" > "$contract"
timed() {
    local stem=$1
    shift
    "$py" -B score/rss.py "$stem" "$py" -B "$@" > "$stem.log" 2>&1
}
shopt -s nullglob
case $stage in
    merge)
        timed "$dest/admit" evenmc/protocol.py admit
        timed "$dest/assemble" evenmc/curves.py merge
        files=("$dest"/{curve200.npz,curve300.npz,overlap.json,admitted.json,pred/a.json,pred/b.json})
        ;;
    step)
        timed "$dest/verify" evenmc/curves.py step "$src"
        cmp -s "$src" "$dest/curve200.npz"
        (cd "$producer" && sha256sum -c --quiet seal)
        files=("$dest"/{curve200.npz,blind.npz})
        ;;
    c)
        timed "$dest/predict" evenmc/curves.py predict_c
        files=("$dest/c.json")
        ;;
    gate|spectra)
        timed "$dest/judge" evenmc/judge.py "$stage"
        files=("$dest/review.json")
        if [[ $stage == spectra ]]; then files+=("$dest/energies.json"); fi
        ;;
    prepare)
        mkdir "$mc/chains"
        timed "$mc/plan" evenmc/protocol.py plan
        timed "$mc/prepare" p04/mc/tasks.py prepare "$root/$mc" "$mc/plan.json"
        timed "$mc/inputs" evenmc/protocol.py inputs
        files=("$mc"/{plan.json,tables.npz,inputs.json,inputs.review.json})
        ;;
    run)
        timed "$mc/run$part" p04/mc/tasks.py run "$root/$mc" "$solver" "$blas" "$part" 5
        files=("$mc/part$part.json" "$mc/run$part".{time.json,rss.csv,log})
        for ((i=part;i<64;i+=5)); do
            d="$mc/chains/$i"
            attempts=("$d"/logs/*.json)
            [[ ${#attempts[@]} == 1 && ! -e "$d/failure_dumps" ]]
            files+=("$d"/{input.bin,input.json,checkpoints/latest,checkpoints/2/COMPLETE} "${attempts[0]}")
        done
        ;;
    aggregate)
        timed "$dest/audit" evenmc/protocol.py audit
        timed "$mc/aggregate" p05/mc/aggregate.py "$root/$mc" "$mc/plan.json" "$root/$dest" "$solver" "$blas"
        timed "$dest/check" evenmc/protocol.py handoff
        files=("$dest"/{combined.npz,thirds.npz,blocks.npz,trace.npz,meta.json,blind/mc.npz,handoff.json}
               "$mc"/{chains.review.json,aggregate.time.json,aggregate.rss.csv,aggregate.log})
        ;;
    predict)
        input="$mc/aggregate/blind/mc.npz"
        digest=$(sha256sum "$input" | cut -d" " -f1)
        timed "$mc/predict" -m sameven predict 8 "$input" "$dest/mc.json" --sha256 "$digest"
        timed "$dest/inspect" evenmc/protocol.py provenance
        files=("$dest"/{mc.json,provenance.json} "$mc"/predict.{time.json,rss.csv,log})
        ;;
    raw)
        timed "$dest/check" evenmc/raw.py
        files=("$dest"/{elements.csv,quality.json,review.json})
        ;;
    resources)
        timed "$dest/stats" evenmc/resources.py
        files=("$dest"/{report.json,tails.json})
        ;;
esac
if [[ $stage != run ]]; then files+=("$dest"/*.log "$dest"/*.time.json "$dest"/*.rss.csv); fi
code "$2"
previous
sha256sum "$base/code.lock" "${parents[@]}" "${extra[@]}" "$contract" "${files[@]}" > "$manifest"
chmod 400 "$manifest" "$contract" "${files[@]}"
sha256sum --quiet -c "$manifest"
touch "$manifest.complete"
sha256sum "$manifest"
