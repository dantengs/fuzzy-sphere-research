#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --output=status-%j
set -Eeuo pipefail
umask 077
ulimit -c 0
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1
export JULIA_NUM_THREADS=$SLURM_CPUS_PER_TASK
export JULIA_DEPOT_PATH=/work/example/dqcp_dmrg/depot:/work/example/fuzzy_sphere_o5_paper_scale_20260829/depot:/work/example/Zhou_v0.0.1/depot
export JULIA_PKG_OFFLINE=true JULIA_LOAD_PATH='@:@stdlib' OPENBLAS_NUM_THREADS=1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_PROJECT=/work/example/dqcp_dmrg/v0.0.1
source /work/example/dqcp_dmrg/venv_block2/bin/activate
unset PYTHONPATH
role=$1
id=$(sha256sum freeze.sha256 | cut -d' ' -f1)
test "$id" = "$2"
sha256sum --quiet -c freeze.sha256
config=$3
grep -Fqx "$(sha256sum "$config")" freeze.sha256
app=${4:-scripts}
if [[ $app == amendment ]]; then
    # Supplementary scripts are frozen separately from live predictions.
    [[ $1 == reference || $1 == reveal || $1 == verify_* ]]
    sha256sum --quiet -c amendment.sha256
    grep -Fqx "$(sha256sum amendment.sha256)" amendment.lock
else
    test "$app" = scripts
fi
n=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["N"])' "$config")
predictions=(pair current pair_resume current_resume)
checks=()
if (( n > 8 )); then checks=("${predictions[@]/#/verify_}"); fi
printf '%s %s %s %s %s\n' "$role" "$SLURM_JOB_ID" "$HOSTNAME" "$id" "$(date -Iseconds)"
case "$role" in
    reference|reveal|verify_pair|verify_current|verify_pair_resume|verify_current_resume)
        for task in "${predictions[@]}"; do
            grep -q "^$id " "$task.seal"
        done ;;
    pair|current|pair_resume|current_resume) test ! -e reference ;;
    *) exit 2 ;;
esac
mkdir "$role"
if [[ $role = reveal ]]; then
    grep -q "^$id " reference.seal
    grep -qx "APPROVED $id" review
    grep -Fqx "$(sha256sum receipts.sha256)" review
    sha256sum --quiet -c receipts.sha256
    for task in "${predictions[@]}" "${checks[@]}" reference; do
        grep -Fq " $(sha256sum "$task.sha256")" "$task.seal"
        grep -Fq "  $task.sha256" receipts.sha256
        grep -Fq "  $task.seal" receipts.sha256
        chmod 700 "$task"
        sha256sum --quiet -c "$task.sha256"
    done
    python -B -m "$app.compare_blind" "$config" "$id" > reveal/comparison.json
    sha256sum reveal/comparison.json
    echo COMPLETE
    exit
fi
trap 'echo "FAILED stage=$stage"; exit 1' ERR
stage=start
timed() {
    stage=$1
    shift
    python -B -m fsdmrg.profile_scan time "$role/$stage.time" "$@" > "$role/$stage.log" 2>&1
}
if [[ $role == verify_* ]]; then
    stage=verification
    test "$app" = amendment
    src=${role#verify_}
    grep -Fxq "$(sha256sum amendment.sha256)" verification_review
    grep -Fxq "APPROVED $id" verification_review
    grep -Fq " $(sha256sum "$src.sha256")" "$src.seal"
    test "$(stat -c %a "$src")" = 0
    trap 'chmod 000 "$src"' EXIT
    chmod 500 "$src"
    sha256sum --quiet -c "$src.sha256"
    # The supplemental package and script live together inside amendment/.
    timed reduced python -B "$app/checkpoint_checks.py" "$src" "$id" "$config"
    sha256sum --quiet -c "$src.sha256"
    chmod 000 "$src"
    trap - EXIT
    sha256sum --quiet -c amendment.sha256
elif [[ $role = reference && $n -ge 8 ]]; then
    stage=paper
    cp paper_input/{singlet_tuned.csv,spectrum.tsv,parity.csv,manifest.json} "$role/"
    timed paper python -B "$app/paper_reference.py" check "$role"
elif [[ $role = reference ]]; then
    params=$(python -c 'import json,sys; c=json.load(open(sys.argv[1]));print(c["N"],c["g"])' "$config")
    read -r n g <<< "$params"
    timed julia "$JULIA" --startup-file=no --project="$JULIA_PROJECT" scripts/reference.jl "$n" "$g" "$role/result.json"
else
    test "$SLURM_CPUS_PER_TASK" = "$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["threads"])' "$config")"
    modes=(full)
    if [[ $role = *_resume ]]; then modes=(prefix resume); fi
    for mode in "${modes[@]}"; do
        timed "$mode" python -u -B -m fsdmrg.paired "$config" "${role%_resume}" "$role" "$role/scratch_$mode" "$id" "$mode"
    done
fi
stage=seal
test -s "$role/result.json"
cgroup=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)
if [[ -r $cgroup/memory.peak ]]; then cat "$cgroup/memory.peak" > "$role/cgroup_peak_bytes"; fi
sha256sum --quiet -c freeze.sha256
find "$role" -type f -print0 | sort -z | xargs -0 sha256sum > "$role.sha256"
chmod 000 "$role"
printf '%s %s %s %s %s\n' "$id" "$SLURM_JOB_ID" "$HOSTNAME" "$(date -Iseconds)" "$(sha256sum "$role.sha256")" > "$role.seal"
echo SEALED
