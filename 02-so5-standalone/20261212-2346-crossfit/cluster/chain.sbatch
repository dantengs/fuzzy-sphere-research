#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
release=$(realpath "$1")
out=$(realpath -m "$2")
blas=$(realpath "$3")
action=$4
py=${DQCP_PYTHON:-python3}
cd "$release"
sha256sum -c freeze.sha256 --quiet
snapshot=$(sha256sum freeze.sha256 | cut -d' ' -f1)
[[ "$snapshot" = "${DQCP_SNAPSHOT:?submit via frontend.submit}" ]]
export DQCP_SNAPSHOT=$snapshot
export PYTHONPATH="$release/src" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
exe=$release/build/dqcp_cpu
if [[ "$action" = benchmark ]]; then
    "$py" -B -c 'import sys
from frontend.submit import benchmark_source
benchmark_source(*sys.argv[1:])' "$5" "$out"
    # Reserve reports before writing, even if an alias appeared in the queue.
    set -o noclobber
fi
mkdir -p "$out/audit"
audit=$out/audit/$SLURM_JOB_ID
exec 3> "$audit.log"
scratch=
finish() {
    rc=$?
    if [[ -n "$scratch" ]]; then
        "$py" -B -c 'import shutil,sys; shutil.rmtree(sys.argv[1])' "$scratch"
    fi
    message="exit=$rc utc=$(date -u -Is)"
    echo "$message" >&3
    echo "$message"
}
trap finish EXIT
{
    date -u -Is
    echo "$action $DQCP_SNAPSHOT"
    uname -a
    lscpu
    scontrol show job "$SLURM_JOB_ID" || true
    ldd "$exe"
    ldd "$blas"
    "$py" -V
} >&3
case "$action" in
    benchmark)
        scratch=$(mktemp -d "${TMPDIR:-/tmp}/dqcp-XXXXXXXX")
        fixtures=$scratch/fixtures
        "$py" -B -m tests.fixtures "$5" --stage "$fixtures" > "$audit.fixtures.json"
        "$py" -B -c 'import json,sys
from frontend.archive import identity
if identity(json.load(sys.stdin))!=sys.argv[1]:
    raise ValueError("fixture selection changed after submission")' "${DQCP_FIXTURES_SHA256:?}" < "$audit.fixtures.json"
        failed=0
        DQCP_TEST_EXE="$exe" DQCP_TEST_BLAS="$blas" \
            "$py" -B -m unittest discover -v -s "$release/src/tests" -t "$release/src" || failed=1
        "$py" -B -m tests.physics "$out" "$exe"_physics "$blas" || failed=1
        "$py" -B -m frontend.run "$release/src/configs/tiny.json" "$scratch/tiny" --prepare-only
        "${exe}_boundary" "$scratch/tiny/input.bin" "$blas" > "$out/boundary.json" &&
            cat "$out/boundary.json" || failed=1
        if "$py" -B -m tests.benchmark "$fixtures" "$out" "$exe" "$blas"; then
            trials=$("$py" -B -c 'import json,sys;print(json.load(open(sys.argv[1]))["folder"])' "$out/benchmark.json")
            "$py" -B -m validation "$trials/tiny-full-regular" "$out/validation.json" || failed=1
            "$py" -B -m validation.replay "$trials/tiny-full-regular" "${exe}_fields" "$out/replay-tiny-$SLURM_JOB_ID" || failed=1
            "$py" -B -m validation.replay "$trials/n8_probe-full-regular" "${exe}_fields" "$out/replay-n8-$SLURM_JOB_ID" || failed=1
        else
            failed=1
        fi
        if [[ -e "$fixtures/spot.npz" ]]; then
            "$py" -B -m tests.spot "$out/spot" "${exe}_spot" "$blas" --fixtures "$fixtures" || failed=1
        fi
        if [[ -e "$fixtures/bridge.bin" ]]; then
            "${exe}_bridge" "$fixtures/bridge.bin" "$blas" > "$out/bridge.json" &&
                cat "$out/bridge.json" || failed=1
        fi
        exit "$failed" ;;
    run)
        cfg=$5
        chain=${SLURM_ARRAY_TASK_ID:-0}
        dir=$out/chain-$chain
        "$py" -B -u -m frontend.run "$cfg" "$dir" --release "$release" --binary "$exe" --blas "$blas" --chain-id "$chain"
        report="$out/analysis-$chain.json"
        if [[ -e "$report" ]]; then report="$out/analysis-$chain-$SLURM_JOB_ID.json"; fi
        "$py" -B -m frontend.analysis "$dir" --output "$report"
        if [[ -n "${6:-}" ]]; then
            test "$chain" = 0
            "$py" -B -m tests.legacy "$dir" "$6" "$out/legacy.json"
        fi ;;
    *) exit 2 ;;
esac
