#!/bin/bash
# Prepared only. Do not submit until the N12 deployment is reviewed.
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1200G
#SBATCH --time=3-00:00:00
#SBATCH --job-name=ZhouN12Resource
#SBATCH --output=n12-resource-%j.out
#SBATCH --error=n12-resource-%j.err
set -euo pipefail

# Source n12_resource_config.sh and set N12_STAGE before submission.
: "${N12_ROOT:?N12_ROOT must name the staged deployment}"
: "${N12_PACKAGE_DIR:?N12_PACKAGE_DIR must name the tested package}"
: "${N12_PACKAGE_MODE:?N12_PACKAGE_MODE must be original or tiled after N11 gate}"
: "${N12_PACKAGE_TREE_SHA:?expected Julia .jl source-tree SHA required}"
: "${N12_RUNNER_SHA:?frozen runner SHA required}"
: "${N12_C2_HELPER_SHA:?frozen C2 helper SHA required}"
: "${N12_PREFLIGHT_SHA:?preflight script SHA required}"
: "${N12_SEG_OPERATOR_SHA:?approved seg_operator.jl SHA required}"
: "${N12_STAGE:?N12_STAGE must be segments or pair, submitted as separate jobs}"
test "$N12_STAGE" = segments || test "$N12_STAGE" = pair
test "$N12_PACKAGE_MODE" = original || test "$N12_PACKAGE_MODE" = tiled
JULIA=${N12_JULIA:-/cluster/releases/current/software/julia/1.11.7/bin/julia}
CHECKPOINT=${N12_CHECKPOINT:-$N12_ROOT/checkpoints/n12_resource_preflight}
RUNNER=$N12_ROOT/scripts/run_so5_resume.jl
HELPER=$N12_ROOT/scripts/so5_c2_density_phase.jl
SCRIPT=$N12_ROOT/scripts/n12_resource_preflight.jl
SEG_OPERATOR=$N12_PACKAGE_DIR/src/so3lver/core/seg_operator.jl
TEST=$N12_ROOT/review/n11_n12_dimensions/verify_independently.py

test -x "$JULIA" && test -f "$RUNNER" && test -f "$HELPER" && test -f "$SCRIPT" && test -f "$TEST" && test -f "$SEG_OPERATOR"
test "$(sha256sum "$RUNNER" | cut -d' ' -f1)" = "$N12_RUNNER_SHA"
test "$(sha256sum "$HELPER" | cut -d' ' -f1)" = "$N12_C2_HELPER_SHA"
test "$N12_RUNNER_SHA" = 83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$N12_C2_HELPER_SHA" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum "$SCRIPT" | cut -d' ' -f1)" = "$N12_PREFLIGHT_SHA"
test "$(sha256sum "$SEG_OPERATOR" | cut -d' ' -f1)" = "$N12_SEG_OPERATOR_SHA"
if [[ "$N12_PACKAGE_MODE" == tiled ]]; then
    test "$N12_SEG_OPERATOR_SHA" = e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36
else
    test "$N12_SEG_OPERATOR_SHA" = a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6
fi
python3 "$TEST" > "$N12_ROOT/n12-independent-dimensions.txt"
grep -q 'N=12: all 18 blocks match' "$N12_ROOT/n12-independent-dimensions.txt"

export JULIA_DEPOT_PATH=${N12_DEPOT_PATH:-$N12_ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot}
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export N12_DENSE_GUARD_GIB=900
mkdir -p "$CHECKPOINT" "$N12_ROOT/depot"
exec 9>"$CHECKPOINT/.job.lock"
flock -n 9 || { echo 'N12 checkpoint is locked by another job' >&2; exit 73; }

echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=${SLURM_JOB_ID:-local}"
echo 'scope=N12 segments plus (sA,sB,L)=(1,1,2) H/C2 phased build; no eigensolve or spectrum'
echo 'g=0.9753477137817606 PROVISIONAL RESOURCE MODEL ONLY; N12 g* is unknown'
echo 'freeze=Zhou_v0.0.3 physics expressions; nonzero-g channel structure retained'
echo "stage=$N12_STAGE package_mode=$N12_PACKAGE_MODE threads=64 BLAS=1 exclusive memory_request=1200G monitor_terminate_at=1050GiB"

# The Julia receipt checks the package tree SHA against this value before any
# expensive work. A changed package cannot silently reuse a checkpoint.
export N12_EXPECT_PACKAGE_SHA=$N12_PACKAGE_TREE_SHA
cd "$N12_ROOT"
COMMAND=(python3 "$N12_ROOT/scripts/monitor_n12_resource.py" 1050
    "$CHECKPOINT/process-memory-${N12_STAGE}.tsv" --
    "$JULIA" --startup-file=no --project="$N12_PACKAGE_DIR" --threads=64
    "$SCRIPT" 12 0.9753477137817606 "$N12_STAGE" "$CHECKPOINT")
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$CHECKPOINT/time-${N12_STAGE}-${SLURM_JOB_ID:-local}.txt" "${COMMAND[@]}"
else
    echo '/usr/bin/time absent; stages.tsv and process-memory samples remain the telemetry source'
    "${COMMAND[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
