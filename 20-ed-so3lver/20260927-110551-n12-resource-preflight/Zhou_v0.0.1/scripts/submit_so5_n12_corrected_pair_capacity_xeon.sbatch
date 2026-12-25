#!/bin/bash
# Prepared only. Submit after corrected N11 C' gate, N12 segments checkpoint,
# shared input and cross-package witness are separately reviewed.
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1450G
#SBATCH --time=3-00:00:00
#SBATCH --job-name=ZhouN12PairCprime
#SBATCH --output=n12-corrected-pair-%j.out
#SBATCH --error=n12-corrected-pair-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouN12Resource_20260926
PKG=/nfs/work/researcher/tile_segment_n11_corrected_20260926/FuzzifiED.jl
SEG=$ROOT/checkpoints/n12_resource_preflight/segment_spaces.ckpt
WITNESS=$ROOT/compat/n12-corrected
INPUT=$ROOT/shared/max_pair_psi_f64le.bin
OUT=$ROOT/corrected_pair_capacity
SCRIPT=$ROOT/scripts/n12_corrected_pair_capacity.jl
MONITOR=$ROOT/scripts/monitor_n12_resource.py
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
: "${N12_EXPECT_SEGMENT_SHA:?approved Job3021 segment payload SHA required}"
: "${N12_EXPECT_WITNESS_SHA:?approved corrected compatibility witness SHA required}"
: "${N12_EXPECT_INPUT_SHA:?approved shared input vector SHA required}"
: "${N12_PAIR_SCRIPT_SHA:?approved corrected pair harness SHA required}"

test -x "$JULIA" && test -f "$SCRIPT" && test -f "$MONITOR"
test "$(sha256sum "$SCRIPT" | cut -d' ' -f1)" = "$N12_PAIR_SCRIPT_SHA"
test "$(sha256sum "$PKG/src/so3lver/core/seg_operator.jl" | cut -d' ' -f1)" = e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36
test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test "$(sha256sum "$SEG/payload.jls" | cut -d' ' -f1)" = "$N12_EXPECT_SEGMENT_SHA"
test "$(cat "$SEG/sha256.txt")" = "$N12_EXPECT_SEGMENT_SHA"
test "$(sha256sum "$WITNESS/witness.toml" | cut -d' ' -f1)" = "$N12_EXPECT_WITNESS_SHA"
test "$(cat "$WITNESS/sha256.txt")" = "$N12_EXPECT_WITNESS_SHA"
test "$(sha256sum "$INPUT" | cut -d' ' -f1)" = "$N12_EXPECT_INPUT_SHA"
test "$(cat "$INPUT.sha256")" = "$N12_EXPECT_INPUT_SHA"
test ! -e "$OUT/max_pair_resource.ckpt"
mkdir -p "$OUT" "$ROOT/depot"
exec 9>"$OUT/.job.lock"
flock -n 9 || { echo 'Another corrected pair job owns the output root' >&2; exit 73; }

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=${SLURM_JOB_ID:-local}"
echo 'scope=N12 corrected tiled maximum (1,1,2) H/C2 build+one fixed-vector action; no eigensolve, no spectrum'
echo 'g_ref=0.9753477137817606 PROVISIONAL RESOURCE MODEL ONLY; N12 g* unknown'
echo 'corrected_package_tree_sha=e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1'
echo "segment_sha=$N12_EXPECT_SEGMENT_SHA witness_sha=$N12_EXPECT_WITNESS_SHA input_sha=$N12_EXPECT_INPUT_SHA"
echo 'exclusive 64 Julia threads BLAS1 --mem=1450G monitor_cap=1350GiB'

cd "$ROOT"
COMMAND=(python3 "$MONITOR" 1350 "$OUT/process-memory.tsv" --
    "$JULIA" --startup-file=no --project="$PKG" --threads=64
    "$SCRIPT" 12 0.9753477137817606 "$SEG" "$WITNESS" "$INPUT" "$OUT")
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$OUT/time-${SLURM_JOB_ID:-local}.txt" "${COMMAND[@]}"
else
    echo '/usr/bin/time absent; stages.tsv and process-memory samples remain the telemetry source'
    "${COMMAND[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
