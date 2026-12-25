#!/bin/bash
# Original Zhou N12 H/C2 capacity probe. Submit only after the Job 3021
# checkpoint and cross-package witness are validated and reviewed.
#SBATCH --partition=long
#SBATCH --nodelist=example-node-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1450G
#SBATCH --time=3-00:00:00
#SBATCH --job-name=ZhouN12OriginalCapacity
#SBATCH --output=n12-original-capacity-%j.out
#SBATCH --error=n12-original-capacity-%j.err
set -euo pipefail

PACKAGE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
SEGMENT=/nfs/work/researcher/ZhouN12Resource_20260926/checkpoints/n12_resource_preflight/segment_spaces.ckpt
ROOT=/nfs/work/researcher/ZhouN12OriginalBaseline_20260926
CODE=$ROOT/code
OUT=$ROOT/checkpoints/n12_original_max_pair
WITNESS=$ROOT/compat/segment_witness
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
INPUT=/nfs/work/researcher/ZhouN12Resource_20260926/shared/max_pair_psi_f64le.bin
REVIEWED=$ROOT/reviewed_inputs.tsv

test -f "$REVIEWED" || { echo "Missing root-reviewed witness/input SHA receipt: $REVIEWED" >&2; exit 66; }
test "$(wc -l < "$REVIEWED")" = 2
N12_EXPECT_WITNESS_SHA=$(awk -F '\t' '$1=="witness_sha256" {print $2}' "$REVIEWED")
N12_EXPECT_INPUT_SHA=$(awk -F '\t' '$1=="input_sha256" {print $2}' "$REVIEWED")
[[ "$N12_EXPECT_WITNESS_SHA" =~ ^[0-9a-f]{64}$ ]]
[[ "$N12_EXPECT_INPUT_SHA" =~ ^[0-9a-f]{64}$ ]]
N12_BASELINE_RUNNER_SHA=53b5df538acbea3bfe5884b3d48e06a794fdb501000acca3e6258c1341ae5a95
N12_BASELINE_MONITOR_SHA=7d6455204472640917d1311f81af8906f2557e1d5ea624d581936dabd9536306
test -x "$JULIA"
test -d "$PACKAGE" && test -f "$SEGMENT/payload.jls" && test -f "$SEGMENT/sha256.txt"
test -f "$WITNESS/witness.toml" && test -f "$WITNESS/sha256.txt"
test "$(sha256sum "$CODE/n12_original_baseline.jl" | cut -d' ' -f1)" = "$N12_BASELINE_RUNNER_SHA"
test "$(sha256sum "$CODE/monitor_n12_resource.py" | cut -d' ' -f1)" = "$N12_BASELINE_MONITOR_SHA"
test "$(sha256sum "$CODE/run_so5_resume.jl" | cut -d' ' -f1)" = 83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$(sha256sum "$CODE/so5_c2_density_phase.jl" | cut -d' ' -f1)" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum "$PACKAGE/src/so3lver/core/seg_operator.jl" | cut -d' ' -f1)" = a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6
test "$(sha256sum "$PACKAGE/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test "$(sha256sum "$WITNESS/witness.toml" | cut -d' ' -f1)" = "$N12_EXPECT_WITNESS_SHA"
test "$(cat "$WITNESS/sha256.txt")" = "$N12_EXPECT_WITNESS_SHA"
test "$(sha256sum "$SEGMENT/payload.jls" | cut -d' ' -f1)" = "$(cat "$SEGMENT/sha256.txt")"
test -f "$INPUT" && test -f "$INPUT.sha256"
test "$(stat -c %s "$INPUT")" = 1267245672
test "$(sha256sum "$INPUT" | cut -d' ' -f1)" = "$N12_EXPECT_INPUT_SHA"
test "$(cat "$INPUT.sha256")" = "$N12_EXPECT_INPUT_SHA"

export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export N12_DENSE_GUARD_GIB=900
export N12_SEGMENT_CHECKPOINT=$SEGMENT N12_COMPAT_WITNESS_DIR=$WITNESS
export N12_INPUT_VECTOR=$INPUT
export N12_EXPECT_WITNESS_SHA N12_EXPECT_INPUT_SHA
mkdir -p "$OUT" "$ROOT/depot"
exec 9>"$OUT/.job.lock"
flock -n 9 || { echo 'Original baseline output is locked by another job' >&2; exit 73; }

echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=${SLURM_JOB_ID:-local}"
echo 'scope=N12 exact (sA,sB,L)=(1,1,2), D=158405709, original Zhou A schedule: H/C2 rows and composite operators co-resident, same psi matvec; no eigsolve'
echo 'g=0.9753477137817606 PROVISIONAL RESOURCE MODEL ONLY; N12 g* unknown'
echo 'threads=64 BLAS=1 exclusive memory_request=1450G monitor_terminate_at=1350GiB'
echo "production_package=$PACKAGE segment_checkpoint=$SEGMENT witness_sha=$N12_EXPECT_WITNESS_SHA input_sha=$N12_EXPECT_INPUT_SHA"
cd "$ROOT"
COMMAND=(python3 "$CODE/monitor_n12_resource.py" 1350 "$OUT/process-memory.tsv" --
    "$JULIA" --startup-file=no --project="$PACKAGE" --threads=64
    "$CODE/n12_original_baseline.jl" 12 0.9753477137817606 "$OUT")
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$OUT/time-${SLURM_JOB_ID:-local}.txt" "${COMMAND[@]}"
else
    "${COMMAND[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
