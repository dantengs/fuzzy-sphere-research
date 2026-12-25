#!/bin/bash
# Submit after independent segment checkpoint and shared input review.
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=350G
#SBATCH --time=3-00:00:00
#SBATCH --job-name=ZhouN12OriginalEPYCPair
#SBATCH --output=epyc-original-pair-%j.out
#SBATCH --error=epyc-original-pair-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouN12OriginalEPYC_20260926
CODE=$ROOT/code
PACKAGE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
SEGMENT=$ROOT/checkpoints/n12_segments/segment_spaces.ckpt
INPUT=/nfs/work/researcher/ZhouN12Resource_20260926/shared/max_pair_psi_f64le.bin
OUT=$ROOT/checkpoints/n12_pair
REVIEWED=$ROOT/reviewed_inputs.tsv
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
cd "$CODE"
sha256sum -c deployment.sha256
test -f "$REVIEWED" && test "$(wc -l < "$REVIEWED")" = 2
SEG_SHA=$(awk -F '\t' '$1=="segment_sha256" {print $2}' "$REVIEWED")
INPUT_SHA=$(awk -F '\t' '$1=="input_sha256" {print $2}' "$REVIEWED")
[[ "$SEG_SHA" =~ ^[0-9a-f]{64}$ ]] && [[ "$INPUT_SHA" =~ ^[0-9a-f]{64}$ ]]
test "$(sha256sum "$SEGMENT/payload.jls" | cut -d' ' -f1)" = "$SEG_SHA"
test "$(cat "$SEGMENT/sha256.txt")" = "$SEG_SHA"
test "$(stat -c %s "$INPUT")" = 1267245672
test "$(sha256sum "$INPUT" | cut -d' ' -f1)" = "$INPUT_SHA"
test "$(cat "$INPUT.sha256")" = "$INPUT_SHA"
test "$(sha256sum "$PACKAGE/src/so3lver/core/seg_operator.jl" | cut -d' ' -f1)" = a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6
test "$(sha256sum "$PACKAGE/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export N12_DENSE_GUARD_GIB=320
export N12_SEGMENT_CHECKPOINT=$SEGMENT N12_EXPECT_SEGMENT_SHA=$SEG_SHA
export N12_INPUT_VECTOR=$INPUT N12_EXPECT_INPUT_SHA=$INPUT_SHA
mkdir -p "$OUT" "$ROOT/depot"
exec 9>"$OUT/.job.lock"
flock -n 9 || { echo 'Original EPYC pair output locked' >&2; exit 73; }
echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=${SLURM_JOB_ID:-local}"
echo 'scope=N12 exact (1,1,2) D=158405709 original A co-resident H/C2, shared psi, no eigsolve; Slurm hard 350GiB, fast monitor guard 340GiB'
COMMAND=(python3 "$CODE/monitor_fast.py" 340 "$OUT/process-memory.tsv" --
    "$JULIA" --startup-file=no --project="$PACKAGE" --threads=64
    "$CODE/n12_original_pair.jl" 12 0.9753477137817606 "$OUT")
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$OUT/time-${SLURM_JOB_ID:-local}.txt" "${COMMAND[@]}"
else
    "${COMMAND[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
