#!/bin/bash
# Submit only after corrected-package N4/N6 gates pass. Reads Job3013 A/B;
# writes a new C′ output without touching the confounded Job3020 C receipt.
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=0-04:00:00
#SBATCH --job-name=ZhouN11PhaseCprime
#SBATCH --output=/nfs/work/researcher/phase_memory_n11_20260926/n11-cprime-%j.out
#SBATCH --error=/nfs/work/researcher/phase_memory_n11_20260926/n11-cprime-%j.err
set -euo pipefail

STAGE=/nfs/work/researcher/phase_memory_n11_20260926
PROD=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
TILED=/nfs/work/researcher/tile_segment_n11_corrected_20260926/FuzzifiED.jl
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
SEGMENT="$PROD/checkpoints/n11_gstar_k40/segment_spaces.ckpt"
LAUNCH="$PROD/scripts/launch_epyc64_physical.py"
HARNESS="$STAGE/phase_pair.jl"
COMPARATOR="$STAGE/compare_c_against_ab.py"
VALIDATOR="$STAGE/validate_corrected_source.py"
AB="$STAGE/results/n11_ab_3013"
RESULTS="$STAGE/results/n11_cprime_${SLURM_JOB_ID}"

test ! -e "$RESULTS"
mkdir -p "$RESULTS"
trap 'rc=$?; printf "exit_code=%d\nutc=%s\n" "$rc" "$(date -u +%FT%TZ)" > "$RESULTS/exit.meta"' EXIT
test -s "$AB/A/receipt.tsv" && test -s "$AB/B/receipt.tsv" && test -s "$AB/comparison.json"
test "$(sha256sum "$HARNESS" | cut -d' ' -f1)" = d5cd0c4a0953e289a2b19b249fe3bba24305aef11f5236a3a5ce1e60795f969e
test "$(sha256sum "$COMPARATOR" | cut -d' ' -f1)" = 50244886df439fe1d632c1d8c46f5ceb264152d3c9d75ca68ea9fb7977742171
test "$(sha256sum "$STAGE/compare_vectors.py" | cut -d' ' -f1)" = 38b5f5af2747aa9ddb11c876d52818d0348454ce2e776fca5963efa8f770e2df
test "$(sha256sum "$VALIDATOR" | cut -d' ' -f1)" = 869075a7e797aadf5c97119b91819c8e9a12acbb3a8dbbd06fcd22acdafa68ce
test "$(sha256sum "$PROD/scripts/run_so5_resume.jl" | cut -d' ' -f1)" = 83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$(sha256sum "$PROD/scripts/so5_c2_density_phase.jl" | cut -d' ' -f1)" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum "$LAUNCH" | cut -d' ' -f1)" = d52af663c936d899ffe014c894cd26580d1801f0bfedc04ff02821fe005b131e
test "$(sha256sum "$SEGMENT/payload.jls" | cut -d' ' -f1)" = 1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
test "$(sha256sum "$TILED/src/so3lver/core/seg_operator.jl" | cut -d' ' -f1)" = e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36
test "$(sha256sum "$TILED/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
python3 "$VALIDATOR" "$PROD/FuzzifiED.jl" "$TILED" \
  --expected-tree-sha e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1 \
  > "$RESULTS/source_gate.json"
test "$(sha256sum "$AB/A/psi.f64" | cut -d' ' -f1)" = "$(awk -F '\t' '$1=="psi_sha256" {print $2}' "$AB/A/receipt.tsv")"
test "$(sha256sum "$AB/B/psi.f64" | cut -d' ' -f1)" = "$(awk -F '\t' '$1=="psi_sha256" {print $2}' "$AB/B/receipt.tsv")"
python3 - "$AB/comparison.json" <<'PY'
import json, sys
receipt = json.load(open(sys.argv[1]))
assert receipt["accepted"] is True
assert all(x["relative_l2"] <= 1e-10 and x["max_abs"] <= 1e-8
           for x in receipt["comparisons"])
PY

export JULIA_DEPOT_PATH="$PROD/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PHASE_FROZEN_ROOT="$PROD"
export PHASE_EXPECT_SEGMENT_SHA=1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
export PHASE_EXPECT_THREADS=64 PHASE_EXPECT_BLAS_THREADS=1
export PHASE_ALLOW_TILED_PACKAGE=1
export PHASE_INPUT_VECTOR="$AB/A/psi.f64"

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "TILE_WIDTH=32 TILED_SEG_OPERATOR_SHA256=e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36 COMP_OPERATOR_SHA256=192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
echo "A_INPUT_PSI_SHA256=$(sha256sum "$PHASE_INPUT_VECTOR" | cut -d' ' -f1)"
if [[ -x /usr/bin/time ]]; then
  /usr/bin/time -v -o "$RESULTS/time-C.txt" \
    python3 "$LAUNCH" "$JULIA" --startup-file=no \
    --project="$TILED" --threads=64 "$HARNESS" \
    phased 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/C"
else
  printf 'GNU time unavailable on %s; use receipt VmHWM and stage telemetry.\n' "$(hostname)" > "$RESULTS/time-C.txt"
  TIMEFORMAT='Bash elapsed=%3R user=%3U sys=%3S'
  time python3 "$LAUNCH" "$JULIA" --startup-file=no \
    --project="$TILED" --threads=64 "$HARNESS" \
    phased 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/C"
fi
python3 "$COMPARATOR" "$AB/A" "$AB/B" "$RESULTS/C" > "$RESULTS/comparison.json"
echo "UTC_END=$(date -u +%FT%TZ)"
