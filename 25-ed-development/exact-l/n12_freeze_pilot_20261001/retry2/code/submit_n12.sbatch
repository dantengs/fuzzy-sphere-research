#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1450G
#SBATCH --time=3-00:00:00
#SBATCH --job-name=ZhouN12FreezePilotR2
#SBATCH --output=/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/results/slurm-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2
CODE=$ROOT/code
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
OUT=$ROOT/checkpoints/n12_g0p9753477137817606_k10
cd "$CODE"
sha256sum -c deployment.sha256
test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test "$(sha256sum "$PKG/src/so3lver/core/seg_operator.jl" | cut -d' ' -f1)" = a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6
mkdir -p "$OUT" "$ROOT/depot"
exec 9>"$ROOT/pilot.lock"
flock -n 9 || { echo 'Output already owned by another run' >&2; exit 73; }
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1 SO5_SEG_CACHE_MIB=256
export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s1_L1
unset ZHOU_STOP_AFTER_BLOCKS
export N12_DONOR_SEGMENTS=$ROOT/inputs/segment_spaces.ckpt
export N12_COMPAT_WITNESS=$ROOT/inputs/witness.toml
echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=$SLURM_JOB_ID"
echo 'N12 four-block k10 pilot; frozen 5415431; ordinary Lanczos; no LockedLanczos; g provisional'
run_stage() {
    local stage=$1
    shift
    python3 "$CODE/monitor_n12_resource.py" 1350 "$ROOT/results/${stage}-${SLURM_JOB_ID}-memory.tsv" -- \
      python3 "$CODE/launch_xeon96_physical.py" "$JULIA" --startup-file=no --project="$PKG" --threads=96 "$@"
}
run_stage import "$CODE/prepare_segments.jl" 12 0.9753477137817606 10 "$OUT" 2 1e-8
run_stage spectrum "$CODE/run_so5_resume.jl" 12 0.9753477137817606 10 "$OUT" 2 1e-8
run_stage audit "$CODE/audit_selected.jl" "$OUT"
echo "UTC_END=$(date -u +%FT%TZ) selected_pilot_complete=true"
