#!/bin/bash
# Small-N validation only. This job does not run N=10.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --job-name=ZhouResumeSmoke
#SBATCH --output=/nfs/work/researcher/ZhouSO5ResumeSmoke_20260923/results/smoke-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouSO5ResumeSmoke_20260923/results/smoke-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouSO5ResumeSmoke_20260923
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
mkdir -p "$ROOT/results"
cd "$ROOT"

run_case() {
  "$JULIA" --startup-file=no --project="$ROOT/upstream/FuzzifiED.jl" --threads=4 \
    "$ROOT/scripts/run_so5_resume.jl" "$@"
}

if [[ "${ZHOU_SMOKE_MODE:-full}" == eig_only ]]; then
  COPY="$ROOT/results/n4_eig_only_${SLURM_JOB_ID}"
  cp -a "$ROOT/results/n4" "$COPY"
  EIG=$(find "$COPY/blocks" -type d -name eig.ckpt | head -1)
  test -n "$EIG"
  BLOCK_DIR=$(dirname "$EIG")
  BLOCK_KEY=$(basename "$BLOCK_DIR")
  mv "$BLOCK_DIR/result.ckpt" "$BLOCK_DIR/result.preserved"
  echo "PHASE EIG_ONLY_RECOVERY block=$BLOCK_KEY"
  ZHOU_BLOCKS="$BLOCK_KEY" run_case 4 0.9437 2 "$COPY" 2
  test -d "$BLOCK_DIR/result.ckpt"
  echo 'PASS: eig-only recovery completed with preserved original result'
  exit 0
fi

echo 'PHASE N4_FIRST_BLOCK'
ZHOU_STOP_AFTER_BLOCKS=1 run_case 4 0.9437 2 "$ROOT/results/n4" 2
echo 'PHASE N4_RESUME_ALL'
run_case 4 0.9437 2 "$ROOT/results/n4" 2
echo 'PHASE N4_RESUME_NO_SOLVE'
run_case 4 0.9437 2 "$ROOT/results/n4" 2

echo 'PHASE N4_FINGERPRINT_REJECTION'
if run_case 4 0.9438 2 "$ROOT/results/n4" 2; then
  echo 'FAIL: wrong g was accepted'; exit 21
else
  echo 'PASS: wrong g rejected'
fi

echo 'PHASE N4_CORRUPT_CHECKPOINT_REJECTION'
mkdir -p "$ROOT/results/corrupt"
cp -a "$ROOT/results/n4/run.ckpt" "$ROOT/results/corrupt/run.ckpt"
printf X >> "$ROOT/results/corrupt/run.ckpt/payload.jls"
if run_case 4 0.9437 2 "$ROOT/results/corrupt" 2; then
  echo 'FAIL: corrupt checkpoint was accepted'; exit 22
else
  echo 'PASS: corrupt checkpoint rejected'
fi

echo 'PHASE N6_L2_C2_DIAGNOSTIC'
ZHOU_BLOCKS=s0_s0_L2 run_case 6 0.9437 4 "$ROOT/results/n6" 2
echo 'PASS: smoke sequence completed'
