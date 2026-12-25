#!/bin/bash
# Independent original-package N12 segment basis on EPYC-4.
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=3-00:00:00
#SBATCH --job-name=ZhouN12OriginalEPYCSeg
#SBATCH --output=epyc-original-segments-%j.out
#SBATCH --error=epyc-original-segments-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouN12OriginalEPYC_20260926
CODE=$ROOT/code
PACKAGE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
OUT=$ROOT/checkpoints/n12_segments
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
cd "$CODE"
sha256sum -c deployment.sha256
test "$(sha256sum "$PACKAGE/src/so3lver/core/seg_operator.jl" | cut -d' ' -f1)" = a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6
test "$(sha256sum "$PACKAGE/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export N12_PACKAGE_MODE=original
export N12_EXPECT_PACKAGE_SHA=5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b
export N12_DENSE_GUARD_GIB=320
mkdir -p "$OUT" "$ROOT/depot"
exec 9>"$OUT/.job.lock"
flock -n 9 || { echo 'Original EPYC segment output locked' >&2; exit 73; }
echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=${SLURM_JOB_ID:-local} original_package=$PACKAGE"
echo 'scope=N12 independent full original segment basis; 64 physical/BLAS1, exclusive EPYC-4, 320GiB RSS/cgroup cap, no N12 pair yet'
COMMAND=(python3 "$CODE/monitor_n12_resource.py" 320 "$OUT/process-memory.tsv" --
    "$JULIA" --startup-file=no --project="$PACKAGE" --threads=64
    "$CODE/n12_original_segments.jl" 12 0.9753477137817606 segments "$OUT")
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$OUT/time-${SLURM_JOB_ID:-local}.txt" "${COMMAND[@]}"
else
    "${COMMAND[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
