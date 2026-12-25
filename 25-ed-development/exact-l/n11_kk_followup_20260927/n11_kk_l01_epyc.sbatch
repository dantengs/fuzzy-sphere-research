#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=1-00:00:00
#SBATCH --job-name=N11KKL01
#SBATCH --output=/nfs/work/researcher/ZhouN11KKFollowup_20260927/n11-kk-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouN11KKFollowup_20260927/n11-kk-%j.err
set -euo pipefail

BASE=/nfs/work/researcher/ZhouN11KKFollowup_20260927
CODE=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924
RUN=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
SPECTRUM="$RUN/checkpoints/n11_gstar_k40"
PKG="$RUN/FuzzifiED.jl"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
SCALAR="$BASE/scalar_l0"
SPIN1="$BASE/spin1_l1"

export JULIA_DEPOT_PATH="$RUN/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
unset KK_PAIRS KK_SPIN1_PAIRS

test -d "$SPECTRUM" && test -d "$PKG"
test "$(sha256sum "$SPECTRUM/raw_spectrum_h.tsv" | cut -d' ' -f1)" = 11a66591e78fd557a48d4892784ce1afb02f7019ab753449226328dab5b8f70b
test "$(sha256sum "$CODE/KKProjection.jl" | cut -d' ' -f1)" = 6ee19972207cd67880ed685084aa730a3d8387284edf21a08cf5b624ba83868f
test "$(sha256sum "$CODE/ZhouGenerator.jl" | cut -d' ' -f1)" = e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a
test "$(sha256sum "$CODE/run_zhou_kk.jl" | cut -d' ' -f1)" = 731b85e968cd4cf995a914add5c51e9d69ef1eb0b3fa4356dcb8593a5180169f
test "$(sha256sum "$CODE/run_zhou_spin1_kk.jl" | cut -d' ' -f1)" = 1f06bae4e762256760095837dec6659e5df74e883a664eabb4624a730e1d8c34

echo "START=$(date -u +%FT%TZ) HOST=$(hostname) JOB=$SLURM_JOB_ID"
mkdir -p "$SCALAR" "$SPIN1"

if test -e "$SCALAR/summary.ckpt"; then
    (cd "$SCALAR/summary.ckpt" && sha256sum -c <(printf '%s  payload.jls\n' "$(cat sha256.txt)"))
    echo "RESUME_VERIFIED scalar summary"
else
    "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
        "$CODE/run_zhou_kk.jl" 11 "$SPECTRUM" "$SCALAR"
fi

if test -e "$SPIN1/summary.ckpt"; then
    (cd "$SPIN1/summary.ckpt" && sha256sum -c <(printf '%s  payload.jls\n' "$(cat sha256.txt)"))
    echo "RESUME_VERIFIED spin1 summary"
else
    "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
        "$CODE/run_zhou_spin1_kk.jl" 11 "$SPECTRUM" "$SCALAR" "$SPIN1"
fi

echo "END=$(date -u +%FT%TZ)"
