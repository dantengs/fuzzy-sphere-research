#!/bin/bash
#SBATCH --job-name=o5cc7_smoke_4a105afd
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/work/researcher/O5cc_v007_4a105afd/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/O5cc_v007_4a105afd/slurm-%j.err
set -euo pipefail
cd '/nfs/work/researcher/O5cc_v007_4a105afd'
sha256sum --check --quiet source.sha256
export JULIA_DEPOT_PATH='/nfs/work/researcher/O5cc_v007_4a105afd/depot:/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot'
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
$T '/cluster/releases/current/software/julia/1.11.7/bin/julia' --startup-file=no --threads=8,1 --project='/nfs/work/researcher/O5cc_v007_4a105afd/code/o5_v0.0.2/runtime' '/nfs/work/researcher/O5cc_v007_4a105afd/code/o5cc_v0.0.1/bench_stream.jl' 6 stress o5cc results/smoke_n6_stress.toml
$T '/cluster/releases/current/software/julia/1.11.7/bin/julia' --startup-file=no --threads=8,1 --project='/nfs/work/researcher/O5cc_v007_4a105afd/code/o5_v0.0.2/runtime' '/nfs/work/researcher/O5cc_v007_4a105afd/code/o5cc_v0.0.1/bench_stream.jl' 7 vacuum_S o5cc results/smoke_n7_vac.toml
