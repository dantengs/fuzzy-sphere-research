#!/usr/bin/env bash
# Called only inside an allocated MPI job; sets a healthy single IB rail per host.
set -euo pipefail
: "${XNODE_ROOT:?set XNODE_ROOT to this source directory}"
: "${XNODE_ENV:?set XNODE_ENV to a Julia environment with system-MPI preferences}"
: "${XNODE_SHARDS:?set XNODE_SHARDS to a completed shard directory}"
: "${XNODE_OUTPUT:?set XNODE_OUTPUT to a new shared result directory}"
: "${XNODE_THREADS:?set XNODE_THREADS to allocated physical cores per rank}"

case "$(hostname -s)" in
  example-node-384-0|example-node-384-1|example-node-384-3) hca=mlx5_0 ;;
  example-node-384-2|example-node-384-4) hca=mlx5_1 ;;
  *) : "${XNODE_HCA:?unknown host; explicitly set a verified healthy XNODE_HCA}"; hca="$XNODE_HCA" ;;
esac
# Historical healthy-port map is not proof of today's link state.
grep -q 'ACTIVE' "/sys/class/infiniband/$hca/ports/1/state"
grep -q '100 Gb/sec (4X EDR)' "/sys/class/infiniband/$hca/ports/1/rate"
[[ "$(ulimit -l)" == unlimited ]] || { echo 'memlock is not unlimited in this job' >&2; exit 1; }
export UCX_NET_DEVICES="$hca:1"
export UCX_TLS=rc,sm,self
export UCX_MAX_RNDV_RAILS=1
export OMPI_MCA_pml=ucx
export JULIA_NUM_THREADS="$XNODE_THREADS"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
printf 'XNODE rank=%s host=%s device=%s cpus=%s\n' "${OMPI_COMM_WORLD_RANK:?}" "$(hostname -s)" "$UCX_NET_DEVICES" "$XNODE_THREADS"
# mpirun binds this rank to one socket's cores; localalloc places first-touch
# allocations locally without assuming a two-NUMA-domain topology.
command -v numactl >/dev/null || { echo 'numactl required for local memory policy' >&2; exit 1; }
exec numactl --localalloc julia --startup-file=no --project="$XNODE_ENV" --threads="$XNODE_THREADS" \
  "$XNODE_ROOT/bin/run_mpi.jl" "$XNODE_SHARDS" "$XNODE_OUTPUT"
