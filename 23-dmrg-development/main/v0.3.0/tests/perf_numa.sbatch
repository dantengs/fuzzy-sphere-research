#!/bin/bash
#SBATCH --constraint=epyc9755
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH -B 1:128:1
#SBATCH --distribution=block:block
#SBATCH --mem=12G
#SBATCH --output=numa-%j.out
set -euo pipefail
umask 077
[[ $1 =~ ^[78]$ && $2 =~ ^(local|remote)$ ]]
sha256sum --quiet -c inputs.sha256
export PATH=/work/example/dqcp_dmrg/venv_block2/bin:$PATH
export PYTHONNOUSERSITE=1 PERF_SOCKET_ID=allocated
cpu=$(python -B tests/perf_numa.py node)
mem=$cpu
if [[ $2 == remote ]]; then mem=$((1-cpu)); fi
echo "$SLURMD_NODENAME N=$1 CPU=$cpu mem=$mem $2"
exec srun -n1 -c32 --cpu-bind=cores --mem-bind="verbose,map_mem:$mem" \
    python -Bu tests/perf_numa.py observe "$1" "$cpu" "$mem"
