#!/bin/bash
# N=8 vacuum, stages 500/1000: node-local vs NFS scratch, 64 vs 16 threads (same node).
#SBATCH -J fs_bench
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread --mem=60G --time=04:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err
source /nfs/work/researcher/dqcp_dmrg/venv_block2/bin/activate
cd /nfs/work/researcher/dqcp_dmrg/v0.1.0
export MKL_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores
B=/nfs/work/researcher/dqcp_dmrg/v0.1.0/bench/io_threads_$SLURM_JOB_ID; mkdir -p $B
for case in "local 64" "nfs 64" "local 16"; do
  set -- $case; where=$1; th=$2
  if [ $where = local ]; then scr=/tmp/fsbench_${SLURM_JOB_ID}_$th; else scr=$B/scr_$th; fi
  cat > $B/c_${where}_$th.toml <<EOT
N = 8
g = 0.9
out = "$B/out_${where}_$th"
scratch_root = "$scr"
n_threads = $th
stack_mem_gb = 20
bond_dims = [500, 1000]
sweeps_per_stage = 8
iprint = 0
EOT
  export OMP_NUM_THREADS=$th
  s=$(date +%s); python -u -m fsdmrg.run $B/c_${where}_$th.toml vacuum > $B/log_${where}_$th 2>&1
  echo "CASE $where threads=$th wall=$(( $(date +%s)-s ))s"; grep STAGE $B/log_${where}_$th | python3 -c "
import sys,json
for l in sys.stdin:
    d=json.loads(l[6:]); print('  M',d['bond_dim'],'E',d['energy_physical'],'dmrg_s',round(d['dmrg_seconds'],1),'sweeps',d['n_sweeps'])"
  rm -rf /tmp/fsbench_${SLURM_JOB_ID}_$th
done
