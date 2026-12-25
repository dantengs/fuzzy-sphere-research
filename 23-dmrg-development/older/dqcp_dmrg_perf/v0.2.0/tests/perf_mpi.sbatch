#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=mpi-%j.out
set -euo pipefail
umask 077
ulimit -c 0
sha256sum --quiet -c inputs.sha256
role=$1
out="$PWD/mpi-$SLURM_JOB_ID"
mkdir "$out" "$out/shared"
export PYTHONPATH="$PWD" PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
mpi=${MPI_ENV:?set MPI_ENV to the isolated block2-mpi venv}
(
    export LD_LIBRARY_PATH="$mpi/lib" PMIX_PREFIX="$mpi" OPAL_PREFIX="$mpi"
    srun --kill-on-bad-exit=1 --mpi=pmix_v3 --cpu-bind=cores --output="$out/scan-%t.log" \
        "$mpi/bin/python" -Bu tests/perf_mpi.py scan "$role" "$out"
)
# No MPI imports or rank-local operators participate in the physical measurement.
exe=/work/example/dqcp_dmrg/venv_block2/bin/python
"$exe" -Bu tests/perf_mpi.py replay "$role" "$out"
echo COMPLETE
