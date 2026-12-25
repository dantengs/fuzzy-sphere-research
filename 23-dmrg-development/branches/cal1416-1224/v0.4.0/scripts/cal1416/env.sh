#!/bin/bash
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/launch:$PWD/pinned:$PWD/probe:$PWD/readout:$PWD:$PWD/scripts/cal14:$PWD/scripts/fastg:$PWD/scripts/physics_jt:$PWD/scripts/calibration:$PWD/scripts/coupling_n6:$PWD/a11/v0.3.0:$PWD/a11/v0.3.0/tests:$PWD/batch"
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export DQCP_ENV_MANIFEST_SHA256=e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac
export DQCP_ENV_MIB=96
