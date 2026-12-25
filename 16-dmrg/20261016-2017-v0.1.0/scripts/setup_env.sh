#!/bin/bash
# Offline install of block2 0.5.4 into a venv on the cluster (compute nodes have no internet).
# 1) On a machine WITH internet (cloud/WSL), build a wheelhouse for the cluster's Python X.Y:
#      PYV=3.11   # = python3 --version on the cluster
#      pip download block2==0.5.4 numpy scipy psutil mkl intel-openmp mkl-include \
#          --only-binary=:all: --platform manylinux2014_x86_64 --python-version $PYV -d wheelhouse_cp$PYV
# 2) Copy wheelhouse_cpX.Y next to this repo on the cluster, then run on the login node:
#      bash scripts/setup_env.sh wheelhouse_cpX.Y /nfs/work/researcher/dqcp_dmrg_v010/venv_block2
set -euo pipefail
WHEELS=$1
VENV=$2
python3 -m venv "$VENV"
source "$VENV/bin/activate"
pip install --no-index --find-links "$WHEELS" block2==0.5.4 numpy scipy psutil
python - <<'EOF'
import block2, numpy, scipy
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
print("block2 ok", block2.__file__, "numpy", numpy.__version__, "scipy", scipy.__version__)
EOF
