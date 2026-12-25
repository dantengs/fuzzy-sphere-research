#!/bin/bash
# Offline install of block2 0.5.4 into a venv on the cluster (no internet, system python3.9 without pip).
# Wheelhouse (built in WSL with internet):
#   pip3 download block2==0.5.4 numpy scipy psutil tomli pip --only-binary=:all: \
#        --platform manylinux2014_x86_64 --python-version 3.9 -d wheels_cp39
# Usage on the login node:
#   bash scripts/setup_env.sh /nfs/work/researcher/dqcp_dmrg/v0.1.0/wheels_cp39 /nfs/work/researcher/dqcp_dmrg/venv_block2
set -euo pipefail
WHEELS=$1
VENV=$2
python3 -m venv --without-pip "$VENV"
PIPWHL=$(ls "$WHEELS"/pip-*.whl | head -1)
"$VENV/bin/python" "$PIPWHL/pip" install --no-index --find-links "$WHEELS" pip
"$VENV/bin/python" -m pip install --no-index --find-links "$WHEELS" block2==0.5.4 numpy scipy psutil tomli
"$VENV/bin/python" - <<'EOF'
import block2, numpy, scipy, tomli
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
print("block2 ok", block2.__file__, "numpy", numpy.__version__, "scipy", scipy.__version__)
EOF
