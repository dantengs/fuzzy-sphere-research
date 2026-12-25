#!/bin/bash
set -euo pipefail
cd "$1"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/featD-release/src"
(cd featD-release; sha256sum -c freeze.sha256 --quiet)
(cd data; sha256sum -c ../verified.sha256 --quiet)
py=/scratch/researcher/venv_dqcp_v2/bin/python
exe="$PWD/featD-release/build/dqcp_cpu"
"$py" -B -m validation.replay data/analysis8 "$exe"_fields data/feat-legacy --spot "$exe"_spot --blas "$PWD/runtime/libscipy_openblas64_-99b71e71.so" --retain
"$py" -B - <<'PY'
from pathlib import Path
import json,numpy as np
from frontend.archive import write_json
from frontend.analysis import analyze
d=Path("data")
a=analyze([d/"analysis8"])
report=json.loads((d/"feat-legacy/replay.json").read_text())
with np.load(d/"fixtures/spot.npz",allow_pickle=False) as f:
 spot=f["fields"]
x=np.load(d/"feat-legacy/field-220.npy",allow_pickle=False)
out=dict(spot_exact=spot.tobytes()==x.tobytes(),spot_max=float(np.max(abs(spot-x))),influence=a["influence"])
write_json(d/"feat-legacy/diag.json",out)
print('historical spot exact',out["spot_exact"],'max',out["spot_max"])
for s in report["selected"]:
 print(s["measurement"],s["precision"]["comparisons"]["energy"],s["precision"]["comparisons"]["m2"])
PY
