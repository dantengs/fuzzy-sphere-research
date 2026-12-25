"""Small independent wrapper check. Do not start a calibration."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import numpy as np

from boundary import boundary_energies
from env_batch.benchmark import Batch
from env_reuse.views import Views
from spin_dmrg import channels, checkpoint, davidson, expand, fastenv, sweep


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


provider,role = sys.argv[1:]
require(role=="pair" and provider in ("s12","s14"),"wrong worker arguments")
source = (Path(provider)/"v0.4.0"/"spin_dmrg").resolve()
for mod in (channels,checkpoint,davidson):
    require(Path(mod.__file__).resolve().parent==source,"source shadowed")
require(Batch is Views and sweep.Model is channels.Model,"wrong dispatch")
batch = Batch()
expand.grow = sweep.grow = batch.grow
engine = sweep.Sweeps(4,1.050370622536859,2,1240702,64,64,krylov=True)
memo = fastenv._CACHE[engine.models[0]].couplings
require(memo.budget==int(os.environ["DQCP_ENV_MIB"])<<20,"wrong allowance")
require(not engine.skip_edge and engine.shared and engine.local_only and engine.reuse_support,
        "missing sweep flags")
rows = []
for direction in ("right","left"):
    scan = engine.sweep(64)
    e,l = boundary_energies(engine)
    error = float(np.max(abs(e+8*l-scan["aux"])))
    require(scan["direction"]==direction and error<1e-8 and e[0]<e[1],"boundary")
    require(max(max(r["residual"]) for r in scan["records"])<=1e-9,"solver")
    rows.append(dict(energy=e.tolist(),L2=l.tolist(),error=error))
require(memo.hits and batch.tiles and engine.shared.calls,"missing work")
print("WRAPPER_OK",json.dumps(dict(provider=provider,budget=memo.budget,
      channels=sha256(Path(channels.__file__).read_bytes()).hexdigest(),rows=rows)),flush=True)
