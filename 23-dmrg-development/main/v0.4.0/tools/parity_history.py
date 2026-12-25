"""Read-only particle-hole diagnostics at completed, explicitly named generations."""
import argparse
import json
from pathlib import Path
import resource
from time import monotonic

import numpy as np
from fsdmrg.checkpoint import _digest
from fsdmrg.verify_reduced import _columns
from spin_dmrg.checkpoint import restore
from spin_dmrg.sweep import end_sites
from spin_dmrg.verify import paths


def inspect(folder,generations):
    spec = json.loads((folder/"config.json").read_bytes())
    n = spec["N"]
    if n not in (4,5,6,7,8,10) or spec["source"]!=_digest(Path("inputs.sha256")):
        raise ValueError("mismatched source or size")
    for i in generations:
        start = monotonic()
        hist,(rev,frames,x) = restore(folder/"checkpoints",spec,i)
        sites = end_sites(n,frames,x,not rev)
        X,Y = _columns(paths(sites),(2*n,0,0,0),None,parity=True,skip_wide=True)
        g = X.T@X
        np.testing.assert_allclose(g,np.eye(2),atol=1e-7,rtol=0)
        np.testing.assert_allclose(Y.T@Y,g,atol=1e-10,rtol=0)
        p = np.diag(X.T@Y)/np.diag(g)
        residual = np.linalg.norm(Y-X*p,axis=0)/np.sqrt(np.diag(g))
        print(json.dumps(dict(sweep=len(hist),cap=hist[-1]["cap"],parity=p.tolist(),
                              parity_residual=residual.tolist(),wall_s=monotonic()-start,
                              peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
                         allow_nan=False),flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('generations',nargs='+',type=int)
    args = parser.parse_args()
    inspect(args.folder,args.generations)
