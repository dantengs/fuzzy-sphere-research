"""N=6 only. Test the physical and shifted spectra without using DMRG results."""
import json
import time
from pathlib import Path

import numpy as np

from fsdmrg import ed
from fsdmrg.run import op_builders
from small_convergence.sample import CASES


def spectrum(g):
    n = 6
    basis = ed.sector_states(n, (2*n, 4, 0, 0))
    ops = {k: ed.matrix(make(), basis) for k, make in op_builders(n, g).items()}
    h, c = ops["H"], ops["C2"]
    comm = h @ c - c @ h
    cmax = float(np.max(np.abs(comm.data), initial=0.))
    result = dict(N=n, g=g, dimension=len(basis), max_entry_commutator=cmax)
    if cmax >= 1e-10:
        raise ValueError("H is not invariant")
    for lam in (0, 1, 8):
        eig, vec = ed.lowest(h + lam*c, 2)
        x = vec[:, 0]
        memo = dict(lowest=eig[0], second=eig[1], gap=eig[1]-eig[0])
        for k, m in ops.items():
            y = m @ x
            memo[k] = float(x @ y)
            memo[k+"_residual"] = float(np.linalg.norm(y - memo[k]*x))
        if lam == 0:
            base = x
        elif lam == 1:
            trial = x
        else:
            memo["overlap_lambda1"] = abs(float(x @ trial))
            memo["overlap_bare"] = abs(float(x @ base))
        result[str(lam)] = memo
    result["threshold_estimate"] = (result["8"]["H"]-result["0"]["H"])/2
    return result


def valid(case):
    for key in ("1", "8"):
        row = case[key]
        if row["gap"] <= 1e-7:
            return False
        for tag, val in (("C2", 0), ("L2", 6), ("SA2", 0), ("SB2", 0)):
            if abs(row[tag]-val) > 1e-8 or row[tag+"_residual"] > 1e-7:
                return False
        if row["H_residual"] > 1e-7:
            return False
    return (case["8"]["overlap_lambda1"] > 1.-1e-8 and
            abs(case["8"]["H"]-case["1"]["H"]) < 1e-8 and
            case["threshold_estimate"] < 1)


if __name__ == "__main__":
    start = time.perf_counter()
    for name, coupling in (("matched", CASES[6][0]), ("original", .957361)):
        row = spectrum(coupling)
        print(name, row, flush=True)
        with Path("floor-"+name+".json").open("x") as f:
            json.dump(row, f, indent=2, allow_nan=False)
        if not valid(row):
            raise ValueError("incorrect shifted target")
    print("FLOOR_PASS", time.perf_counter()-start)
