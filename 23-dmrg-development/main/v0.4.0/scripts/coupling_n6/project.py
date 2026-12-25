"""Endpoint MPS matrix elements, with N=6-only Fock checks."""
import json
import resource
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import numpy as np

from fsdmrg import ab, checkpoint, ed, model, paired, verify_state
from states import ENDS, ROLES, check, checked, driver, identity


def project(d, name):
    start = perf_counter()
    raw, energies = [], []
    for side in ENDS:
        energies.append(checked(side, name))
        path, ident = Path(side)/name, identity(side, name)
        j = json.loads((path/"result.json").read_text())
        ket, rec = checkpoint.restore(d, path/"checkpoints", ident, 1)
        check(ket is not None and rec["records"] == j["records"]
              and j["identity"] == ident and rec["records"][-1]["final"], "wrong generation")
        state = d.copy_mps(ket, tag=side.upper())
        state, _ = d.adjust_mps(state, dot=1)
        raw.append(state)
        del ket
    times = {"load": perf_counter()-start}
    mats, ops = {}, {}
    for key, build in (("G", None), ("P", model.pair_interaction), ("D", model.density_interaction)):
        start = perf_counter()
        if build:
            ops[key] = build(6)
            op = ab.build_mpo(d, ops[key], name=key)
        else:
            op = d.get_identity_mpo()
        times[key+"_build"] = perf_counter()-start
        start = perf_counter()
        if key == "P":
            mat = np.diag([float(d.expectation(s, op, s)) for s in raw])
            times["P_diagonal"] = perf_counter()-start
            start = perf_counter()
            for i, j in ((0, 1), (1, 0)):
                mat[i, j] = float(d.expectation(raw[i], op, raw[j]))
            mats[key] = mat
            times["P_cross"] = perf_counter()-start
        else:
            mats[key] = paired.matrix(d, raw, op)
            times[key+"_action"] = perf_counter()-start
        del op
    start = perf_counter()
    a, b, lz = ident["sector"]
    basis = ed.sector_states(6, (12, lz, a, b))
    x = np.column_stack([verify_state._expand(d, s, f"FC{i}", basis, (12, a, b, lz))
                         for i, s in enumerate(raw)])
    ref = {"G": x.T @ x, **{k: x.T @ (ed.matrix(op, basis) @ x) for k, op in ops.items()}}
    times["fock"] = perf_counter()-start
    g, p, h = (mats[k] for k in ("G", "P", "D"))
    errors = {k: float(np.max(np.abs(mats[k]-ref[k]))) for k in mats}
    errors["skew"] = max(float(np.max(np.abs(a-a.T))) for a in mats.values())
    errors["norm"] = float(np.max(np.abs(np.diag(g)-1)))
    errors["energy"] = max(float(abs((h[i,i]-v*p[i,i])/g[i,i]-energies[i]))
                           for i, v in enumerate(ENDS.values()))
    gram = np.linalg.eigvalsh(g)
    report = dict(target=name, source=ident["source"], endpoints=list(ENDS.values()), H=energies,
                  matrices={k: m.tolist() for k, m in mats.items()}, gram=gram.tolist(),
                  errors=errors, seconds=times, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print("METRIC", json.dumps(report, allow_nan=False), flush=True)
    check(max(errors.values()) < 1e-8 and gram[0] > 1e-7, "projected matrix test failed")
    return report


if __name__ == "__main__":
    name = ROLES[int(sys.argv[1])]
    with tempfile.TemporaryDirectory(prefix="two-point-") as temp:
        d = driver(identity("left", name), temp)
        data = project(d, name)
        with Path(f"project-{name}.json").open("x") as output:
            json.dump(data, output, allow_nan=False, indent=2)
