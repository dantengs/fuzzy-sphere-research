"""Open Spin(5) vacuum and S solve. Use the tested a11 sweep with its batching and verifier."""
from collections import Counter
import os
from pathlib import Path
import sys
import time

import numpy as np

from cases import gate, pair_spec, require, write
from spin_dmrg import checkpoint, expand, sweep, verify


def restore(folder, spec, gen):
    history, (rev, frames, x) = checkpoint.restore(folder/"checkpoints", spec, gen)
    require(len(history) == gen, "wrong generation")
    return history, sweep.end_sites(spec["N"], frames, x, not rev)


def solve(folder, spec, resume):
    cp = folder/"checkpoints"
    if resume:
        hist, state = checkpoint.restore(cp, spec)
        require(hist is not None, "no completed sweep to resume")
    else:
        folder.mkdir()
        write(folder/"input.json", spec)
        hist, state = [], None
    t0 = time.monotonic()
    run = sweep.Sweeps(spec["N"], spec["g"], spec["threads"], spec["seed"], spec["init"],
                       spec["extra"], state=state, space=spec["space"], strategy=spec["strategy"],
                       krylov=spec["krylov"], tol=spec["threshold"], filled=spec["filled"])
    del state
    from env_batch.benchmark import Batch
    batch = Batch()
    expand.grow = sweep.grow = batch.grow
    init = time.monotonic()-t0
    for i in range(len(hist), spec["sweeps"]):
        row = run.sweep(spec["cap"])
        require(len(row["records"]) == spec["N"]-1 and
                all(len(r["aux"]) == 2 and np.isfinite(r["aux"]).all() and
                    max(r["residual"]) <= spec["threshold"] for r in row["records"]),
                "incomplete or inaccurate local solution")
        row.update(init=init, job=os.environ["SLURM_JOB_ID"])
        init = 0.
        hist.append(row)
        checkpoint.save(cp, spec, hist, run.state())
        print("PASS", i+1, row["aux"], row["elapsed"], sweep.peak(), flush=True)
    require(batch.tiles > 0 or len(hist) == 0, "no batched projection")
    write(folder/"result.json", dict(identity=spec, records=hist, peak_kib=sweep.peak(),
                                    batch_tiles=batch.tiles))


def validate(folder, spec):
    from verify_join import install
    results = Counter()
    install("native", results)
    hist, sites = restore(folder, spec, spec["sweeps"])
    start = time.monotonic()
    checks = verify.verify(sites, spec["g"], spec["threads"], streamed=True)
    require(results["L_products"] and results["R_products"], "native assembly not used")
    require(len(checks) == 2 and checks[0]["energy"] < checks[1]["energy"], "root order")
    for row, aux in zip(checks, hist[-1]["aux"]):
        require(abs(row["energy"]+spec["penalty"]*row["L2"]-aux) < 1e-8 and
                row["gram_error"] < 1e-8 and abs(row["C2"]) < 1e-8 and
                abs(row["L2"]) < .01 and row["parity"] > .99, "pair identity")
        if spec["N"] == 6:
            require(max(row[k+"_residual"] for k in ("H", "L2", "C2")) < 1e-6,
                    "small pair residual")
    data = dict(identity=spec, checks=checks, assembly=dict(results), peak_kib=sweep.peak(),
                verify_s=time.monotonic()-start, job=os.environ["SLURM_JOB_ID"])
    write(folder/"checked.json", data)
    print("PHYSICS", data, flush=True)


if __name__ == "__main__":
    point, mode = sys.argv[1:]
    cfg = pair_spec(point, gate(point))
    folder = Path(point)/"pair"
    if mode == "verify":
        validate(folder, cfg)
    else:
        require(mode in ("solve", "resume"), "bad mode")
        solve(folder, cfg, mode == "resume")
