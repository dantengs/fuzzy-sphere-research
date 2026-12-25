"""Full reference driver. Runs only after a separate physics release.

Uses the same lattice functions and compiled library as the N5 validation.
No spectral estimator, energy label or Monte Carlo archive is read.
"""
import json
import os
from pathlib import Path
import sys
imported_affinity = len(os.sched_getaffinity(0))
import numpy as np
from lattice import (SAVE, MID, CUTS, TOL, outer, one_cut, collect, archive,
                     identity, digest)


def audit_generations(folder):
    spec = identity(8)
    present = [k for k in SAVE if (folder/str(k)).exists()]
    if present != list(SAVE[:len(present)]):
        raise RuntimeError("noncontiguous projection generations")
    for k in present:
        file = folder/str(k)
        rec = json.loads((file/"manifest").read_text())
        if rec != dict(step=k,spec=spec,sha256=digest(file/"state.npy")):
            raise ArithmeticError("invalid saved generation")
    return present[-1] if present else 0


def finish(run, attempt):
    data = collect(run/"cuts")
    r, n = len(range(0,8,2)), len(CUTS)
    shapes = {"one":(n,r), "late":(n,r), "two":(n,r,r), "conn":(n,r,r),
              "jm":(n,3), "j":(n,), "energy":(), "proj_error":(n,)}
    if set(data) != set(shapes):
        raise RuntimeError("missing or unknown reference fields")
    for key, shape in shapes.items():
        x = np.asarray(data[key])
        dtype = np.complex128 if key in ("one","late","two","conn") else np.float64
        if x.shape != shape or x.dtype != dtype or not np.isfinite(x).all():
            raise ArithmeticError("invalid reference layout")
    direct = data["two"]-data["late"][:,:,None]*data["one"][:,None,:]
    checks = dict(
        reflected=bool(np.array_equal(data["late"], data["one"].conj())),
        projection=bool(np.max(data["proj_error"])<=1.e-10),
        connected=bool(np.max(abs(data["conn"]-direct))<=1.e-10),
        current=bool(np.max(abs(data["j"]-data["jm"].mean(axis=1)))<=TOL
                     and np.min(data["jm"])>=0.),
        real_fit_input=bool(np.max(abs(data["conn"].imag))<=TOL),
    )
    stage = run/"attempts"/attempt
    stage.mkdir()
    archive(stage/"curve200.npz",data)
    with (stage/"flags.json").open("x") as f:
        json.dump(dict(passed=all(checks.values()),checks=checks),f,allow_nan=False)
    if not all(checks.values()):
        raise ArithmeticError("reference structure checks failed")
    with (stage/"seal").open("x") as f:
        for name in ("curve200.npz","flags.json"):
            f.write(digest(stage/name)+"  "+name+"\n")
    for file in stage.iterdir():
        file.chmod(0o400)
    stage.rename(run/"match")


def main(run, action, threads, attempt):
    if not attempt.isdigit():
        raise ValueError("expected Slurm attempt")
    if action == "merge":
        finish(run,attempt)
        return
    if threads!=256 or imported_affinity<threads:
        raise RuntimeError("unexpected allocation")
    if action == "outer":
        if audit_generations(run/"outer") != MID:
            outer(8,threads,run/"outer")
        return
    j = int(action)
    if j not in CUTS:
        raise ValueError("unregistered geometry")
    stage = run/"attempts"/f"{attempt}-cut{j}.npz"
    target = run/"cuts"/f"{j}.npz"
    if target.exists():
        raise RuntimeError("cut already committed")
    archive(stage,one_cut(8,threads,run/"outer",j))
    stage.chmod(0o400)
    os.link(stage,target)


if __name__ == "__main__":
    main(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]),sys.argv[4])
