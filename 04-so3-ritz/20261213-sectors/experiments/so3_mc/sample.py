"""Two independent estimators, exclusive outputs, no import of many-body ED."""
import hashlib
import json
import os
import platform
from pathlib import Path
import sys
import time

import numba
import numpy as np
import scipy

import fields
from states import CACHE, CHANNELS, Local, sampler

HERE = Path(__file__).resolve().parent
PLAN = json.loads((HERE/"plan.json").read_text())
SOURCES = [HERE/name for name in ("states.py", "fields.py", "sample.py", "analyse.py",
                                   "plan.json", "plan.md")]
SOURCES += [HERE.parents[1]/"reference"/"dqcp_v2"/name
            for name in ("propagator.py", "model.py")]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stream(*key):
    return np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence(key)))


def vmc_group(model, size, unrank, cfg, group):
    """Uniform IID sampling. Only combine repeated draws within this group."""
    rng = stream(cfg["seed"], model.n, group)
    ranks, hits = np.unique(rng.integers(size, size=cfg["draws"]), return_counts=True)
    values = np.array([[model.power(unrank(int(i)), k) for k in range(cfg["depth"]+1)]
                       for i in ranks])
    return (size/cfg["draws"])*np.einsum("r,ric,rjc->cij", hits, values, values)


def measure(n, method, dt, out):
    cfg = PLAN[method]
    g = PLAN["g"]
    start = time.perf_counter()
    data, diag = [], []
    if method == "vmc":
        model = Local(n, g)
        size, unrank = sampler(n)

        def draw(group):
            return vmc_group(model, size, unrank, cfg, group), np.empty(0)
        names = CHANNELS
    else:
        p = fields.QuadratureStrang2(n, g, dt, backend="numba")

        def draw(group):
            rng = stream(cfg["seed"], n, round(dt*10000), group)
            return fields.group(p, cfg["theta"], cfg["walkers"], rng)
        names = fields.NAMES
    for group in range(cfg["groups"]):
        try:
            a, d = draw(group)
            if not np.isfinite(a).all() or not np.isfinite(d).all():
                raise ArithmeticError("nonfinite data")
            data.append(a)
            diag.append(d)
        except Exception:
            np.savez_compressed(out/"failed.npz", group=group, n=n, dt=dt, method=method,
                                data=data, diag=diag)
            raise
    info = dict(n=n, dt=dt, method=method, channels=names, replay=True)
    if method == "vmc":
        info.update(sector_size=size, row_cache_capacity=CACHE, row_misses=model.row.cache_info().misses)
    a, d = draw(0)
    if not np.array_equal(a, data[0]) or not np.array_equal(d, diag[0]):
        raise ArithmeticError("group 0 replay failed")
    path = out/f"{method}_n{n}_{round(dt*10000)}.npz"
    np.savez_compressed(path, data=data, diag=diag)
    info.update(file=path.name, sha256=sha(path), seconds=round(time.perf_counter()-start, 4))
    print(path.name, info["seconds"], "s, replay OK", flush=True)
    return info


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    meta = dict(plan=PLAN, python=platform.python_version(), platform=platform.platform(),
                numpy=np.__version__, scipy=scipy.__version__, numba=numba.__version__,
                threads={k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                                         "OMP_NUM_THREADS", "NUMBA_NUM_THREADS")},
                sources={f.name: sha(f) for f in SOURCES}, runs=[])
    (out/"inputs.json").write_text(json.dumps(meta, indent=2)+"\n")
    for method, dt in [("vmc", 0)]+[("fields", h) for h in PLAN["fields"]["steps"]]:
        for n in PLAN["n"]:
            meta["runs"].append(measure(n, method, dt, out))
    if meta["sources"] != {f.name: sha(f) for f in SOURCES}:
        raise RuntimeError("sources changed during sampling")
    (out/"complete.json").write_text(json.dumps(meta, indent=2)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
