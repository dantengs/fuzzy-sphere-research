"""Only authenticated curves. No spectrum or sampler is used in this module."""
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from sameven.analysis import shapes

PAIR = ("one", "late", "two", "conn")
ROOT = Path("evenmc")
MIRROR = Path("pairdiag/r1/attempt-43251/main/mirror")
OLD = Path("cont_general/r1/attempt-43228/N8/main")
SEALED = Path("pairanalysis/N8")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read(file):
    return json.loads(Path(file).read_text())


def save(file, obj):
    with Path(file).open("x") as f:
        json.dump(obj, f, sort_keys=True, allow_nan=False, separators=(",",":"))


def numeric(a, shape):
    require(a.shape==shape and a.dtype.kind in "fc" and np.isfinite(a).all(), "invalid curve field")
    return a


def compare(a, b):
    require(a.shape==b.shape, "overlap shape")
    err = np.abs(a-b)
    return dict(elements=a.size, max_abs=float(err.max()),
                max_scaled=float(np.max(err/np.maximum(1.,np.abs(b)))))


def arrays(src, n, pair_only=False):
    dims = shapes(n,current=not pair_only,energy=not pair_only)
    out = {key:numeric(src[key], shape) for key,shape in dims.items()}
    product = out["late"][..., :, None]*out["one"][..., None, :]
    require(np.max(abs(out["two"]-product-out["conn"]))<=1.e-9, "connected mismatch")
    return out


def merge(n, src, prior, handoff):
    data = arrays(src,n,pair_only=True)
    old = arrays(prior,5)
    stats = {}
    for key in PAIR:
        block = data[key][:,:3] if key in ("one","late") else data[key][:,:3,:3]
        rec = compare(block,old[key])
        require(max(rec["max_abs"],rec["max_scaled"]) <= 1.e-9, "old submatrix mismatch")
        stats[key] = rec
    require(np.array_equal(handoff["mirror"], data["conn"].real) and
            np.array_equal(handoff["j"], old["j"].real), "changed frozen E input")
    return dict(**data,j=old["j"],energy=old["energy"]),stats


def continuum(n, target, mirror, old, sealed):
    errors = {}
    (target/"pred").mkdir()
    for key, length in (("a",200), ("b",300)):
        name = f"curve{length}.npz"
        with (np.load(mirror/name, allow_pickle=False) as pair,
              np.load(old/name, allow_pickle=False) as original,
              np.load(sealed/"inputs"/(key+".npz"), allow_pickle=False) as handoff):
            data,errors[key] = merge(n,pair,original,handoff)
        with (target/name).open("xb") as f:
            np.savez(f,**data)
        shutil.copyfile(sealed/"full"/(key+".json"),target/"pred"/(key+".json"))
    save(target/"overlap.json",errors)


def step(n, source, target):
    with np.load(source, allow_pickle=False) as fields:
        data = arrays(fields,n)
        component = numeric(fields["jm"],(12,3))
        require(np.allclose(data["j"],component.mean(1),rtol=1e-12,atol=1e-12),
                "discrete current must average all three components")
    shutil.copyfile(source,target/"curve200.npz")
    with (target/"blind.npz").open("xb") as f:
        np.savez(f,conn=data["conn"].real,j=data["j"].real)


def predict_c(n, handoff, target):
    from sameven import exact
    with np.load(handoff, allow_pickle=False) as z:
        require(set(z.files)=={"conn","j"}, "step handoff")
        result = exact(n,z["conn"],z["j"])
    save(target/"c.json",result)


if __name__=="__main__":
    task = sys.argv[1]
    if task=="merge":
        continuum(8,ROOT/"continuum",MIRROR,OLD,SEALED)
    elif task=="step":
        step(8,Path(sys.argv[2]),ROOT/"step")
    elif task=="predict_c":
        predict_c(8,ROOT/"step/blind.npz",ROOT/"c")
    else:
        raise ValueError("unknown curve stage")
