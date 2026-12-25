"""Unshifted 64-path diagnostic. Input is the locked table alone."""
import json
from pathlib import Path
import sys
import numpy as np

WINDOWS = (4, 2, 6)
OBSERVABLES = ("F0", "D1", "D2")


def errors(values):
    # Row 0 is the pooled estimate. Subsequent rows omit one complete chain.
    replicas = values[1:]
    n = len(replicas)
    if n != 64:
        raise ValueError("need all 64 delete-one replicates")
    return np.sqrt((n-1)/n * np.sum((replicas-replicas.mean(axis=0))**2, axis=0))


def estimate(data, keep):
    weight = data["weight"][keep]
    total = weight.sum()
    if not np.isfinite(total) or total <= 0:
        raise ArithmeticError("zero pooled denominator")
    def mean(key):
        return np.tensordot(weight/total, data[key][keep], axes=(0,0))
    one, late, raw, current = map(mean, ("one","late","raw","j"))
    f0 = raw[:, 0, 0]-late[:, 0, :, None]*one[:, 0, None, :]
    d1 = raw[:, 0, 0]-.5*(raw[:, 0, 1]+raw[:, 1, 0])
    d2 = raw[:, 0, 0]-raw[:, 1, 0]-raw[:, 0, 1]+raw[:, 1, 1]
    right = one[:, 0]-one[:, 1]
    left = late[:, 0]-late[:, 1]
    return dict(one=one, late=late, raw=raw, j=current, F0=f0, D1=d1, D2=d2,
                difference_one=right, difference_late=left,
                residual_vev=left[:, :, None]*right[:, None, :], denominator=total)


def window(block, start):
    # Operator order V0,V2,V4. Symmetrize after forming the full estimator.
    s = block[..., start:start+5, 1:, 1:].real.sum(axis=-3)
    return (s+s.swapaxes(-1, -2))/2


def scales(baseline):
    diagonal = np.diagonal(baseline[:, 0, 1:, 1:].real, axis1=-2, axis2=-1)
    if np.any(diagonal <= 0):
        return None
    return np.sqrt(diagonal[:, :, None]*diagonal[:, None, :])


def summarize(estimates):
    results = []
    scale = scales(estimates["F0"])
    for label, normalizer in (("raw", 1.), ("F0_diag", scale)):
        if normalizer is None:
            continue
        for start in WINDOWS:
            for name in OBSERVABLES:
                matrices = window(estimates[name], start)/normalizer
                se = errors(matrices)
                noise = float(np.linalg.norm(se, "fro"))
                signal = float(np.linalg.norm(matrices[0], "fro"))
                results.append(dict(scale=label, j=[start,start+4], name=name,
                                    matrix=matrices[0].tolist(), se=se.tolist(),
                                    norm=signal, noise=noise,
                                    snr=signal/noise if noise > 0 else None))
    return dict(paths=64, measurement=144, primary=[4,8], scaled_defined=scale is not None,
                rows=results)


def run(table, dest):
    with np.load(table, allow_pickle=False) as f:
        data = {key:f[key] for key in ("chain", "measurement", "weight", "one","late","raw","j")}
    if not np.array_equal(data["chain"], np.arange(64)) or data["measurement"] != 144:
        raise ValueError("unexpected chain or measurement")
    if np.any((data["weight"] < 0) | (data["weight"] > 1+1e-12)):
        raise ValueError("invalid bridge ratio")
    all_rows = np.arange(64)
    replicas = [estimate(data, all_rows != omitted) for omitted in range(-1,64)]
    out = {key:np.stack([row[key] for row in replicas]) for key in replicas[0]}
    if not all(np.isfinite(x).all() for x in out.values()):
        raise ArithmeticError("nonfinite estimator")
    with (dest/"replicas.npz").open("xb") as f:
        np.savez(f, **out, omitted=np.arange(-1,64))
    with (dest/"windows.json").open("x") as f:
        json.dump(summarize(out), f, indent=2, allow_nan=False)

if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
