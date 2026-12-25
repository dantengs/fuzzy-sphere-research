"""Predeclared diagnostics. Combine raw groups before every nonlinear operation."""
import json
from pathlib import Path
import sys

import numpy as np

from sample import PLAN, SOURCES, sha


def replicas(data):
    """Full mean, then all leave-one-independent-group-out means."""
    total = data.sum(axis=0, keepdims=True)
    return np.concatenate([total/len(data), (total-data)/(len(data)-1)])


def stats(x):
    values = np.asarray(x)
    full, delete = values[0], values[1:]
    delta = delete-delete.mean()
    scale = (len(delete)-1)/len(delete)
    return dict(value=float(full), se=float(np.sqrt(scale*(delta@delta))),
                jack_bias=float((len(delete)-1)*(delete.mean()-full)))


def solve(gram, depth, cut, unit):
    """K_ij=<B^i v|B^j v>. Use the Hermitian part of the local H insertion."""
    metric = gram[:depth, :depth]
    norms = np.sqrt(metric.diagonal())
    if not np.all(norms > 0):
        raise ArithmeticError("missing column")
    eig, axes = np.linalg.eigh(metric/np.outer(norms, norms))
    keep = eig > eig[-1]*cut
    white = axes[:, keep]/norms[:, None]/np.sqrt(eig[keep])
    h = gram[:depth, 1:depth+1]
    e, rotation = np.linalg.eigh(white.T@((h+h.T)/2)@white)
    coeff = white@rotation
    # ||(B-e)u||^2, measured on the same points. Diagnostic, not a rigorous bound.
    r = np.pad(coeff, ((1, 0), (0, 0))) - np.pad(coeff*e, ((0, 1), (0, 0)))
    r2 = (r*(gram[:depth+1, :depth+1]@r)).sum(axis=0)
    if np.min(r2) < -1.e-8:
        raise ArithmeticError("negative squared residual")
    return (e+2)*unit, unit*np.sqrt(np.maximum(r2, 0)), eig


def vmc(data, n, names):
    rows = []
    cfg = PLAN["vmc"]
    for depth in range(1, cfg["depth"]+1):
        spectra, diag = {}, {}
        for name, channel in zip(names, data.transpose(1, 0, 2, 3)):
            result = [solve(a, depth, cfg["rank_cut"], 2*n-1) for a in replicas(channel)]
            ranks = sorted({len(e) for e, _, _ in result})
            ev, res, metric = result[0]
            diag[name] = dict(ranks=ranks, metric=metric.tolist(), residual=res.tolist(),
                              energies=ev.tolist())
            if len(ranks) == 1:
                spectra[name] = np.stack([e for e, _, _ in result])
        estimates = {}
        if "vac" in spectra:
            base = spectra["vac"][:, 0]
            estimates["E0"] = stats(base)
            for key in ("J", "phi", "T", "S"):
                name, i = ("vac", 1) if key == "S" else (key, 0)
                if name in spectra and spectra[name].shape[1] > i:
                    estimates[key] = stats(spectra[name][:, i]-base)
        rows.append(dict(depth=depth, diagnostics=diag, estimates=estimates))
    return rows


def point(raw):
    a = replicas(raw)
    sign = stats(a[:, 0]/a[:, 2])
    num = stats(a[:, 0])
    cfg = PLAN["fields"]
    shares = raw[:, 2]/raw[:, 2].sum()
    eff = float(1/(shares@shares))
    im = float(np.max(abs(raw[:, 1])/raw[:, 2]))
    flags = []
    if min(a[:, 0]) <= 0:
        flags.append("NONPOSITIVE")
    if any(t["value"] < cfg["min_snr"]*t["se"] for t in (num, sign)):
        flags.append("LOW_SIGNAL")
    if eff < cfg["min_ess_fraction"]*len(raw) or max(shares) > cfg["max_share"]:
        flags.append("CONCENTRATION")
    if im > 1.e-8:
        flags.append("IMAGINARY")
    return dict(sign=sign, amplitude=num, effective_groups=eff, max_share=float(max(shares)),
                negative_fraction=float(a[0, 3]), max_relative_imag=im, flags=flags)


def slopes(data, names):
    a = replicas(data)[..., 0]
    previous = np.ones_like(a[:, 0])
    last, prev_flags = 0., {name: [] for name in names}
    rows = []
    for i, theta in enumerate(PLAN["fields"]["theta"]):
        points = {name: point(data[:, i, j]) for j, name in enumerate(names)}
        flags = {key: pt["flags"] for key, pt in points.items()}
        gaps = {}
        for j, name in enumerate(names[1:], 1):
            problems = sorted(set(flags["vac"]+flags[name]+prev_flags["vac"]+prev_flags[name]))
            if problems:
                gaps[name] = dict(flags=problems)
            else:
                ratio = (previous[:, j]/previous[:, 0])/(a[:, i, j]/a[:, i, 0])
                gaps[name] = stats(np.log(ratio)/(theta-last))
        rows.append(dict(left=last, right=theta, points=points, gaps=gaps))
        last, previous, prev_flags = theta, a[:, i], flags
    return rows


def analyse(folder):
    meta = json.loads((folder/"complete.json").read_text())
    if meta["plan"] != PLAN or meta["sources"] != {p.name: sha(p) for p in SOURCES}:
        raise ValueError("input mismatch")
    out = {}
    for entry in meta["runs"]:
        path = folder/entry["file"]
        if sha(path) != entry["sha256"]:
            raise ValueError(path)
        with np.load(path, allow_pickle=False) as f:
            data, diag = f["data"], f["diag"]
        n, names = entry["n"], entry["channels"]
        if entry["method"] == "vmc":
            out[path.stem] = vmc(data, n, names)
        else:
            out[path.stem] = dict(max_metric_error=float(diag[:, :, 2].max()),
                                  slopes=slopes(data, names))
    with (folder/"estimates.json").open("x") as f:
        json.dump(out, f, indent=1, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    analyse(Path(sys.argv[1]))
