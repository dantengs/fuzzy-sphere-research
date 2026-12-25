"""Frozen scientific screens, applied after both inputs have been sealed."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.stats import t


def coordinates(energy):
    g = energy[1:] - energy[0]
    if g[2] == 0:
        raise ArithmeticError("tensor denominator")
    return np.r_[energy, g, 3*g[:2]/g[2]]


def score(n, mc, ed, trial, audit):
    if not audit["ok"] or audit["n"] != n:
        raise ValueError("independent replay incomplete")
    ref = coordinates(ed["energy"])
    variational = np.array([coordinates(e) for e in trial["energy"]])
    scale = np.r_[np.repeat(ref[6], 4), np.abs(ref[4:])]
    c = float(t.ppf(1-0.05/450, 63))
    value, se, bias = (mc[name].reshape(3, 2, 9) for name in ("value", "se", "bias"))
    y, err = value[0], se[0]
    w = c*err+1e-8
    replica = np.abs(value[1]-value[2])
    replica_width = c*np.hypot(se[1], se[2])+1e-8
    diff = np.hstack((-np.eye(9), np.eye(9)))
    cov = diff @ mc["cov"][0] @ diff.T
    if np.min(np.diag(cov)) < -1e-15:
        raise ArithmeticError("paired variance")
    paired_w = c*np.sqrt(np.maximum(np.diag(cov), 0))+1e-8
    delta = variational[1]-variational[0]
    delta_err = (y[1]-y[0])-delta
    tests = dict(
        positive=np.array(bool(audit["trial_positive"] and mc["nonpositive"] == 0)),
        resolved=y[:, 6] > 10*err[:, 6],
        interval=np.abs(y-variational) <= w,
        precision=w <= .015*scale,
        replica=replica <= replica_width,
        bias=np.abs(bias[0]) <= .5*err+1e-8,
        truncation=np.abs(variational-ref) <= np.array([[.020], [.010]])*scale,
        stable=np.abs(delta) <= .015*scale,
        paired=np.abs(delta_err) <= paired_w,
        total=np.abs(y-ref)+w <= .050*scale,
        upper_bound=variational[:, :4] >= ref[:4]-2e-8,
        monotone=delta[:4] <= 2e-8)
    cost = {}
    for product, fields in ((mc, ["mc_wall", "mc_cpu", "mc_rss_kb", "sample_wall", "dp_entries"]),
                            (ed, ["ed_wall", "ed_cpu", "ed_rss_kb"])):
        cost.update({k: product[k].item() for k in fields})
    return dict(n=n, critical=c, passed=all(a.all() for a in tests.values()),
                checks={k: v.tolist() for k, v in tests.items()}, cost=cost,
                ref=ref.tolist(), trial=variational.tolist(), scale=scale.tolist(),
                mc=value.tolist(), se=se.tolist(), bias=bias.tolist(), w=w.tolist(),
                replica_width=replica_width.tolist(), paired_width=paired_w.tolist(),
                delta_err=delta_err.tolist(), limits=mc["limits"].tolist(),
                nonpositive=mc["nonpositive"].item(), audit=audit)


if __name__ == "__main__":
    with np.load("mc.npz") as a, np.load("ed.npz") as b, np.load("trial.npz") as d:
        result = score(int(sys.argv[1]), a, b, d, json.loads(Path("audit.json").read_bytes()))
    with open("score.json", "x") as f:
        json.dump(result, f, sort_keys=True, allow_nan=False)
