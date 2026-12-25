"""Frozen scientific screens, applied after both inputs have been sealed."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.stats import t
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parent))
from moments import FAMILIES, WIDTH, observables


def trial_values(n, trial, mc, shallow):
    energy, vectors = [], []
    for i in range(5):
        b = trial[f"B{i}"]
        if shallow:
            b = b[:, mc[f"mask{i}"]]
        u, _ = np.linalg.qr(b)
        hb = trial[f"HB{i}"]
        if shallow:
            hb = hb[:, mc[f"mask{i}"]]
        transform = np.linalg.solve(u.T @ b, np.eye(u.shape[1]))
        op = u.T @ hb @ transform
        e, c = eigh((op+op.T)/2)
        energy.append(e)
        vectors.append(transform @ c)
    moments = []
    for v, a, _ in FAMILIES:
        b, lb = trial[f"B{v}"], trial[f"LB{a}"]
        if shallow:
            b, lb = b[:, mc[f"mask{v}"]], lb[:, mc[f"mask{a}"]]
        moments.append((b @ vectors[v]).T @ (lb @ vectors[a]))
    return observables(n, energy, moments)


def score(n, mc, ed, trial, audit):
    if not audit["ok"] or audit["n"] != n:
        raise ValueError("independent replay incomplete")
    ref = observables(n, [ed[f"E{i}"] for i in range(5)], [ed["L3"], ed["L4"]])
    variational = np.array([trial_values(n, trial, mc, shallow) for shallow in (True, False)])
    for key, z in (("trial", variational), ("ref", ref)):
        if not np.allclose(audit[key], z, atol=2e-7, rtol=2e-7):
            raise ArithmeticError("inconsistent reference")
    scale = np.r_[np.repeat(abs(ref[8]), 6), np.abs(ref[6:17]), np.ones(6)]
    c = float(t.ppf(1-0.05/(2*575), 63))
    value, se, bias = (mc[name].reshape(3, 2, WIDTH) for name in ("value", "se", "bias"))
    y, err = value[0], se[0]
    w = c*err+1e-8
    replica = np.abs(value[1]-value[2])
    replica_width = c*np.hypot(se[1], se[2])+1e-8
    diff = np.hstack((-np.eye(WIDTH), np.eye(WIDTH)))
    cov = diff @ mc["cov"][0] @ diff.T
    if np.min(np.diag(cov)) < -1e-15:
        raise ArithmeticError("paired variance")
    paired_w = c*np.sqrt(np.maximum(np.diag(cov), 0))+1e-8
    delta = variational[1]-variational[0]
    delta_err = (y[1]-y[0])-delta
    tests = dict(
        positive=np.array(bool(np.all(ref[6:13] > 0) and np.all(variational[:, 6:13] > 0)
                               and mc["nonpositive"] == 0)),
        resolved=y[:, 11:13] > 10*err[:, 11:13],
        unambiguous=np.array(not audit["ambiguous"]),
        identity_mc=y[:, 17:]-w[:, 17:] >= .90,
        identity_trial=variational[:, 17:] >= .90,
        identity_ed=ref[17:] >= .90,
        independent_T=np.abs(y[:, 15]-3)+w[:, 15] <= .15,
        independent_epsilon=np.abs(y[:, 16]-1)+w[:, 16] <= .10,
        interval=np.abs(y-variational) <= w,
        precision=w <= .015*scale,
        replica=replica <= replica_width,
        bias=np.abs(bias[0]) <= .5*err+1e-8,
        truncation=np.abs(variational-ref) <= np.array([[.020], [.010]])*scale,
        stable=np.abs(delta) <= .015*scale,
        paired=np.abs(delta_err) <= paired_w,
        total=np.abs(y-ref)+w <= .050*scale,
        upper_bound=variational[:, :6] >= ref[:6]-2e-8,
        monotone=delta[:6] <= 2e-8)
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
