"""Numerical upper bound on K=1 training weight without trusting its local fit.

Hold the other two candidate scores at their reported values. Relax common
time dependence to independent rank-one PSD matrices. Diagonal congruence
preserves that property, so spectral truncation bounds the Frobenius error.
Only the original PP1 training sample and the sixteen training deletions.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from frontend import archive
from frontend.lqcd_input import load_pp1
from .lqcd_gof import OLD


def lower(y, cov):
    """One bound for all times, another from each time marginal."""
    i, j = np.triu_indices(3)
    scale = cov.diagonal().reshape(-1, 6)[:, [0, 3, 5]]**(-.25)
    d = (scale[:, i]*scale[:, j]*np.sqrt(1.+(i != j))).ravel()
    reg = d[:, None]*cov*d
    eig = np.linalg.eigvalsh(y*scale[:, :, None]*scale[:, None, :])
    dist = (eig[:, :-1]**2).sum(1)+np.minimum(eig[:, -1], 0)**2
    marginal = [v/np.linalg.eigvalsh(reg[6*t:6*t+6, 6*t:6*t+6])[-1]
                for t, v in enumerate(dist)]
    return max(dist.sum()/np.linalg.eigvalsh(reg)[-1], *marginal)


def check(x, w, fitted):
    y = x.sum(0)/w.sum()
    h = (x-w[:, None, None, None]*y)[:, 1:]
    i, j = np.triu_indices(3)
    cov = np.cov(h[:, :, i, j].reshape(len(h), -1).T)/(len(w)*w.mean()**2)
    cov = .5*(cov+np.diag(cov.diagonal()))
    out = {}
    for band, (first, last, hi) in {"all": (1, 9, 16), "early": (1, 3, 8),
                                    "late": (9, 11, 16)}.items():
        bounds, other = [], []
        for lo in range(first, last+1, 2):
            sl = slice((lo-1)*6, hi*6)
            bound = lower(y[lo:hi+1], cov[sl, sl])
            if bound > fitted[f"{band}.{lo}.1"]["loss"]+1.e-7:
                raise ValueError("rank bound contradicts a feasible model")
            bounds.append(bound + 8+12*(lo-first))
            other.extend(fitted[f"{band}.{lo}.{k}"]["score"] for k in (2, 3))
        logodds = logsumexp(-.5*np.array(bounds))-logsumexp(-.5*np.array(other))
        out[band] = dict(score_lower=bounds, max_weight=float(np.exp(-np.logaddexp(0, -logodds))))
    return out


def run(pp1, old):
    if archive.digest(old/"report.json") != OLD:
        raise ValueError("expected original LQ1 results")
    report = json.loads((old/"report.json").read_bytes())
    cases = {}
    for n in (8, 12):
        x, w = load_pp1(pp1, n)
        name = f"n{n}_fits.json"
        if archive.digest(old/name) != report["files"][name]:
            raise ValueError("unexpected fits")
        rows = json.loads((old/name).read_bytes())
        cases[n] = []
        for row in rows[:17]:
            keep = np.ones(128, bool)
            if row["deleted"] == "train":
                keep[np.arange(128)//8 == row["group"]] = False
            cases[n].append(check(x[:128][keep], w[:128][keep], row["train"]["models"]))
    return dict(old=OLD, code=archive.digest(__file__), cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pp1", type=Path)
    parser.add_argument("old", type=Path)
    print(json.dumps(run(**vars(parser.parse_args())), indent=2, allow_nan=False))
