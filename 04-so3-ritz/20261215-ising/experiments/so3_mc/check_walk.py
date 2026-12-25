"""Tiny-sector tests of normalization, support, sampled counts and Gram variance."""
from pathlib import Path
import json
import sys

import numpy as np

from walk import PLAN, Local, Proposal, stream
from states import sampler, CHANNELS


def check(n):
    model = Local(n, PLAN["g"])
    size, unrank = sampler(n)
    depth = PLAN["vmc"]["depth"]
    prop = Proposal(n, depth+1)
    basis = [unrank(i) for i in range(size)]
    # Check the on-demand recursion by explicit FORWARD evolution, reference only.
    x0 = np.array([model.shell(x)**2 for x in basis])
    z = 6/((n+2)*(n+3))
    p = np.array([[y in prop.neighbors(x) for y in basis] for x in basis], float)
    assert np.array_equal(p, p.T)
    p /= p.sum(axis=1)[:, None]
    start = x0/z
    exact = .5*start
    for _ in range(prop.steps):
        start = start@p
        exact += .5*start/prop.steps
    q = np.array([prop.q(x) for x in basis])
    assert abs(sum(q)-1) < 1.e-12 and min(q) > 0
    assert np.max(abs(exact-q)) < 1.e-13
    assert max(x0/q) <= 2*z
    for x in basis:
        assert all(y in prop.neighbors(x) for y, _ in model.row(x)[0])
    # Bound cache dependence with on-demand re-evaluation.
    cold = Local(n, PLAN["g"], cache=0)
    for x in basis[::max(1, size//5)]:
        assert np.array_equal(model.power(x, 1), cold.power(x, 1))
    draws = prop.draw(stream(2026121375, n), 131072)
    unique, hits = np.unique(draws, return_counts=True)
    assert set(unique.tolist()) == set(basis)
    freq = dict(zip(unique.tolist(), hits))
    max_z = max(abs(freq[x]-len(draws)*a)/np.sqrt(len(draws)*a*(1-a)) for x, a in zip(basis, q))
    assert max_z < 6
    # Exact single-draw relative variance of each seed norm, not of a gap.
    a = np.array([model.power(x, 0) for x in basis])**2
    def relvar(mass):
        return dict(zip(CHANNELS, ((a*a/mass[:, None]).sum(0)/a.sum(0)**2-1).tolist()))
    return dict(size=size, maximum_count_z=float(max_z), min_q=float(min(q)),
                uniform=relvar(np.full(size, 1/size)), walk=relvar(q))


if __name__ == "__main__":
    result = {n: check(n) for n in PLAN["n"]}
    print(json.dumps(result, indent=2))
    if len(sys.argv) > 1:
        with Path(sys.argv[1]).open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
