"""Independent importance-sampling experiment. No fixed-M sector counter or basis."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import factorial
from pathlib import Path
import json
import sys

import numpy as np

from analyse import vmc
from sample import PLAN, sha, stream
from states import CACHE, CHANNELS, Local, shell

ROOT = 2026121374
RUNS = 16


def shells(n):
    """Orbit of a given occupation histogram, mass proportional to |A|^2."""
    words, mass = [], []
    for r in range(n//2+1):
        for u in range(n//2-r+1):
            for p in range(n-2*r-2*u+1):
                q = n-2*r-2*u-p
                words.append([9]*p+[6]*q+[3]*r+[12]*r+[5]*u+[10]*u)
                multiplicity = factorial(n)//(factorial(p)*factorial(q)*(factorial(r)*factorial(u))**2)
                a = shell(n, sum(b << (4*i) for i, b in enumerate(words[-1])))
                mass.append(multiplicity*a*a)
    z = 6/((n+2)*(n+3))
    if abs(sum(mass)/z-1) > 1.e-12:
        raise ArithmeticError("bad shell normalization")
    return np.array(words), np.array(mass)/z


def exchanges(n):
    """Two occupied to two empty modes of the same total m, spin and valley."""
    sectors = defaultdict(list)
    for i, j in combinations(range(4*n), 2):
        key = (i//4+j//4, (i%4)//2+(j%4)//2, i%2+j%2)
        sectors[key].append((1 << i) | (1 << j))
    return [(a, b) for masks in sectors.values() for a, b in combinations(masks, 2) if not (a & b)]


class Proposal:
    """Half shell draws, half uniform mixture of 1,...,steps local random walks."""
    def __init__(self, n, steps):
        if not 2 <= n <= 15:
            raise ValueError("int64 sampling prototype supports 2..15 orbitals")
        self.n, self.steps = n, steps
        self.words, self.mass = shells(n)
        self.moves = exchanges(n)
        self.neighbors = lru_cache(CACHE)(self._neighbors)
        self.prob = lru_cache((steps+1)*CACHE)(self._prob)
        self.q = lru_cache(CACHE)(self._q)

    def _neighbors(self, x):
        return (x,)+tuple(x ^ a ^ b for a, b in self.moves if (x & (a | b)) in (a, b))

    def _prob(self, x, k):
        if k == 0:
            return shell(self.n, x)**2*((self.n+2)*(self.n+3)/6)
        # Uniform out-neighbor choice, hence divide by the SOURCE degree.
        return sum(self.prob(y, k-1)/len(self.neighbors(y)) for y in self.neighbors(x))

    def _q(self, x):
        return .5*(self.prob(x, 0)+sum(self.prob(x, k) for k in range(1, self.steps+1))/self.steps)

    def draw(self, rng, draws):
        ids = rng.choice(len(self.mass), draws, p=self.mass)
        start = rng.permuted(self.words[ids], axis=1)
        x = start@(1 << (4*np.arange(self.n)))
        lengths = np.maximum(0, rng.integers(1-self.steps, self.steps+1, draws))
        for k in range(self.steps):
            ix = np.flatnonzero(lengths > k)
            if not ix.size:
                break
            rows = [self.neighbors(int(y)) for y in x[ix]]
            pick = rng.integers([len(row) for row in rows])
            x[ix] = [row[i] for row, i in zip(rows, pick)]
        return x


def group(model, proposal, cfg, seq):
    rng = stream(ROOT, model.n, seq)
    samples = proposal.draw(rng, cfg["draws"])
    unique, hits = np.unique(samples, return_counts=True)
    bits = unique.tolist()
    prob = np.array([proposal.q(x) for x in bits])
    if not (prob > 0).all():
        raise ArithmeticError("missing support")
    a = np.array([[model.power(x, k) for k in range(cfg["depth"]+1)] for x in bits])
    gram = np.einsum("r,ric,rjc->cij", hits/prob, a, a)/cfg["draws"]
    return gram


def main(out):
    out.mkdir(exist_ok=False, parents=True)
    cfg = PLAN["vmc"]
    report = dict(plan=PLAN, seed=ROOT, runs=RUNS, script=sha(Path(__file__)))
    for n in PLAN["n"]:
        model = Local(n, PLAN["g"])
        proposal = Proposal(n, cfg["depth"]+1)
        raw = np.stack([group(model, proposal, cfg, j) for j in range(RUNS*cfg["groups"])])
        if not np.array_equal(raw[0], group(model, proposal, cfg, 0)) or not np.isfinite(raw).all():
            raise ArithmeticError("bad group")
        batches = np.split(raw, RUNS)
        file = out/f"walk_n{n}.npz"
        np.savez_compressed(file, data=batches)
        report[n] = dict(file=file.name, sha256=sha(file), row_misses=model.row.cache_info().misses,
                         trials=[vmc(run, n, CHANNELS)[-1] for run in batches])
        print(n, RUNS, "repetitions complete", flush=True)
    (out/"walk.json").write_bytes((json.dumps(report, allow_nan=False)+"\n").encode())


if __name__ == "__main__":
    main(Path(sys.argv[1]))
