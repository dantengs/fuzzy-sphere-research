"""Independent N=3 finite-time-step benchmark by Gaussian single-layer integration.

Each pair of spin blocks gives the tensor product of wedge^3 of the same
one-particle exponential. Average this transfer before powering it. Distinct
scrambled Sobol nets estimate scramble-to-scramble integration variation of the
finite-net powered estimator (they do not bound nonlinear finite-net bias, which
vanishes as power increases). No Markov chains are used.
"""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

from .afqmc import _operators
from .ed import hamiltonian, exact
from .mala import _batched_expm


def _spin_indices(states, n):
    triples = list(combinations(range(2*n), n))
    triple_index = {t: i for i, t in enumerate(triples)}
    up_indices, down_indices, signs = [], [], []
    for state in states:
        up = [i for i in range(4*n) if i % 4 < 2 and state & (1 << i)]
        down = [i for i in range(4*n) if i % 4 >= 2 and state & (1 << i)]
        inversions = sum(i > j for i in up for j in down)
        signs.append((-1)**inversions)
        for occupied, indices in ((up, up_indices), (down, down_indices)):
            indices.append(triple_index[tuple(2*(i//4)+i%2 for i in occupied)])
    return np.array(triples), np.array(up_indices), np.array(down_indices), np.array(signs)


def _wedge3(b, triples):
    """Batched 3x3 minors evaluated in a fixed lexicographic Slater basis."""
    i, j, k = (a[:, None] for a in triples.T)
    a, c, d = triples.T
    return (b[:, i, a] * (b[:, j, c]*b[:, k, d] - b[:, j, d]*b[:, k, c])
            - b[:, i, c] * (b[:, j, a]*b[:, k, d] - b[:, j, d]*b[:, k, a])
            + b[:, i, d] * (b[:, j, a]*b[:, k, c] - b[:, j, c]*b[:, k, a]))


def _sum_transfer(b, triples, up, down):
    wedge = _wedge3(b, triples)
    # The final sign change to the ED bit ordering is applied once after averaging.
    u = wedge[:, up[:, None], up]
    d = wedge[:, down[:, None], down]
    return np.einsum("bij,bij->ij", u, d).real


def integrate(power=13, replicas=8, seed=37075, batch_size=128):
    if power < 2 or replicas < 2 or batch_size < 1:
        raise ValueError("require power >= 2, at least two independent scrambles and positive batch size")
    n, g, theta = 3, 1., .5
    slices = np.array([8, 16, 32])
    states, h = hamiltonian(n, g)
    triples, up, down, signs = _spin_indices(states, n)
    trial_bits = sum(9 << (4*m) for m in range(n))
    trial = np.eye(len(states))[:, states.index(trial_bits)]
    m2 = np.array([((2*bin(s & trial_bits).count("1")-2*n)/n)**2 for s in states])
    _, _, generators = _operators(n, g, theta/slices[-1])
    # Replace B by exp(A - tr(A)/(2N)) on each spin block. With N particles
    # of each spin, the two wedge products then include exp(-tr A) exactly.
    generators -= generators.trace(axis1=1, axis2=2)[:, None, None]*np.eye(2*n)/(2*n)
    count = 2**power
    estimates = []
    for scramble in range(replicas):
        child_rng = np.random.default_rng(seed + scramble)
        try:
            net = qmc.Sobol(len(generators), scramble=True, rng=child_rng)
        except TypeError:
            net = qmc.Sobol(len(generators), scramble=True, seed=child_rng)
        # Clip strictly inside (0, 1) so an exact 0.0 scramble endpoint never yields ndtri(0) = -inf
        u_pts = np.clip(net.random_base2(power), 1e-15, 1.0 - 1e-15)
        gaussian = ndtri(u_pts)
        total = np.zeros((3, len(states), len(states)))
        for start in range(0, count, batch_size):
            x = gaussian[start:start+batch_size]
            a = (x @ generators.reshape(len(generators), -1)).reshape(-1, 2*n, 2*n)
            fine = _batched_expm(a)
            for j, b in enumerate((fine @ fine, _batched_expm(np.sqrt(2)*a), fine)):
                total[j] += _sum_transfer(b, triples, up, down)
        total *= signs[:, None] * signs / count
        # Conjugation and Hermitian conjugation preserve the field distribution.
        total = (total + total.transpose(0, 2, 1)) / 2
        row = []
        for transfer, nt in zip(total, slices):
            ket = np.linalg.matrix_power(transfer, nt//2) @ trial
            ket /= np.linalg.norm(ket)
            row.append([float(ket @ (h @ ket)), float(ket**2 @ m2)])
        estimates.append(row)
    estimates = np.array(estimates)
    means = estimates.mean(axis=0)
    se = estimates.std(axis=0, ddof=1) / np.sqrt(replicas)
    return dict(n=n, g=g, theta=theta, sobol_power=power, independent_scrambles=replicas,
                seed=seed, fields_per_net=count, exact_continuum=exact(n,g,theta),
                rows=[dict(slices=int(t), dt=theta/t, energy=float(v[0]), energy_se=float(e[0]),
                           m2=float(v[1]), m2_se=float(e[1])) for t, v, e in zip(slices, means, se)],
                se_note="scramble SE reflects finite-net integration variance, not nonlinear powering bias",
                replica_order=["energy","m2"], replicate_estimates=estimates.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=13)
    parser.add_argument("--replicas", type=int, default=8)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = integrate(args.power, args.replicas)
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result["rows"], indent=2))
