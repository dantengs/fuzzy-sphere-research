"""Sealed reference only. Usage in the isolated Linux snapshot:
python exact.py N ed.npz trial.npz

The ED product is written first. No ED eigenvector enters either trial
space. The upper-bound check belongs to the post-lock audit.

The filled up shell is a scalar. Repeated global spin lowering commutes
with orbital rotations and gives equal amplitudes on the singly occupied
words at fixed down count k, with squared norm binom(n,k) after removing
the k! ordering factor. Exchange maps this normalized state to n-k. The
diagonal quadrupole 3m^2-s(s+1) is the M=0 component of a rank-two
orbital tensor. Its spin difference reverses exchange parity. Thus Q
acting on an odd scalar gives an even tensor. V preserves both labels
and the down count, so no numerical angular projection is needed.

At k=1 the down particle and up hole couple once to each allowed L.
At k=2 each pair supports J=n-2,n-4,... once, and equal J on the two
sides gives floor(n/2) scalars before parity selection. These dimension
counts motivate limited powers but do not guarantee independence. No
small Gram eigenvalue is discarded.
"""
from collections import Counter
from math import comb, sqrt
from pathlib import Path
import resource
import sys
from time import perf_counter, process_time

snapshot = Path(__file__).resolve().parent
if not (snapshot / "reference.py").is_file():
    raise ImportError("Missing reference snapshot")
sys.path.insert(0, str(snapshot))
import reference
import numpy as np

TOL = 2e-8
SECTORS = ((0, 1), (0, -1), (2, 1))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def check(a, b, message):
    require(a.shape == b.shape and np.all(np.abs(a - b) <= TOL), message)


def multiplicities(n, m0dim):
    # Include or omit each spin-x mode (m,x). Occupying it adds 2m
    # to the orbital weight and multiplies the exchange parity by x.
    count = Counter({(0, 0, 1): 1})
    for i in range(n):
        for x in (-1, 1):
            for (particles, twice_m, parity), weight in list(count.items()):
                if particles < n:
                    count[particles + 1, twice_m + 2*i - n + 1, parity*x] += weight
    require(count[n, 0, 1] + count[n, 0, -1] == m0dim, "M=0 dimension")
    return np.array([count[n, 2*l, x] - count[n, 2*l+2, x] for l, x in SECTORS])


def ed_product(n, stream):
    product = {}
    try:
        start, cpu = perf_counter(), process_time()
        try:
            model = reference.exact(n)
        finally:
            product.update(ed_wall=perf_counter() - start, ed_cpu=process_time() - cpu,
                           ed_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        d = len(model["keys"])
        product.update(energy=model["energy"], m0dim=d, dims=multiplicities(n, d))
        require(np.all(product["dims"] >= [2, 1, 1]), "Missing ED sector")
        require(np.isfinite(product["energy"]).all(), "ED energies")
    finally:
        np.savez(stream, **product)
    del model["energy"]
    return model, product["dims"]


def spin_operators(n, keys, h):
    # Cells 0,1,2,3 denote empty, up, down, double. Swapping the two
    # adjacent modes in a singly occupied cell has matrix element +1.
    words = keys.astype(np.int64)
    cells = (words[:, None] >> (2 * np.arange(n))) & 3
    single = (cells == 1) | (cells == 2)
    down = np.sum((cells & 2) != 0, axis=1)
    s = (n - 1) / 2
    spin = (cells == 1).astype(float) - (cells == 2).astype(float)
    q = spin @ (3 * (np.arange(n) - s)**2 - s * (s + 1))

    # Remove the transverse field from the independently constructed H.
    v = h.copy()
    index = {int(word): row for row, word in enumerate(words)}
    for col, i in zip(*np.nonzero(single)):
        row = index[int(words[col]) ^ (3 << (2 * int(i)))]
        v[row, col] += 3.16
    check(v, v.T, "Interaction symmetry")
    require(np.all(np.abs(v[down[:, None] != down]) <= TOL), "Spin conservation")
    return single.all(axis=1), down, q, v


def columns(n, ell, x, exchange, single, down, q, v):
    # Q is exchange-odd, so Q S_k^- is exchange-even. With 2k=n
    # there is only one all-single seed and it is already even.
    odd_seed = x == -1 or ell == 2
    seeds, shallow = [], []
    stop = (n + 1) // 2 if odd_seed else n // 2 + 1
    for k in range(int(ell == 2), stop):
        occupied = single & (down == k)
        require(np.count_nonzero(occupied) == comb(n, k), "Seed support")
        f = occupied.astype(float) / sqrt(comb(n, k))
        if 2*k < n:
            f = (f + (-1 if odd_seed else 1) * (exchange @ f)) / sqrt(2)
        if ell == 2:
            f = q * f / n**2
        pmax = (2 if n >= 6 else 1) if k >= 2 else 0
        for p in range(pmax + 1):
            if p:
                f = (v @ f) / (2*n)
            seeds.append(f)
            shallow.append(p <= int(n >= 6))
    return np.column_stack(seeds), np.flatnonzero(shallow)


def ritz(b, h, g, k):
    scale = np.sqrt(np.diag(g))
    require(np.all(scale > 0), "Empty trial vector")
    metric = g / scale[:, None] / scale[None, :]
    spectrum = np.linalg.eigvalsh(metric)
    require(spectrum[0] > 1e-10 * spectrum[-1], "Trial rank")

    # B diag(1/scale)=U R. Solve on the orthonormal U and recover the
    # generalized eigenvectors in the original (k,p) coordinates.
    u, r = np.linalg.qr(b / scale, mode="reduced")
    reduced = u.T @ (h @ u)
    check(reduced, reduced.T, "Projected Hamiltonian")
    values, z = np.linalg.eigh((reduced + reduced.T) / 2)
    c = np.linalg.solve(r, z) / scale[:, None]
    check(b @ c, u @ z, "Ritz vectors")
    check(k @ c, (g @ c) * values, "Generalized eigenproblem")
    require(np.isfinite(values).all(), "Ritz energies")
    return values


def trial_product(n, model, dims, data):
    h, l2, exchange = model["H"], model["L2"], model["X"]
    data["keys"] = model["keys"]
    operators = spin_operators(n, data["keys"], h)
    data["dims_trial"] = np.zeros((2, 3), dtype=int)
    data["energy"] = np.full((2, 4), np.nan)
    selections = []
    for i, (ell, x) in enumerate(SECTORS):
        b, shallow = columns(n, ell, x, exchange, *operators)
        hb = h @ b
        k = b.T @ hb
        data[f"B{i}"], data[f"HB{i}"] = b, hb
        data[f"G{i}"], data[f"K{i}"] = b.T @ b, (k + k.T) / 2
        selections.append((shallow, np.arange(b.shape[1])))
        data["dims_trial"][:, i] = [len(shallow), b.shape[1]]
        check(k, k.T, "Hamiltonian insertion")
        check(data[f"G{i}"], data[f"G{i}"].T, "Trial metric")
        for matrix in (b, hb):
            require(np.isfinite(matrix).all(), "Nonfinite reference vector")
            check(l2 @ matrix, ell * (ell+1) * matrix, "Angular momentum")
            check(exchange @ matrix, x * matrix, "Spin exchange")

    require(np.all(data["dims_trial"] <= dims), "Oversized trial space")
    energy = data["energy"]
    failures = []
    for depth in range(2):
        for i, slots in enumerate(([0, 2], [1], [3])):
            idx = selections[i][depth]
            sub = np.ix_(idx, idx)
            try:
                roots = ritz(data[f"B{i}"][:, idx], h, data[f"G{i}"][sub], data[f"K{i}"][sub])
                energy[depth, slots] = roots[:len(slots)]
            except (ArithmeticError, np.linalg.LinAlgError) as error:
                failures.append((depth, i, str(error)))
    if failures:
        raise ArithmeticError(f"Invalid trial solves: {failures}")
    require(np.isfinite(energy).all(), "Incomplete trial energies")
    require(np.all(energy[1] <= energy[0] + TOL), "Variational monotonicity")



def main(n, ed_path, trial_path):
    if n not in range(4, 9):
        raise ValueError("N must be in 4..8")
    if ed_path.resolve() == trial_path.resolve() or ed_path.exists() or trial_path.exists():
        raise FileExistsError("Need two distinct unused outputs")
    with ed_path.open("xb") as stream:
        model, dims = ed_product(n, stream)
    with trial_path.open("xb") as stream:
        data = {}
        try:
            trial_product(n, model, dims, data)
        finally:
            np.savez(stream, **data)


if __name__ == "__main__":
    _, size, ed, trial = sys.argv
    main(int(size), Path(ed), Path(trial))
