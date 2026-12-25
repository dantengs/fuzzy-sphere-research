"""Isolated Ising 6 reference job: reference_check.py N ed.npz trial.npz.

The ED output is closed before forming the finite trial-space comparison S.
S uses physical operators and occupation labels only, without ED states,
energies or eigenvector-based trial projections. Both sets of transitions
are unscaled z moments, including each term's physical coupling.

ED contains dims_all rows (ell, X, multiplicity) including empty sectors.
Only the seven trial sectors have stored ED energies. S contains sorted
roots{depth}_{sector} arrays at depths 0 (A) and 1 (B). The legacy energy
keys retain their original six entries for auxiliary diagnostics.
"""
from collections import Counter
from math import comb, sqrt
from pathlib import Path
import resource
import sys
from time import perf_counter, process_time

import numpy as np

snapshot = Path(__file__).resolve().parent
if not (snapshot / "reference.py").is_file():
    raise ImportError("Missing reference snapshot")
sys.path.insert(0, str(snapshot))
from reference import exact, check, require, absolute_residual, SECTORS, SLOTS, LINKS, SAME


def multiplicities(n, m0dim, m1dim):
    # Count states directly by many-body weights in the spin-x basis.
    count = Counter({(0, 0, 1): 1})
    for i in range(n):
        for x in (-1, 1):
            for (particles, twice_m, parity), weight in list(count.items()):
                if particles < n:
                    count[particles+1, twice_m+2*i-n+1, parity*x] += weight
    for m, size in enumerate((m0dim, m1dim)):
        require(count[n, 2*m, 1] + count[n, 2*m, -1] == size, "Fock dimension")
    # At half filling, doubling the highest orbitals gives M_max=floor(n^2/4).
    ranks = {(ell, x): count[n, 2*ell, x] - count[n, 2*ell+2, x]
             for ell in range(n*n//4 + 1) for x in (-1, 1)}
    require(min(ranks.values()) >= 0 and sum(ranks.values()) == m0dim,
            "Incomplete M=0 multiplicities")
    require(sum((2*ell+1)*size for (ell, x), size in ranks.items()) == comb(2*n, n),
            "Incomplete multiplets")
    dims = np.array([ranks[sector] for sector in SECTORS], dtype=np.int64)
    rows = np.array([(ell, x, size) for (ell, x), size in ranks.items()], dtype=np.int64)
    return dims, rows


def timing(data, prefix, start, cpu):
    data[prefix+"_wall"] = perf_counter() - start
    data[prefix+"_cpu"] = process_time() - cpu
    data[prefix+"_rss_kb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def ed_product(n, stream):
    product = {}
    start, cpu = perf_counter(), process_time()
    try:
        model, product = exact(n)
        d, d1 = len(model["keys"]), len(model["keys1"])
        dims, dims_all = multiplicities(n, d, d1)
        product.update(m0dim=d, m1dim=d1, dims=dims, dims_all=dims_all)
        require(np.all(dims >= [2, 1, 1, 1, 1, 1, 1]), "Missing sector")
        for i, dim in enumerate(dims):
            require(product[f"E{i}"].shape == (dim,), "ED root count")
        for i, j in LINKS + tuple((i, i) for i in SAME):
            for name in ("A", "V"):
                t = product[f"{name}{i}{j}"]
                require(t.shape == (dims[i], dims[j]), "ED moment shape")
        require(all(np.isfinite(v).all() for v in product.values()), "Invalid ED data")
    finally:
        timing(product, "ed", start, cpu)
        np.savez(stream, **product)
    return model


def spin_operators(n, model):
    words = model["keys"].astype(np.int64)
    cells = (words[:, None] >> (2*np.arange(n))) & 3
    single = (cells == 1) | (cells == 2)
    down = np.sum((cells & 2) != 0, axis=1)
    spin = (cells == 1).astype(float) - (cells == 2).astype(float)
    s = (n-1)/2
    m = np.arange(n) - s
    moments = (np.ones(len(words)), spin @ m,
               spin @ (3*m*m - s*(s+1)),
               spin @ (5*m**3 - (3*s*(s+1)-1)*m))

    # Here v is the interaction in H, distinct from model["V"] (its moment).
    v = model["H"].copy()
    index = {int(word): row for row, word in enumerate(words)}
    for col, i in zip(*np.nonzero(single)):
        row = index[int(words[col]) ^ (3 << (2*int(i)))]
        v[row, col] += 3.16
    check(v, v.T, "Interaction symmetry")
    require(np.all(np.abs(v[down[:, None] != down]) <= 2e-10), "Spin conservation")
    return single.all(axis=1), down, moments, v


def columns(n, i, model, single, down, moments, v):
    ell, x = SECTORS[i]
    seeds, shallow = [], []

    def scalar(k, parity):
        occupied = single & (down == k)
        require(np.count_nonzero(occupied) == comb(n, k), "Seed support")
        f = occupied.astype(float) / sqrt(comb(n, k))
        if 2*k < n:
            return (f + parity*(model["X"] @ f)) / sqrt(2)
        require(parity == 1, "Invalid central seed")
        return f

    # All three nontrivial spin multipoles reverse exchange parity.
    parity = x if ell == 0 else -x
    for k in range(int(ell != 0), n//2+1):
        if 2*k == n and parity == -1:
            continue
        f = moments[ell]*scalar(k, parity)/n**ell
        if k < 2:
            cap = 0
        elif i < 3:
            cap = 1 + int(n >= 6)
        elif i < 5:
            cap = int(n >= 5) + int(n >= 7)
        else:
            cap = int(n >= 5)
        for p in range(cap+1):
            if p:
                f = (v @ f) / (2*n)
            seeds.append(f)
            shallow.append(p <= max(0, cap-1))

    if i == 2:
        # Dp and Dm act on M=0 kets; their transposes return from M=±1.
        # Qp,Qm are anticommutators {Jz,J±} weighted by the spin difference.
        dp, dm = model["Dp"], model["Dm"]
        for k in range(2, n//2+1):
            f = scalar(k, 1)
            dd = 2*moments[1]**2*f - (dp.T @ (dp @ f) + dm.T @ (dm @ f))/2
            dq = dm.T @ (model["Qm"] @ f) - dp.T @ (model["Qp"] @ f)
            seeds.extend((dd/n**2, dq/n**3))
            shallow.extend((True, True))
    return np.column_stack(seeds), np.flatnonzero(shallow)


def ritz(b, h, g, k):
    scale = np.sqrt(np.diag(g))
    require(np.all(scale > 0), "Empty trial vector")
    metric = g / scale[:, None] / scale[None, :]
    spectrum = np.linalg.eigvalsh(metric)
    require(spectrum[0] > 1e-10*spectrum[-1], "Trial rank")
    u, r = np.linalg.qr(b / scale, mode="reduced")
    reduced = u.T @ (h @ u)
    check(reduced, reduced.T, "Projected Hamiltonian")
    reduced = (reduced + reduced.T)/2
    values, z = np.linalg.eigh(reduced)
    residual = absolute_residual(reduced, z, values)
    c = np.linalg.solve(r, z) / scale[:, None]
    check(b @ c, u @ z, "Ritz vectors")
    error = np.linalg.norm(k @ c - (g @ c)*values, axis=0)
    denominator = (np.linalg.norm(k) + np.abs(values)*np.linalg.norm(g))*np.linalg.norm(c, axis=0)
    require(np.all(error <= 2e-8*denominator), "Generalized eigenproblem")
    require(np.isfinite(values).all(), "Ritz energies")
    return values, residual


def trial_product(n, model, data):
    h, l2, exchange = model["H"], model["L2"], model["X"]
    data.update(keys=model["keys"], keys1=model["keys1"], trial_abs_resid=0.,
                dims_trial=np.zeros((2, len(SECTORS)), dtype=int),
                energy=np.full((2, len(SLOTS)), np.nan))
    dims, _ = multiplicities(n, len(data["keys"]), len(data["keys1"]))
    operators = spin_operators(n, model)
    for i, (ell, x) in enumerate(SECTORS):
        b, shallow = columns(n, i, model, *operators)
        hb = h @ b
        k, g = b.T @ hb, b.T @ b
        data[f"B{i}"], data[f"HB{i}"], data[f"mask{i}"] = b, hb, shallow
        data[f"G{i}"], data[f"K{i}"] = g, (k+k.T)/2
        data["dims_trial"][:, i] = [len(shallow), b.shape[1]]
        check(k, k.T, "Hamiltonian insertion")
        check(g, g.T, "Trial metric")
        for matrix in (b, hb):
            check(l2 @ matrix, ell*(ell+1)*matrix, "Trial angular momentum")
            check(exchange @ matrix, x*matrix, "Trial spin exchange")
        if i in SAME:
            lifted = (model["R"] @ b)/sqrt(ell*(ell+1))
            data[f"B1_{i}"] = lifted
            check(lifted.T @ lifted, g, "M=1 metric")
        for name in ("A", "V"):
            moment = model[name] @ b
            data[f"{name}B{i}"] = moment
            check(exchange @ moment, x*moment, "Vector insertion parity")
            check(b.T @ moment, np.zeros_like(g), "Vanishing equal-ell M=0")
            if i in SAME:
                first = model[name+"1"] @ lifted
                data[f"{name}B1_{i}"] = first
                check(lifted.T @ first, first.T @ lifted, "M=1 insertion")
    for i, j in LINKS:
        for name in ("A", "V"):
            check(data[f"B{i}"].T @ data[f"{name}B{j}"],
                  data[f"{name}B{i}"].T @ data[f"B{j}"], "Transition adjoint")
    require(np.all(data["dims_trial"] <= dims), "Oversized trial space")

    failures = []
    for depth in range(2):
        for i in range(len(SECTORS)):
            width = data[f"B{i}"].shape[1]
            idx = data[f"mask{i}"] if depth == 0 else np.arange(width)
            sub = np.ix_(idx, idx)
            try:
                roots, residual = ritz(data[f"B{i}"][:, idx], h,
                                       data[f"G{i}"][sub], data[f"K{i}"][sub])
                data[f"roots{depth}_{i}"] = roots
                require(roots.shape == (data["dims_trial"][depth, i],)
                        and np.all(np.diff(roots) >= 0), "Missing or unsorted Ritz roots")
                data["trial_abs_resid"] = max(data["trial_abs_resid"], residual)
                for slot, (j, rank) in enumerate(SLOTS):
                    if j == i:
                        data["energy"][depth, slot] = roots[rank]
            except (ArithmeticError, np.linalg.LinAlgError) as error:
                failures.append((depth, i, str(error)))
    if failures:
        raise ArithmeticError(f"Invalid trial solves: {failures}")
    require(all(np.isfinite(v).all() for v in data.values()), "Invalid trial data")
    # Interlacing for a subspace A of B, including equality at equal widths.
    for i in range(len(SECTORS)):
        a, b = data[f"roots0_{i}"], data[f"roots1_{i}"]
        offset = len(b) - len(a)
        require(offset >= 0, "Invalid nested widths")
        require(np.all(b[:len(a)] <= a+2e-8), "Nested Ritz bound")
        require(np.all(a <= b[offset:]+2e-8), "Upper interlacing bound")


def main(n, ed_path, trial_path):
    if n not in range(4, 9):
        raise ValueError("N must be in 4..8")
    if ed_path.resolve() == trial_path.resolve() or ed_path.exists() or trial_path.exists():
        raise FileExistsError("Need two distinct unused outputs")
    with ed_path.open("xb") as stream:
        model = ed_product(n, stream)
    with trial_path.open("xb") as stream:
        data = {}
        start, cpu = perf_counter(), process_time()
        try:
            trial_product(n, model, data)
        finally:
            timing(data, "trial", start, cpu)
            np.savez(stream, **data)


if __name__ == "__main__":
    _, size, ed, trial = sys.argv
    with np.errstate(invalid="raise", divide="raise", over="raise"):
        main(int(size), Path(ed), Path(trial))
