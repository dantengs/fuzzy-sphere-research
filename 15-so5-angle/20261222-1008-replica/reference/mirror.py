"""Sealed N=5 g=1 mirror data. Never load samplers, predictions or external spectra."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy import sparse

INPUT = Path(__file__).resolve().parent / "inputs"
sys.path[:0] = [str(INPUT), str(INPUT / "p03/exact"), str(INPUT / "p03")]
import basis
import continuous
import lattice
from ladder import ladder, require

N, DT = 5, .04
LABELS = np.array(["V0", "V2", "V4", "D0", "D1", "D2", "D3", "D4"])
CUTS = np.arange(12, dtype=np.int64)
FIELDS = ("one", "late", "two", "conn")
OUT = Path("sealed")
errors = {}


def check(name, a, b, tol=1e-9):
    require(np.shape(a) == np.shape(b), name + " shape")
    diff = float(np.max(np.abs(a-b)))
    require(np.isfinite(diff) and diff <= tol, name)
    errors[name] = max(errors.get(name, 0.), diff)


def check_matrix(name, a, tol=1e-9):
    check(name, np.max(np.abs(a.data), initial=0.), 0., tol)


def density(src, k):
    """D_k = sum_{M,f,h} A(f,h)^dag A(f,h), with ordered flavours.

    Reuse the signed pairs of scalar_pairs/v1 and the original sparse bit maps.
    Exchange symmetry lets us combine both orders for distinct flavours.
    """
    out = sparse.csr_matrix((len(src), len(src)))
    pairs = list(combinations(range(4), 2))
    if k % 2:
        pairs += [(f, f) for f in range(4)]
    for mode in ladder(k):
        for f, h in pairs:
            terms = [(w, basis.bit(N, i, f), basis.bit(N, j, h)) for w, i, j in mode]
            a = basis.mapping(N, src, terms, one=False)
            out += (1 if f == h else 2) * (a.T @ a)
    return out


def extend(src, h, singlets):
    ds = [density(src, k) for k in range(N)]
    check_matrix("number operator", sum(ds)-90*sparse.eye(len(src), format="csr"))
    check_matrix("Hamiltonian", ds[0]-singlets[0]-h)
    ops = list(singlets) + ds
    for op in ops:
        check_matrix("Hermitian operators", op-op.T, 1e-10)
    return ops


def stack(rows):
    return {key: np.stack([row[key] for row in rows]) for key in rows[0]}


def publish(name, data, ref=None):
    """Check all cuts and all ordered entries. All numerical evidence stays sealed."""
    a, b, t, c = (data[k] for k in FIELDS)
    discrete = name == "discrete200"
    dtype = np.complex128 if discrete else np.float64
    count = len(a)
    require(count in (1, 12) and all(
        x.shape == ((count, 8) if k in FIELDS[:2] else (count, 8, 8))
        and x.dtype == dtype and np.isfinite(x).all() for k, x in data.items()), "output schema")
    check(name + " endpoints", b, a.conj())
    check(name + " Hermitian", t, t.swapaxes(1, 2).conj(), 1e-10)
    check(name + " connected", c, t-b[:, :, None]*a[:, None, :], 1e-10 if discrete else 2e-10)
    check(name + " early sum", a[:, 3:].sum(1), np.full(count, 90.))
    check(name + " late sum", b[:, 3:].sum(1), np.full(count, 90.))
    check(name + " row sum", t[:, :, 3:].sum(2), 90*b)
    check(name + " column sum", t[:, 3:, :].sum(1), 90*a)
    for key in ("conn", "first"):
        if key in data:
            x = data[key]
            check(name + key + " symmetry", x, x.swapaxes(1, 2).conj(), 1e-10)
            check(name + key + " number", x[:, 3:, :].sum(1), np.zeros_like(a))
            require(np.linalg.eigvalsh(x).min() >= -1e-10, "indefinite " + key)
    if not discrete:
        require(np.linalg.eigvalsh(c-data["first"]).min() >= -1e-10, "first projection residual")
    if name == "ground":
        check("ground H", c[:, 3], c[:, 0])
        require(np.linalg.eigvalsh(c[:-1]-c[1:]).min() >= -1e-10, "ground semigroup")
    # Seal arrays before opening the previous three-channel check curves.
    path = OUT / (name + ".npz")
    with path.open("xb") as f:
        np.savez(f, labels=LABELS, offset=CUTS[:count], tau=2*DT*CUTS[:count], **data)
    with np.load(path, allow_pickle=False) as saved:
        require(all(np.array_equal(saved[k], data[k]) for k in data), "serialization")
    if ref:
        with np.load(INPUT / "ed01" / ref, allow_pickle=False) as old:
            for k in FIELDS:
                v = data[k][:, :3] if k in FIELDS[:2] else data[k][:, :3, :3]
                check(name + " old " + k, v, old[k][:count])
            check(name + " midpoint energy", a[0, 3]-a[0, 0], old["energy"])


def continuum():
    src, e, u, vs, sym, _ = continuous.solve(N, 0)
    h, _ = basis.contact(N, src, (0,))
    ops = extend(src, h, vs)
    psi = u[:, 0]
    parity = np.sign(psi @ (sym[2] @ psi))
    a, b, _ = continuous.target(e, u, sym, parity, 0, 0, True)
    # A degenerate energy shell can contain unrelated symmetry sectors.
    # Use the right null space of exactly the constraints used by target().
    w = u[:, a:b]
    err = np.vstack([op @ w-label*w for op, label in zip(sym, (0, 0, parity))])
    _, sv, vh = np.linalg.svd(err, full_matrices=False)
    require(not np.any((sv > 1e-7) & (sv < 1e-5)), "uncertain target")
    project = vh[sv <= 1e-7]
    require(len(project) > 0, "empty target")
    check("singlet basis", project @ project.T, np.eye(len(project)))
    delta = e-e[0]
    ov = u.T @ basis.trial(N, src)
    require(abs(ov[0]) >= 1e-9, "trial overlap")

    def inserted(side):
        return u.T @ np.column_stack([op @ side for op in ops])

    vacuum = inserted(psi)
    require(np.linalg.norm(project @ vacuum[a:b, :3]) >= 1e-8, "dark singlet")
    require(np.linalg.norm(vacuum[1:a, :3]) <= 1e-8, "singlet leakage")
    for length in (200, 300, None):
        mid = np.zeros_like(ov)
        mid[0] = 1.
        if length:
            mid = ov*np.exp(-DT*(length//2)*delta)
            norm = np.linalg.norm(mid)
            mid /= norm
        rows = []
        for j in CUTS:
            leg = vacuum
            if length:
                side = u @ (ov*np.exp(-DT*(length//2-j)*delta))
                leg = inserted(side)/norm
            m = leg*np.exp(-DT*j*delta)[:, None]
            one, late = mid @ m, m.T @ mid
            residual = m-mid[:, None]*one
            first = project @ residual[a:b]
            rows.append(dict(one=one, late=late, two=m.T @ m,
                             conn=residual.T @ residual, first=first.T @ first))
        data = stack(rows)
        if length:
            publish(f"continuous{length}", data, f"continuum/curve{length}.npz")
        else:
            check("ground first exponential", data["first"],
                  np.exp(-2*DT*CUTS*delta[a])[:, None, None]*data["first"][0])
            publish("ground", data)


def cut(j):
    # Forked workers share read-only operators and outer states. The original
    # one_cut retains its physical scalar, valley mapping and Gram convention.
    full = lattice.one_cut(N, DT, j, states[0], states[j], system)
    return {key: full[key] for key in FIELDS}


def discrete(preflight):
    global system, states
    src, i, z, ii, zz, h, vs, qs = lattice.system(N)
    system = (src, i, z, ii, zz, h, extend(src, h, vs), qs)
    with np.load(INPUT / "ed01/step/outer.npz", allow_pickle=False) as archive:
        states = archive["states"]
        require(states.shape == (12, len(src)) and states.dtype == np.complex128
                and np.isfinite(states).all(), "old outer states")
        check("old norm", np.linalg.norm(states[0]), 1.)
        check("old energy", np.vdot(states[0], h @ states[0]), archive["energy"])
    if preflight:
        # One untouched outer leg must return to the stored midpoint.
        v = np.zeros((1, z), complex)
        v[0, i] = states[1]
        step = lattice.make_step(N, N, N, DT)
        check("one step", step(v)[0, i]*np.exp(-DT*2*(2*N-1)), states[0])
        rows = [cut(0)]
    else:
        with ProcessPoolExecutor(max_workers=12, mp_context=mp.get_context("fork")) as pool:
            rows = list(pool.map(cut, range(12)))
    publish("discrete200", stack(rows), "step/curve200.npz")


def main(mode):
    require(mode in ("preflight", "compute") and os.environ["SLURMD_NODENAME"].startswith("epyc9755-"),
            "unapproved stage or hardware")
    require(len(os.sched_getaffinity(0)) >= (1 if mode == "preflight" else 12), "CPU binding")
    plan = json.loads((INPUT / "p03/plan.json").read_text())
    ed, mc = plan["ed"], plan["mc"]
    require((mc["n"], mc["g"], mc["dt"], mc["slices"]) == (N, 1, DT, 200)
            and ed["dt"] == DT and ed["continuous_L"] == [200, 300] and ed["discrete_L"] == 200
            and ed["half_offsets"] == CUTS.tolist() and ed["full_spectrum_M"] == 0
            and mc["pairs"] == [[100-j, 100+j] for j in range(12)], "plan")
    if mode == "compute":
        continuum()
    discrete(mode == "preflight")
    with (OUT / "checks.json").open("x") as f:
        json.dump(dict(mode=mode, passed=True, errors=errors), f, allow_nan=False, indent=2)
    with Path("status.json").open("x") as f:
        json.dump(dict(mode=mode, passed=True, job=os.environ["SLURM_JOB_ID"],
                       node=os.environ["SLURMD_NODENAME"], python=sys.version,
                       numpy=np.__version__, scipy=scipy.__version__), f, allow_nan=False)


if __name__ == "__main__":
    main(sys.argv[1])
