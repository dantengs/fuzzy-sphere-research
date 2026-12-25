"""Finite-projection commutator Gram matrices. No spectrum or energy labels."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.sparse.linalg import expm_multiply
from exact.basis import contact, sector, trial
from transfer.discrete import make_step

DT, H, NUM, TOL = 0.04, 8, 12, 1.e-9
K = NUM + H
INDICES = np.arange(NUM)[:, None] + H*np.arange(2)[None, :]


def require(residual, message):
    if not np.isfinite(residual) or residual > TOL:
        raise ArithmeticError(message)


def error(x, y):
    if x.shape != y.shape:
        raise ValueError("array shape mismatch")
    return float(np.max(np.abs(x-y)))


def group(h, n, idx, size, discrete):
    if not discrete:
        def evolve(batch):
            return np.ascontiguousarray(expm_multiply(-DT*h, batch.T).T)
        return evolve
    step = make_step(n, n, n, DT)
    scale = np.exp(-DT*2*(2*n-1))

    def evolve(batch):
        full = np.zeros((len(batch), size), dtype=np.complex128)
        full[:, idx] = batch
        return step(full)[:, idx] * scale
    return evolve


def system(n, discrete):
    src, idx, size = sector(n, n, n, None if discrete else 0)
    h, ops = contact(n, src, tuple(range(0, n, 2)))
    return trial(n, src), ops, group(h, n, idx, size, discrete)


def vacuum(start, evolve, length):
    mid = length//2
    if length % 2 or mid < K-1:
        raise ValueError("insufficient time extent")
    v = start[None]
    saved = []
    for i in range(mid+1):
        if mid-i < K:
            saved.append(v[0].copy())
        if i != mid:
            v = evolve(v)
    norm = np.linalg.norm(v)
    if norm <= 0 or not np.isfinite(norm):
        raise ArithmeticError("invalid projected vacuum norm")
    return np.stack(saved[::-1])/norm


def insertion(vac, ops, evolve, k):
    x = np.stack([op @ vac[k] for op in ops])
    for _ in range(k):
        x = evolve(x)
    return x


def assemble(vac, vectors):
    # rows are k=0..19, operator k_rel, then Fock coefficient.
    c = vectors[INDICES]
    one = c @ vac[0].conj()
    late = one.conj()
    raw = np.einsum("juia,jvka->juvik", c.conj(), c, optimize=True)
    f0 = raw[:, 0, 0] - late[:, 0, :, None]*one[:, 0, None, :]
    d1 = raw[:, 0, 0] - 0.5*(raw[:, 0, 1]+raw[:, 1, 0])
    diff = c[:, 0] - c[:, 1]
    d2 = diff.conj() @ diff.transpose(0, 2, 1)
    delta = one[:, 0] - one[:, 1]
    residue = delta.conj()[:, :, None] * delta[:, None, :]
    require(error(d2, raw[:, 0, 0]-raw[:, 1, 0]-raw[:, 0, 1]+raw[:, 1, 1]),
            "four-term expansion disagrees with Gram product")
    require(error(raw, raw.conj().transpose(0, 2, 1, 4, 3)), "endpoint reflection")
    require(error(delta, diff @ vac[0].conj()), "one-point difference")
    require(error(raw[:NUM-H, 1, 1], raw[H:, 0, 0]), "repeated pair identity")
    require(max(0., -float(np.linalg.eigvalsh(d2).min())), "indefinite D2")
    require(float(np.max(abs(d2.imag))), "imaginary D2")
    out = dict(one=one, late=late, raw=raw, F0=f0, D1=d1, D2=d2,
               difference_one=delta, difference_late=delta.conj(), residual_vev=residue)
    if not all(np.isfinite(x).all() for x in out.values()):
        raise ArithmeticError("nonfinite commutator output")
    return out


def small_direct(n, length, discrete, transfers):
    # Independent unsplit insertion, using a dense propagator on the entire
    # spin sector, no valley or angular restriction and no midpoint trick.
    from validation import fock
    _, ops, matrices, _ = transfers
    q, u = matrices["discrete" if discrete else "continuous"]
    mat = (u*q) @ u.conj().T
    states = [fock.trial(n)]
    for _ in range(length):
        states.append(mat @ states[-1])
    denom = np.vdot(states[0], states[-1])
    mid = length//2
    def at(cut):
        v = states[cut]
        return np.column_stack([v]+[op@v for op in ops])
    tables = []
    for j in range(NUM):
        rows = []
        for u in (0, 1):
            b = mid+j+H*u
            cols = []
            for v in (0, 1):
                a = mid-j-H*v
                propagating = at(a)
                for _ in range(b-a):
                    propagating = mat @ propagating
                cols.append(at(length-b).conj().T @ propagating / denom)
            rows.append(cols)
        tables.append(rows)
    return np.asarray(tables)


def check_small(dest):
    from validation import singlet_ed
    checks = []
    for n in (2, 3):
        t = singlet_ed._transfers(n, DT)
        for discrete in (False, True):
            v0, ops, evolve = system(n, discrete)
            vac = vacuum(v0, evolve, 40)
            data = assemble(vac, np.stack([insertion(vac, ops, evolve, k) for k in range(K)]))
            full = small_direct(n, 40, discrete, t)
            ref = full[..., 1:, 1:]
            errs = dict(
                norm=error(full[..., 0, 0], np.ones(full.shape[:3])),
                raw=error(data["raw"], ref),
                one=error(np.repeat(data["one"][:, None], 2, axis=1), full[..., 0, 1:]),
                late=error(np.repeat(data["late"][:, :, None], 2, axis=2), full[..., 1:, 0]),
                D1=error(data["D1"], ref[:, 0, 0]-0.5*(ref[:, 0, 1]+ref[:, 1, 0])),
                D2=error(data["D2"], ref[:, 0, 0]-ref[:, 0, 1]-ref[:, 1, 0]+ref[:, 1, 1]))
            checks.append(dict(n=n, discrete=discrete, errors=errs))
            for name, value in errs.items():
                require(value, "dense direct check "+name)
    with (dest/"tiny.json").open("x") as f:
        json.dump(dict(passed=True, checks=checks), f, allow_nan=False)


def save(path, **values):
    with path.open("xb") as f:
        np.savez(f, **values)


def run(root, out, task):
    if task == "tiny":
        return check_small(out)
    if task in ("a", "b", "outer"):
        start, ops, evolve = system(5, task == "outer")
        vac = vacuum(start, evolve, 300 if task == "b" else 200)
        if task == "outer":
            return save(out/"outer.npz", vac=vac)
        vectors = np.stack([insertion(vac, ops, evolve, k) for k in range(K)])
        return save(out/(task+".npz"), **assemble(vac, vectors))
    if task.startswith("k"):
        k = int(task[1:])
        if k not in range(K):
            raise ValueError("incorrect discrete cut")
        _, ops, evolve = system(5, True)
        with np.load(out/"outer.npz", allow_pickle=False) as f:
            x = insertion(f["vac"], ops, evolve, k)
        return save(out/(task+".npz"), x=x)
    if task == "merge":
        rows = []
        for k in range(K):
            with np.load(out/f"k{k}.npz", allow_pickle=False) as f:
                rows.append(f["x"])
        with np.load(out/"outer.npz", allow_pickle=False) as f:
            return save(out/"c.npz", **assemble(f["vac"], np.stack(rows)))
    if task != "stage":
        raise ValueError("unknown exact stage")
    pred = out.parent/"pred"
    pred.mkdir()
    for name, old in zip("abc", ("continuum/curve200", "continuum/curve300", "step/curve200")):
        with np.load(root/("ed01/"+old+".npz"), allow_pickle=False) as f:
            j = f["j"]
        with np.load(out/(name+".npz"), allow_pickle=False) as f:
            c, f0 = f["D2"], f["F0"]
        with np.load(root/"ed01/pred"/(name+".npz"), allow_pickle=False) as f:
            require(error(f0, f["c"]), "sealed baseline check")
        if j.shape != (NUM,) or c.shape != (NUM, 3, 3) or not np.isfinite(j).all():
            raise ValueError("anonymous input shape")
        require(float(np.max(abs(j.imag))), "imaginary current")
        save(pred/(name+".npz"), c=c.real, j=j.real)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
