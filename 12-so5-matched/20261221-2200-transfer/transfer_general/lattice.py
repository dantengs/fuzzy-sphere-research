"""Finite-step midpoint Gram products for every even singlet and all J_M.

The physical one-slice step removes the centered scalar. No transfer
eigenvalues, spectral fit or Markov field is used. CLI validation is N=5 only.
"""
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import numpy as np
from discrete import Transfer, check_ket, trial, dimension

DT = .04
MID = 100
CUTS = tuple(range(12))
SAVE = tuple(range(10, MID-11, 10)) + tuple(range(MID-11, MID+1))
TOL = 1.e-9


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20), b""):
            h.update(chunk)
    return h.hexdigest()


def identity(n):
    import exact.basis
    here = Path(__file__).resolve().parent
    dependencies = [Path(__file__), here/"discrete.py", here/"libtg.so", Path(exact.basis.__file__)]
    return dict(version="flavor-compact-1", n=n, g=1, dt=DT, total=2*MID,
                dtype=np.dtype(np.complex128).str, channels=list(range(0,n,2)),
                numpy=np.__version__, dependencies=[digest(p) for p in dependencies])


def save_state(folder, spec, step, state):
    """Publish only a complete generation. Keep previous cuts for restart."""
    check_ket(state, dimension(spec["n"],0))
    private = Path(tempfile.mkdtemp(prefix=f"writing-{step}-",dir=folder))
    file = private/"state.npy"
    with file.open("xb") as f:
        np.save(f,state,allow_pickle=False)
        f.flush()
        os.fsync(f.fileno())
    record = dict(spec=spec,step=step,sha256=digest(file))
    with (private/"manifest").open("x") as f:
        json.dump(record,f,sort_keys=True,allow_nan=False)
        f.flush()
        os.fsync(f.fileno())
    # A nonempty previous generation cannot be overwritten by rename.
    private.rename(folder/str(step))


def load_state(folder, spec, step):
    path = folder/str(step)
    meta = json.loads((path/"manifest").read_text())
    file = path/"state.npy"
    if meta["step"]!=step or meta["spec"]!=spec or meta["sha256"]!=digest(file):
        raise RuntimeError("incompatible or damaged projection generation")
    data = np.load(file,allow_pickle=False)
    check_ket(data,dimension(spec["n"],0))
    return data


def advance_physical(kernel, state, count):
    # Scale at each step, as in the frozen small reference. In-place updates
    # avoid allocating a second full Fock vector between adjacent slices.
    factor = np.exp(-DT*2*(2*kernel.n-1))
    for _ in range(count):
        kernel.advance(state)
        state *= factor
    return state


def outer(n, threads, folder, stop=MID):
    spec = identity(n)
    existing = [k for k in SAVE if (folder/str(k)).exists()]
    if existing != list(SAVE[:len(existing)]) or stop not in SAVE:
        raise RuntimeError("incomplete or out-of-order vacuum history")
    start = existing[-1] if existing else 0
    if start >= stop:
        raise RuntimeError("nonmonotone restart")
    state = load_state(folder,spec,start) if existing else trial(n)
    kernel = Transfer(n,0,DT,threads)
    for k in SAVE:
        if start < k <= stop:
            advance_physical(kernel,state,k-start)
            save_state(folder,spec,k,state)
            start = k


def midpoint_gram(x, w):
    # x is a list of ket rows. Only small contiguous slabs are packed twice:
    # the connected matrix is integrated as a Gram product of residuals.
    one = np.array([np.vdot(w,y) for y in x])
    two = np.zeros((len(x),len(x)),complex)
    conn = np.zeros_like(two)
    for i in range(0,len(w),32768):
        sl = slice(i,i+32768)
        u = np.stack([y[sl] for y in x])
        two += u.conj() @ u.T
        u -= one[:,None]*w[sl]
        conn += u.conj() @ u.T
    err = np.max(abs(conn-two+np.outer(one.conj(),one)))
    if not (err <= 1.e-10 and np.linalg.eigvalsh(conn).min() >= -1.e-10):
        raise ArithmeticError("inconsistent Gram factors")
    return dict(one=one,late=one.conj(),two=two,conn=conn,proj_error=err)


def one_cut(n, threads, folder, j):
    if j not in CUTS:
        raise ValueError("unregistered cut")
    spec = identity(n)
    w = load_state(folder,spec,MID)
    norm = np.linalg.norm(w)
    if not (np.isfinite(norm) and norm>0):
        raise ArithmeticError("invalid midpoint norm")
    w /= norm
    v = w
    if j:
        v = load_state(folder,spec,MID-j)
        v /= norm
    balanced = Transfer(n,0,DT,threads)
    columns = []
    for k in range(0,n,2):
        ket = balanced.apply(v,"P",k)
        columns.append(advance_physical(balanced,ket,j))
    del ket
    row = midpoint_gram(columns,w)
    if j==0:
        hv = balanced.apply(w,"density")
        hv -= columns[0]
        e = np.vdot(w,hv)
        if not abs(e.imag) <= TOL:
            raise ArithmeticError("nonreal expectation of Hermitian operator")
        row["energy"] = e.real
        del hv
    del columns
    # Each J component contributes one norm only. Never materialize a
    # three-vector stack or project individual fields onto orbital M.
    current = Transfer(n,1,DT,threads)
    norms = []
    for m in (-1,0,1):
        ket = balanced.apply(v,"Q",m)
        advance_physical(current,ket,j)
        norms.append(np.vdot(ket,ket).real)
        del ket
    row.update(jm=np.asarray(norms),j=np.mean(norms))
    if not all(np.isfinite(a).all() for a in row.values()):
        raise ArithmeticError("nonfinite midpoint output")
    return row


def archive(path, row):
    with path.open("xb") as f:
        np.savez(f,**row)


def collect(folder):
    rows = []
    for j in CUTS:
        with np.load(folder/f"{j}.npz",allow_pickle=False) as a:
            rows.append(dict(a))
    e = rows[0].pop("energy")
    if not all(set(row)==set(rows[0]) for row in rows):
        raise ValueError("inconsistent insertion fields")
    return dict(energy=e,**{name:np.stack([row[name] for row in rows]) for name in rows[0]})


def compare(data, reference):
    # The only old result consumed by this validator is this frozen N5 file.
    checks = {}
    with np.load(reference,allow_pickle=False) as old:
        for key in ("one","late","two","conn","j","jm","energy","proj_error"):
            x,y = np.asarray(data[key]),old[key]
            if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
                raise ArithmeticError("bad comparison input")
            valid = abs(x-y) <= TOL
            checks[key] = [bool(ok.all()) for ok in valid.reshape(1 if key=="energy" else 12,-1)]
    return dict(passed=all(all(row) for row in checks.values()),checks=checks)


def validate(run, task, threads, reference=None):
    n = 5
    vacuum = run/"outer"
    if task in ("half","outer"):
        if task=="outer" and not (vacuum/"50/manifest").is_file():
            raise RuntimeError("mid-run restart required")
        outer(n,threads,vacuum,50 if task=="half" else MID)
    elif task=="compare":
        data = collect(run/"cuts")
        archive(run/"match/curve200.npz",data)
        verdict = compare(data,reference)
        with (run/"match/flags.json").open("x") as f:
            json.dump(verdict,f,allow_nan=False)
        if not verdict["passed"]:
            raise SystemExit(1)
    else:
        j = int(task)
        archive(run/f"cuts/{j}.npz",one_cut(n,threads,vacuum,j))


if __name__ == "__main__":
    validate(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]),sys.argv[4])
