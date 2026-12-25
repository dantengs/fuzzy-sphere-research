"""Cluster component test. PYTHONPATH=.:../v0.3.0:../v0.3.0/tests."""
from functools import partial
import json
import sys

import numpy as np

from spin_dmrg.truncate import select, select_pair


def test_expansion():
    q, p = (4, 0, 0, -8), (5, 1, 0, -9)
    a = np.zeros((2, 6, 4))
    a[0, 0, 0], a[1, 1, 1] = 1., 1.
    b = np.zeros_like(a)
    b[0, 3, 2], b[1, 3, 2] = 3., -4.
    c = np.ones((2, 1, 1))
    for arr in (a, b, c):
        arr.flags.writeable = False
    left, right, info = select_pair({q:a}, 4, residual={q:b, p:c}, extra=2)
    for f, key in ((left, "left"), (right, "right")):
        assert f.keys() == {q,p}
        assert info[key]["used"] == 4 and info[key]["added"] == 2
        np.testing.assert_allclose(info[key]["capture"], [1.,1.], atol=1.e-14)
        np.testing.assert_allclose(info[key]["loss"], 0., atol=1.e-28)
    np.testing.assert_allclose(info["parts"], [[10,0,0,0], [17,0,0,0]], atol=1.e-26)
    # Candidate coincides with a previously discarded tail. Refill the
    # spare slot with the next independent state direction.
    x = a.copy()
    x[1,3,2], x[1,5,3] = .3, .2
    f, info = select({q:x}, 4, residual={q:b}, extra=2)
    assert info["used"] == 4 and info["added"] == 1
    np.testing.assert_allclose(f[q].T @ f[q], np.eye(4), atol=1.e-13)
    np.testing.assert_allclose(info["loss"], 0., atol=1.e-26)
    # Expanding at fixed dimension can intentionally exchange a weak direction.
    y = x.copy()
    y[1,3,2], y[1,4,2] = 0., .3
    _, info = select({q:y}, 3, residual={q:b}, extra=1)
    np.testing.assert_allclose(info["loss"], [0., .13], atol=1.e-14)
    _, info = select({q:x}, 4, residual={q:a}, extra=2)
    assert info["added"] == 0 and info["used"] == 4
    for invalid in (a.astype(complex), np.zeros((3, 2, 2)), a*np.nan):
        with np.testing.assert_raises(ValueError):
            select({q:invalid}, 2)


def physical(n):
    """Singlet H action and projection loss measured in independent Fock space."""
    from fsdmrg import ed, spin5
    from multiplet_bounds import dimension, C2
    from native_basis import full, _select
    from native_oracle import check, _expand
    from residual_spaces import parts

    rng = np.random.default_rng(1240702+n)
    left, right = full(n)
    l, r = ({q: h[q[1:3]] for q,h in side.items()} for side in (left,right))
    x = {q:rng.normal(size=(2,l[q][1].shape[1],r[q][1].shape[1])) for q in sorted(l)}
    norm = np.sqrt(sum((m*m).sum(axis=(1,2)) for m in x.values()))
    for a in x.values():
        a /= norm[:,None,None]
    hx = {q:np.zeros_like(a) for q,a in x.items()}
    for dst, src, L, R in spin5.reduced_paths(n, .957361, "G", l, r, partial(dimension, roots=C2)):
        for i in range(len(L if L is not None else R)):
            z = x[src] if L is None else L[i] @ x[src]
            hx[dst] += z if R is None else z @ R[i].T
    h_err = check(n, .957361, left, right, x, hx)["max_relative"]
    energy = sum((x[q]*hx[q]).sum(axis=(1,2)) for q in x)
    res = {q:hx[q]-energy[:,None,None]*a for q,a in x.items()}
    cap = sum(min(a.shape[1:]) for a in x.values())//2
    for rev in (False,True):
        ref, discarded, _, _ = _select(x, cap, rev, None)
        u, row = select(x, cap, right=rev)
        assert u.keys() == ref.keys()
        for q,v in u.items():
            np.testing.assert_allclose(v@v.T, ref[q]@ref[q].T, atol=1.e-12)
        np.testing.assert_allclose(row["loss"], discarded, atol=1.e-12)
    u, v, row = select_pair(x, cap, residual=res, extra=cap//3)
    for f in (u,v):
        assert sum(t.shape[1] for t in f.values()) == cap
        for t in f.values():
            np.testing.assert_allclose(t.T@t, np.eye(t.shape[1]), atol=1.e-12)
    p = {q:u[q]@(u[q].T@a@v[q])@v[q].T if q in u and q in v else np.zeros_like(a)
         for q,a in x.items()}
    states = ed.sector_states(n,(2*n,0,0,0))
    w, _ = _expand(n, states, left, right, x, p)
    error = float(abs(((w[:,:2]-w[:,2:])**2).sum(axis=0)-row["loss"]).max())
    assert error < 1.e-12
    ref = sum(parts(z,u.get(q,np.empty((z.shape[1],0))),v.get(q,np.empty((z.shape[2],0))))
              for q,z in res.items())
    np.testing.assert_allclose(row["parts"], ref, atol=1.e-12)
    np.testing.assert_allclose(ref.sum(axis=1),sum((z*z).sum(axis=(1,2)) for z in res.values()),
                               atol=1.e-12)
    print(json.dumps(dict(N=n, cap=cap, H_relative=h_err, fock_loss_error=error, **row)))


if __name__ == "__main__":
    test_expansion()
    physical(int(sys.argv[1]) if len(sys.argv)>1 else 4)
