"""Cluster tests with v0.3.0/tests on PYTHONPATH and native_gemm built."""
from functools import partial
import json
import sys
import numpy as np

from spin_dmrg.davidson import solve


def test_pair():
    rng = np.random.default_rng(1706)
    for n in (2, 22, 137):
        h = rng.normal(size=(n,n))
        h = (h+h.T)/np.sqrt(n)
        values, v = np.linalg.eigh(h)
        a = np.stack([v[:,-1], v[:,-1]])
        a.flags.writeable = False
        for guess in (None, a, v[:,-2:].T, v[:,:2].T):
            calls = []

            def mv(x):
                calls.append(1)
                return h@x

            e, x, row = solve(mv, h.diagonal(), guess)
            assert row["napply"] == len(calls)
            np.testing.assert_allclose(e, values[:2], atol=1.e-10, rtol=0.)
            np.testing.assert_allclose(x @ x.T, np.eye(2), atol=1.e-11)
            assert max(np.linalg.norm(x@h-e[:,None]*x,axis=1)) < 1.e-9
    # Invisible directions in an invariant diagonal problem.
    d = np.arange(84, dtype=float)
    e, _, row = solve(lambda x:d*x, d, np.eye(2, len(d), k=40))
    np.testing.assert_allclose(e, d[:2], rtol=0., atol=1.e-10)
    with np.testing.assert_raises(ValueError):
        solve(lambda x:np.roll(x,1), np.ones(4), None)
    print("synthetic pair checks passed")


def physical(n):
    """Actual projected physical H, no penalty. Independent ARPACK and Fock checks."""
    from scipy.sparse.linalg import LinearOperator, eigsh
    from fsdmrg import spin5
    from multiplet_bounds import dimension, C2
    from native_basis import full
    from native_gemm import Plan
    from native_oracle import check
    left,right = full(n)
    l,r = ({q: h[q[1:3]] for q,h in side.items()} for side in (left,right))
    sizes = {q:(l[q][1].shape[1],r[q][1].shape[1]) for q in sorted(l)}
    diag = {q:np.zeros(shape) for q,shape in sizes.items()}

    def paths():
        dim = partial(dimension, roots=C2)
        for q,p,L,R in spin5.reduced_paths(n, .957361, "G", l, r, dim):
            if q == p:
                a = 1. if L is None else np.diagonal(L,axis1=1,axis2=2)[:,:,None]
                b = 1. if R is None else np.diagonal(R,axis1=1,axis2=2)[:,None,:]
                diag[q] += np.sum(a*b,axis=0)
            yield q,p,L,R

    plan = Plan(sizes,paths(),1)
    # Exercise a tighter solve than the production 1e-9 absolute criterion.
    e, x, row = solve(plan.apply, plan.pack(diag), None, tol=1.e-11)
    h = LinearOperator((plan.size, plan.size), matvec=plan.apply, dtype=float)
    ref = eigsh(h, 2, which="SA", tol=1.e-13, v0=np.random.default_rng(9081).normal(size=plan.size))[0]
    np.testing.assert_allclose(e, ref, atol=1.e-10, rtol=0.)
    v0,v1 = map(plan.unpack,x)
    xx = {q:np.stack((v0[q],v1[q])) for q in sizes}
    h0,h1 = (plan.unpack(plan.apply(v)) for v in x)
    hx = {q:np.stack((h0[q],h1[q])) for q in sizes}
    action = check(n, .957361, left, right, xx, hx)
    yy = {q:t*e[:,None,None] for q,t in xx.items()}
    info = check(n, .957361, left, right, xx, yy)
    assert max(info["absolute"]) < 1.e-11
    print(json.dumps(dict(N=n, size=plan.size, max_energy_error=float(abs(e-ref).max()),
                          H_relative=action["max_relative"], fock_residual=info["absolute"], **row)))


if __name__ == "__main__":
    test_pair()
    physical(int(sys.argv[1]) if len(sys.argv)>1 else 4)
