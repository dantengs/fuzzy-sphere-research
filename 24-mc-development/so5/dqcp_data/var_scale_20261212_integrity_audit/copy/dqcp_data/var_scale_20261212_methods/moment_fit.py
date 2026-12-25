"""Fit three spectral moments with positive atoms. Re-run with python -B moment_fit.py."""
import hashlib
import json
import os
import platform
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import scipy
from scipy.optimize import least_squares, nnls

HERE = Path(__file__).resolve().parent
G, H = 32, .04


def load(x, w, ids):
    assert x.shape[:2] == w.shape == (len(ids), 3)
    assert len(set(ids)) == len(ids) and np.all(np.diff(ids) > 0)
    mat = x.sum(1).real
    obs = np.stack([mat[:, :, 0, 0], (mat[:, :, 0, 1] + mat[:, :, 1, 0])/2,
                    mat[:, :, 1, 1]], axis=2)
    w = w.sum(1)
    assert np.isfinite(obs).all() and np.all(w > 0)
    train = ids % 3 == 0
    u, v = obs[train], w[train, None, None]
    ref = u.sum(0)/v.sum()
    infl = (u-v*ref)/v.mean()
    x, w = obs[~train], w[~train, None, None]
    mu = x.sum(0)/w.sum()
    jx = x.reshape(G, -1, *x.shape[1:]).sum(1)
    jw = w.reshape(G, -1, 1, 1).sum(1)
    jk = (x.sum(0)-jx)/(w.sum()-jw)
    return ref, infl, mu, jk, (x-w*mu)/w.mean()


def se(jk):
    return np.std(jk, axis=0)*np.sqrt(G-1)


def quadrature(y, jk):
    # For any nonnegative spectral measure with nonnegative gaps:
    # midpoint(M_{p+1}) <= Delta M_p <= Simpson(M_{p+1}).
    a = np.concatenate((y[None], jk), axis=0)
    a = a[:, :2*((len(y)-1)//2)+1]
    d = a[:, 0, :2] - a[:, -1, :2]
    m = 2*H*a[:, 1::2, 1:].sum(1)
    s = (2*m + H*(a[:, 0, 1:] + a[:, -1, 1:] + 2*a[:, 2:-1:2, 1:].sum(1)))/3
    excess = np.stack([m-d, d-s], axis=1)
    err = se(excess[1:])
    return dict(nsteps=len(a[0])-1, excess=excess[0], se=err, z=excess[0]/err)


def columns(t, e):
    z = np.exp(-t[:, None]*e)
    b = np.stack((z, z*e, z*e**2), axis=1)
    db = np.stack((0*z, z, 2*e*z), axis=1) - t[:, None, None]*b
    return b.reshape(-1, len(e)), db.reshape(-1, len(e))


def fit(ref, infl, mu, jk, noise, k, cap, floor):
    n, t = len(noise), H*np.arange(len(mu))
    cov = np.cov(infl.reshape(len(infl), -1).T)/n
    W = np.linalg.inv(np.linalg.cholesky(.9*cov + .1*np.diag(cov.diagonal())))
    # Coordinates are first-time amplitudes and independent energies, sorted after fitting.
    def solve(y, p):
        def fun(q):
            b, _ = columns(t, q[k:])
            return W@(b@q[:k]-y.ravel())

        def jac(q):
            b, db = columns(t, q[k:])
            return W@np.hstack((b, db*q[:k]))

        return least_squares(fun, p, jac=jac, bounds=([0.]*k+[floor]*k, [np.inf]*k+[cap]*k),
                             x_scale="jac", ftol=1e-11, xtol=1e-11, max_nfev=500)

    scale = ref[0, 1]/ref[0, 0]
    factors = ([.2, 1], [.8, 1.4], [.96, 2], [.85, 5], [.9, 12]) if k == 2 else (
        [.1, .95, 1.5], [.5, .97, 2.5], [.8, 1.2, 2.5], [.85, 2, 6],
        [.9, 3, 10], [.88, 4, 20], [.93, 2, 20])
    seeds = []
    for fac in factors:
        e = np.clip(scale*np.array(fac), floor, cap*.98)
        a = nnls(W@columns(t, e)[0], W@ref.ravel())[0]
        seeds.append(np.r_[np.maximum(a, .001*ref[0, 0]), e])
    fits = [solve(mu, p) for p in seeds]
    best = min(fits, key=lambda r: r.cost)
    assert best.success

    def sort(result):
        p = result.x.reshape(2, k)
        return p[:, np.argsort(p[1])]

    def limits(a, e):
        return np.stack((a < 1.e-5*a.sum(), e < floor+1.e-4, e > cap-1.e-4))

    a, e = sort(best)
    starts = [best.x] + ([seeds[0], seeds[3]] if k == 3 else [])
    sub = [min((solve(z, p) for p in starts), key=lambda r:r.cost) for z in jk]
    samples = np.stack([sort(r) for r in sub])
    da, de = se(samples)
    q = 2*best.cost
    dof = mu.size-2*k
    # Compare with Gaussian validation noise in the fixed training metric.
    # The unprojected value bounds the optimal residual if true parameters are feasible.
    eps = noise.reshape(n, -1)@W.T/np.sqrt(n*(n-1))
    u, sv, _ = np.linalg.svd(best.jac, full_matrices=False)
    u = u[:, sv>sv[0]*1.e-10]
    def calibration(x):
        l = np.linalg.svd(x, compute_uv=False)**2
        draws = np.random.default_rng(2079).standard_normal((8192, len(l)))**2@l
        return dict(mean=l.sum(), p95=np.quantile(draws, .95), tail=(1+sum(draws>=q))/8193)

    raw_res = (columns(t, e)[0]@a-mu.ravel())/np.sqrt(cov.diagonal())
    return dict(k=k, cap=cap, floor=floor, E=e, A_first=a, E_se=de, A_se=da, fraction=a/a.sum(),
                q=q, dof=dof, q_dof=q/dof, gaussian_unprojected=calibration(eps),
                gaussian_linear=calibration(eps-(eps@u)@u.T),
                max_abs_pull=np.max(abs(raw_res.reshape(-1, 3)), axis=0),
                solver_status=best.status, nfev=best.nfev, optimality=best.optimality,
                all_costs=[2*r.cost for r in fits], singular_values=sv,
                limits=limits(a, e), jk_limits=np.sum([limits(*r) for r in samples], axis=0),
                jk_E=samples[:, 1], jk_A_first=samples[:, 0], jk_failed=sum(not r.success for r in sub))


def main():
    t = H*np.arange(20)
    e = np.array([1.1, 3.2, 8.])
    a = np.array([10., 1., .05])
    exact = np.array([[sum(a*e**p*np.exp(-e*s)) for p in range(3)] for s in t])
    b, db = columns(t, e)
    np.testing.assert_allclose(b@a, exact.ravel(), atol=1.e-13)
    np.testing.assert_allclose(db, (columns(t, e+1.e-5)[0]-columns(t, e-1.e-5)[0])/2.e-5,
                               atol=2.e-9, rtol=2.e-8)
    doc = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
               dt=H, groups=G, shrinkage=.1, inputs={}, results=[])
    for n in (8, 12):
        path = HERE.parent/'var_scale_20261212'/f'new{n}.npz'
        with np.load(path) as f:
            ids, w = f['id'], f['weight']
            doc['inputs'][path.name] = dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                train=sum(ids%3==0), validation=sum(ids%3!=0))
            for key in ('phi_perp', 'dJ'):
                r, c, y, j, z = load(f[key], w, ids)
                for start in (1, 3):
                    result = dict(N=n, key=key, tmin=start*H, tmax=(len(y)-1)*H,
                                  bounds=quadrature(y[start:], j[:, start:]), fits=[])
                    for k in (2, 3):
                        for floor, cap in ((0., 25.), (0., 50.), (.5, 25.)):
                            fitres = fit(r[start:], c[:, start:], y[start:], j[:, start:], z[:, start:], k, cap, floor)
                            result['fits'].append(fitres)
                            print(n, key, start, k, cap, fitres['E'].round(5), fitres['E_se'].round(5),
                                  round(fitres['q_dof'], 3), fitres['jk_failed'], flush=True)
                    doc['results'].append(result)
    HERE.joinpath('moment_fit.json').write_text(json.dumps(doc, default=lambda x:x.tolist(),
                                                          allow_nan=False, indent=2), encoding='utf-8')


if __name__ == '__main__':
    main()
