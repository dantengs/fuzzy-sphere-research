"""Real 2 by 2 spectral matrix fits. Run python -B matrix_fit.py."""
import hashlib
import json
import os
import sys
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import scipy
from scipy.linalg import solve_triangular, eigh
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
G = 32
DT = .04
SHRINK = .1
EMAX = 2 / DT
CHANNELS = ("phi_perp", "dJ", "tensor_T", "dT")


def pack(c):
    return np.stack((c[..., 0, 0], (c[..., 1, 0]+c[..., 0, 1])/2,
                     c[..., 1, 1]), axis=-1).real


def moments(num, w):
    y = num.sum(axis=0) / w.sum()
    u = (num - w[:, None] * y) / w.mean()
    return y, (u.T @ u) / (len(w) - 1)


def design(p, t, derivative=False):
    # rows of p are E, v_0, v_1. Amplitudes defined at t_min.
    e, a, b = p.reshape(-1, 3).T
    ex = np.exp(-np.outer(t, e))
    m = np.column_stack((a*a, a*b, b*b))
    if not derivative:
        return (ex @ m).ravel()
    j = np.empty((len(t), 3, len(e), 3))
    j[..., 0] = (-t[:, None]*ex)[:, None, :] * m.T[None, :, :]
    j[..., 1] = ex[:, None, :] * np.array([2*a,b,0*b])[None,:,:]
    j[..., 2] = ex[:, None, :] * np.array([0*a,a,2*b])[None,:,:]
    return j.reshape(3*len(t), -1)


def fit(y, t, wht, starts):
    def residual(p):
        return wht @ (design(p, t)-y)
    def jac(p):
        return wht @ design(p, t, True)
    lo = np.full(len(starts[0]), -np.inf)
    lo[::3] = 0.
    hi = np.full_like(lo, np.inf)
    hi[::3] = EMAX
    trials = [least_squares(residual, seed, jac=jac, bounds=(lo,hi),
                            x_scale="jac", ftol=1e-10, xtol=1e-10, gtol=1e-9,
                            max_nfev=300) for seed in starts]
    r = min(trials, key=lambda x:x.cost)
    ps = r.x.reshape(-1, 3)
    ps = ps[np.argsort(ps[:,0])]
    es = ps[:,0]
    frac = (ps[:,1:]**2).sum(axis=1)
    frac /= frac.sum()
    sv = np.linalg.svd(r.jac, compute_uv=False)
    flags = []
    if not r.success:
        flags.append("solver")
    if es[0] < .01 or es[-1] > EMAX-.01:
        flags.append("boundary")
    if np.min(np.diff(es)) < .01 or frac.min() < .001 or sv[-1] < 1e-7 * sv[0]:
        flags.append("rank")
    if any(x.cost <= r.cost+.5 and abs(x.x[::3].min()-es[0])>.1 for x in trials):
        flags.append("branch")
    out = dict(E=es.tolist(), frac=frac.tolist(), Q=2*r.cost, flags=flags,
               status=int(r.status), nfev=r.nfev, optimality=r.optimality,
               inv_condition=sv[-1]/sv[0], amplitudes=ps[:,1:].tolist(),
               trials=[[2*x.cost, x.x[::3].min(), int(x.status)] for x in trials])
    return out, r


def seeds(y, k):
    # Decompose training C(0) and C(4*DT) with time relative to window.
    a, b = y.reshape(-1,3)[[0,4]][:,[0,1,1,2]].reshape(2,2,2)
    lam, vec = eigh(b, a)
    e = -np.log(np.clip(lam[::-1], np.exp(-.16*30), .99))/.16
    v = vec.T[::-1] @ a
    base = np.column_stack((e,v))
    if k==2:
        alt = base.copy()
        alt[:,0] = (.7*e[0], min(40,1.5*e[1]))
        return [base.ravel(), alt.ravel()]
    ret = []
    for extra, direction in [(.5*e[0],v[0]), (e.mean(),v[0]),
                             (e.mean(),v[1]), (15,v[0]), (15,v[1]),
                             (25,(v[0]+v[1])*.7)]:
        ret.append(np.vstack((base,[extra,*(.35*direction)])).ravel())
    return ret


def jkse(x):
    return float(np.std(x, ddof=0) * np.sqrt(G-1))


def run(a, w, train, start, k):
    c = pack(a.sum(axis=1)[:,start:])
    v = ~train
    n = v.sum()
    t = DT*np.arange(c.shape[1])
    num = c.reshape(len(w),-1)
    scale = np.sqrt(num[train].sum(axis=0)[:3:2] / w[train].sum())
    num = num / np.tile(pack(np.outer(scale,scale)),len(t))
    tr, ct = moments(num[train], w[train])
    yy, cy = moments(num[v],w[v])
    sh = (1-SHRINK)*ct + SHRINK*np.diag(ct.diagonal())
    white = solve_triangular(np.linalg.cholesky(sh/n),np.eye(len(tr)),lower=True)
    initial = seeds(tr, k)
    training, opt = fit(tr,t,white*np.sqrt(train.sum()/n),initial)
    starts = [opt.x]+initial
    full, best = fit(yy,t,white,starts)
    # Linear tangent projection for a diagnostic reference Q, not a chi2 law.
    j = best.jac
    proj = (np.eye(len(tr))-j @ np.linalg.pinv(j)) @ white
    qcov = proj @ (cy/n) @ proj.T
    qref = np.trace(qcov)
    qsd = np.sqrt(2*np.sum(qcov*qcov))
    dof = len(yy)-3*k
    z = (full["Q"]-qref)/qsd
    if z > 3 or full["Q"] > 2*dof:
        full["flags"].append("misfit")
    full.update(dof=dof, Q_dof=full["Q"]/dof, Qref=qref, Qsd=qsd, Qz=z,
                max_abs_pull=np.max(abs(design(best.x,t)-yy)/np.sqrt(cy.diagonal()/n)))
    replicas = []
    for group in np.array_split(np.flatnonzero(v), G):
        vec = (num[v].sum(axis=0)-num[group].sum(axis=0))/(w[v].sum()-w[group].sum())
        rep, _ = fit(vec,t,white,[best.x,opt.x])
        replicas.append(rep)
    x = np.array([r["E"][0] for r in replicas])
    se = jkse(x)
    bad = sum(bool(r["flags"]) for r in replicas)
    failed = sum("solver" in r["flags"] for r in replicas)
    if bad:
        full["flags"].append("jk")
    if se > .25*full["E"][0]:
        full["flags"].append("wide")
    return dict(K=k, start=start*DT, end=(len(t)-1+start)*DT, scale=scale.tolist(),
                training=training, full=full, E0=full["E"][0], jk_se_raw=se,
                jk_se=None if failed else se, jk_range=[x.min(),x.max()],
                jk_flagged=bad, jk_failed=failed, replicas=replicas)


def check():
    t = np.arange(25)*DT
    for k in (2,3):
        p = np.array([[1.1,.8,.7],[4.5,-.3,.5],[9.5,.4,.1]])[:k]
        y = np.array([pack(sum(np.outer(v,v)*np.exp(-e*u) for e,*v in p)) for u in t]).ravel()
        np.testing.assert_allclose(y,design(p,t),atol=1e-14)
        h = 1e-6
        diff = [(design(p.ravel()+d,t)-design(p.ravel()-d,t))/(2*h)
                for d in h*np.eye(p.size)]
        np.testing.assert_allclose(design(p,t,True),np.array(diff).T,atol=1e-9)
        res, _ = fit(y, t, np.eye(len(y)), seeds(y,k))
        np.testing.assert_allclose(res["E"],p[:,0],atol=1e-5)


def main():
    check()
    out = dict(version="1", python=sys.version, numpy=np.__version__, scipy=scipy.__version__,
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               groups=G, shrink=SHRINK, Emax=EMAX, files={}, results=[])
    for size in (8,12):
        f = HERE.parent / "var_scale_20261212" / f"new{size}.npz"
        with np.load(f) as z:
            idx = np.argsort(z["id"])
            ids = z["id"][idx]
            assert np.array_equal(ids,np.arange(48*size if size==8 else 768))
            train = ids%3==0
            w = z["weight"][idx].sum(axis=1)
            assert np.all(np.isfinite(w)) and np.all(w>0) and (~train).sum()%G==0
            out["files"][f.name] = dict(sha256=hashlib.sha256(f.read_bytes()).hexdigest(),
                    ntrain=int(train.sum()), nval=int((~train).sum()))
            for chan in CHANNELS:
                a = z[chan][idx]
                assert a.shape == (len(ids),3,21 if size==8 else 26,2,2) and np.all(np.isfinite(a))
                for k in (2,3):
                    pair = [run(a,w,train,s,k) for s in (1,3)]
                    x, y = pair
                    delta = y["E0"] - x["E0"]
                    se = jkse([b["E"][0]-a1["E"][0] for a1,b in zip(x["replicas"],y["replicas"])])
                    flags = sorted(set(x["full"]["flags"]+y["full"]["flags"]))
                    if abs(delta) > 2*se:
                        flags.append("window")
                    item = dict(size=size,channel=chan,K=k,main=x,late=y,delta=delta,
                                paired_delta_jk_raw=se,flags=flags)
                    out["results"].append(item)
                    print(size,chan,k,*[f"{a2['E0']:.5f} +/- {a2['jk_se_raw']:.5f} Q/dof {a2['full']['Q_dof']:.3g} z {a2['full']['Qz']:.3g} jk {a2['jk_flagged']} {a2['full']['flags']}" for a2 in pair],flags,flush=True)
    (HERE/"matrix_results.json").write_text(json.dumps(out,indent=1,allow_nan=False),encoding="utf8")


if __name__ == "__main__":
    main()
