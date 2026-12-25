"""Short-time auxiliary-field measurement. Only single-particle matrices enter."""
from pathlib import Path
import sys

import numpy as np
from scipy.special import roots_jacobi

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reference"))
from dqcp_v2.propagator import QuadratureStrang2

NAMES = ("vac", "J", "phi")


def response(u, x, s):
    """Return vacuum and summed generator response before orientation integration."""
    c = np.sqrt((1+x)/2)
    n = u.shape[-1]//2
    m = np.arange(n) - (n-1)/2
    det = np.ones(len(u), complex)
    p, q, inv, schur = [], [], [], []
    for i in (0, 1):
        a = u[:, i::2, i::2]
        b = u[:, i::2, 1-i::2]
        d = u[:, 1-i::2, 1-i::2]
        e = u[:, 1-i::2, i::2]
        occ, right = c*a+s*b, -s*a+c*b
        left, both = c*e+s*d, -s*e+c*d
        det *= np.linalg.det(occ)
        z = np.linalg.inv(occ)
        if np.max(np.linalg.norm(occ, axis=(1, 2))*np.linalg.norm(z, axis=(1, 2))) > 1.e9:
            raise ArithmeticError("ill-conditioned overlap")
        inv.append(z)
        p.append(np.einsum("bij,bji,i->b", left, z, m))
        q.append(np.einsum("bij,bji,i->b", z, right, m))
        schur.append((both-left@z@right)*np.outer(m, m))
    # Four generators couple occupied and empty flavors at the north pole.
    j = x*(p[0]-p[1])*(q[0]-q[1]) + (p[0]+p[1])*(q[0]+q[1])
    for i in (0, 1):
        j += np.einsum("bij,bji->b", schur[i], (1+x)*inv[i]+2*x*inv[1-i])
    return det, det*j/10


def weights(u):
    """Normalize each channel to one at zero time. Center charge by det(u)."""
    n = u.shape[-1]//2
    out = np.zeros((len(u), 3), complex)
    nodes, w = roots_jacobi((n+3)//2, 1, 1)
    for x, a in zip(nodes, w/w.sum()):
        for sign in (-1, 1):
            vac, j = response(u, x, sign*np.sqrt((1-x)/2))
            out += (a/2)*np.stack([vac, j, x*vac], axis=1)
    norm = 6/((n+2)*(n+3))
    # E[(1+3x)((1+x)/2)^(N-1)] with density 3/4(1-x^2).
    jnorm = (n*(n*n-1)/12)/5 * 6/((n+1)*(n+2)) * (1+3*(n-1)/(n+3))
    return out / np.linalg.det(u)[:, None] / [norm, jnorm, norm*n/(n+4)]


def group(prop, times, pop, rng):
    """Independent SMC group. Endpoint observable precedes resampling."""
    n, dt = prop.n, prop.dt
    steps = [round(t/dt) for t in times]
    assert np.allclose(np.array(steps)*dt, times) and min(steps) > 0
    u = np.broadcast_to(np.eye(2*n), (pop, 2*n, 2*n))
    metric = np.tile([1., -1.], n)
    guide, scale = np.ones(pop), 1.
    family = np.arange(pop)
    rows, diagnostics = [], []
    for k in range(1, steps[-1]+1):
        v = prop.layer(rng.standard_normal((pop, prop.n_fields)))@u
        new = abs(np.linalg.det(v[:, ::2, ::2]))**2
        ratio = new/guide
        if not np.all(np.isfinite(ratio)) or np.min(ratio) <= 0:
            raise ArithmeticError("bad guide")
        if k in steps:
            z = scale*weights(v)/guide[:, None]
            err = np.max(abs((v.conj().transpose(0, 2, 1)*metric)@v - np.diag(metric)))
            if err > 1.e-8 or not np.isfinite(z).all():
                raise ArithmeticError((k, err))
            rows.append(np.stack([z.real.mean(0), z.imag.mean(0), abs(z).mean(0),
                                  (z.real < 0).mean(0), abs(z).max(0)], axis=1))
            diagnostics.append([scale*ratio.mean(), len(np.unique(family)), err])
        if k < steps[-1]:
            scale *= ratio.mean()
            perm = rng.permutation(pop)
            cdf = np.cumsum(ratio[perm])
            take = perm[np.searchsorted(cdf, (np.arange(pop)+rng.random())*(cdf[-1]/pop))]
            u, guide, family = v[take], new[take], family[take]
    return np.stack(rows), np.array(diagnostics)
