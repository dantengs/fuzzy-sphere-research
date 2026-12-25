"""Post-freeze validation only, in the reverse direction from estimates to ED."""
import hashlib
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import null_space

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"reference"))
from dqcp_v2 import ed
from dqcp_v2.operators import pair_modes
from dqcp_v2.propagator import QuadratureStrang2, PAULI

LABELS = {"vac": (0, 0, 1), "J": (1, 3, 1), "phi": (0, 2, -1), "T": (2, 0, 1)}


def seeds(basis, n, c2, ph):
    """Obtain A by an independent group projection in the small reference space."""
    pole = ed.trial_vector(n)
    singlets = null_space(c2, rcond=1.e-10)
    a = singlets@(singlets.T@pole)
    m = np.arange(n)-(n-1)/2
    spin = np.kron(m, [1, 1, -1, -1])
    vector = np.tile([1, -1, -1, 1], n)
    q = sum((3*(t-n+1)**2-n*(n-1))*ed.pair_operator(basis, [mode])
            for t, mode in enumerate(pair_modes(n, 0)))
    states = dict(vac=a, J=ed.one_body_matrix(basis, basis, np.diag(spin)).real@a,
                  phi=ed.one_body_matrix(basis, basis, np.diag(vector)).real@a,
                  T=(q.toarray()+ph@q@ph.T)@a/(2*n*(n-1)))
    return {k: v/np.linalg.norm(v) for k, v in states.items()}


def exact(n, plan):
    basis, h = ed.hamiltonian(n, plan["g"])
    l2 = ed.angular_momentum_squared(basis, n).toarray().real
    c2 = ed.so5_casimir(basis, n).toarray().real
    ph = ed.particle_hole_parity(basis, basis, n).toarray().real
    vec = seeds(basis, n, c2, ph)
    times = np.array([0.]+plan["fields"]["theta"])
    p0 = round(vec["vac"]@ph@vec["vac"])
    eye = np.eye(len(basis))
    info, paths = {}, {}
    for key, (ell, c, parity) in LABELS.items():
        constraints = np.vstack([l2-ell*(ell+1)*eye, c2-c*eye,
                                 ph-parity*p0*(-1)**ell*eye])
        span = null_space(constraints, rcond=1.e-10)
        e, rot = np.linalg.eigh(span.T@(h@span))
        eig = span@rot
        v = vec[key]
        err = max(np.linalg.norm(h@eig-eig*e), np.linalg.norm(constraints@eig),
                  np.linalg.norm(constraints@v))
        assert err < 1.e-9
        spectral = (eig.T@v)**2
        assert abs(spectral.sum()-1) < 1.e-10
        paths[key] = np.exp(-np.outer(times, e-2*(2*n-1)))@spectral
        # SVD of the actual columns instead of a sampled Gram decomposition.
        cols = [v]
        ritz = []
        for _ in range(plan["vmc"]["depth"]):
            w = np.stack(cols, axis=1)
            u, s, _ = np.linalg.svd(w/np.linalg.norm(w, axis=0), full_matrices=False)
            u = u[:, s**2 > plan["vmc"]["rank_cut"]*s[0]**2]
            values = np.linalg.eigvalsh(u.T@(h@u))
            ritz.append(values.tolist())
            cols.append(h@cols[-1]/(2*n-1)-2*cols[-1])
        info[key] = dict(block=len(e), lowest=float(e[0]), lowest_multiplicity=int(sum(e-e[0] < 1.e-9)),
                         lowest_weight=float(spectral[e-e[0] < 1.e-9].sum()), error=float(err),
                         levels=e.tolist(), weights=spectral.tolist(), ritz=ritz)
    assert abs(info["vac"]["lowest"]-np.linalg.eigvalsh(h.toarray())[0]) < 1.e-9
    gaps = {key: info[key]["lowest"]-info["vac"]["lowest"] for key in ("J", "phi", "T")}
    gaps["S"] = info["vac"]["levels"][1]-info["vac"]["lowest"]
    return dict(blocks=info, gaps=gaps, paths={k: v.tolist() for k, v in paths.items()}), basis, vec


def finite(n, g, dt, times, basis, states):
    """Analytic Gaussian integration, no stochastic fields and no SO(3) truncation."""
    p = QuadratureStrang2(n, g, dt, backend="numpy")
    spin = tuple(sum(1 << i for i in occ) for occ in combinations(range(2*n), n))
    lookup = {x: i for i, x in enumerate(spin)}
    keys = ("vac", "J", "phi")
    x = np.zeros((len(keys), len(spin), len(spin)), complex)
    for col, b in enumerate(basis):
        occ = [i for i in range(4*n) if (b >> i) & 1]
        up, dn = [sum(1 << (2*(i//4)+i%2) for i in occ if i%4//2 == s) for s in (0, 1)]
        sign = (-1)**sum(i < j and i%4 >= 2 and j%4 < 2 for i in occ for j in occ)
        x[:, lookup[up], lookup[dn]] = [sign*states[k][col] for k in keys]
    blocks = []
    for u, rho in zip(p.u_hat, p.rho):
        for c, sigma in enumerate(PAULI):
            d = ed.one_body_matrix(spin, spin, np.kron(np.outer(u, u.conj()), sigma)).toarray()
            if c == 0:
                d -= np.eye(len(spin))
            assert np.max(abs(d@d@d-d)) < 1.e-12
            a = -.5*dt*p.couplings[c]*rho**2
            b4 = (np.expm1(4*a)-4*np.expm1(a))/12
            blocks.append((d, np.expm1(a)-b4, b4))
    ends = [round(t/(2*dt)) for t in times]
    assert np.allclose(np.array(ends)*(2*dt), times)
    paths = [np.ones(len(keys))]
    for k in range(1, ends[-1]+1):
        for d, b2, b4 in blocks + blocks[::-1]:
            y = d@x + x@d.T
            y = d@y + y@d.T
            z = d@y + y@d.T
            z = d@z + z@d.T
            x += b2*y + b4*z
        if k in ends:
            paths.append(np.sum(abs(x)**2, axis=(1, 2)))
    return dict(zip(keys, np.stack(paths).T.tolist()))


def main(folder):
    payload = (folder/"estimates.json").read_text(encoding="utf8").encode("utf8")
    plan = json.loads((folder/"complete.json").read_text())["plan"]
    out = {"estimates_sha256": hashlib.sha256(payload).hexdigest(),
           "reference_code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    for n in plan["n"]:
        ref, basis, states = exact(n, plan)
        print(n, ref["gaps"], flush=True)
        ref["finite"] = {}
        for dt in plan["fields"]["steps"]:
            ref["finite"][str(dt)] = finite(n, plan["g"], dt, plan["fields"]["theta"], basis, states)
            print("analytic step", n, dt, flush=True)
        out[str(n)] = ref
    with (folder/"reference.json").open("x") as f:
        json.dump(out, f, indent=1, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
