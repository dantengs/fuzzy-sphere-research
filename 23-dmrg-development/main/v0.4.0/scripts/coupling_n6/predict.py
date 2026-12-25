"""Only DMRG inputs. The estimates are proposals, not validated root intervals."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import eigh
from scipy.optimize import brentq

from states import ENDS, ROLES, check, checked

A, B = ENDS.values()
C = np.array([1., -3., 2.])  # vacuum, current, stress


def main():
    src = hashlib.sha256(Path("inputs.sha256").read_bytes()).hexdigest()
    matrices, energies, slopes = [], [], []
    for name in ROLES:
        report = json.loads(Path(f"project-{name}.json").read_text())
        check(report["target"] == name and report["source"] == src
              and report["endpoints"] == [A, B] and min(report["gram"]) > 1e-7
              and max(report["errors"].values()) < 1e-8, "unvalidated matrix")
        e = [checked(s, name) for s in ENDS]
        check(e == report["H"], "energies differ")
        mats = {k: (np.array(v)+np.array(v).T)/2 for k,v in report["matrices"].items()}
        energies.append(e)
        slopes.append(-np.diag(mats["P"])/np.diag(mats["G"]))
        matrices.append(mats)
    e, s = np.array(energies), np.array(slopes)
    f = C @ e
    check(f[0]*f[1] < 0 and np.all(e[1] > e[0]), "not bracketed")
    secant = (A*f[1]-B*f[0])/(f[1]-f[0])
    cubic = CubicHermiteSpline([A, B], f, C @ s, extrapolate=False)
    hr = cubic.roots(extrapolate=False)
    check(len(hr) == 1 and A < hr[0] < B, "ambiguous Hermite root")

    def subspace(g):
        return np.array([eigh(m["D"]-g*m["P"], m["G"], eigvals_only=True)[0]
                         for m in matrices])

    def ec(g):
        return C @ subspace(g)

    values = np.array([ec(g) for g in np.linspace(A, B, 129)])
    check(values[0]*values[-1] < 0 and np.all(np.sign(f[1]-f[0])*np.diff(values) > 0),
          "nonmonotone or unbracketed EC prediction")
    roots = dict(secant=secant, hermite=hr[0], ec=brentq(ec, A, B, xtol=1e-14))
    check(all(A < x < B for x in roots.values()), "candidate outside bracket")

    # If eigenstates at both ends were exact minima of a fixed sector, concavity
    # would make these derivative limits and chord/tangent envelopes rigorous.
    derivative = [float(np.minimum(C*s[:,0], C*s[:,1]).sum()),
                  float(np.maximum(C*s[:,0], C*s[:,1]).sum())]

    def envelope(g, use_ec, upper):
        lower = ((B-g)*e[:,0]+(g-A)*e[:,1])/(B-A)
        high = subspace(g) if use_ec else np.min(e+s*np.array([g-A,g-B]), axis=1)
        return C @ np.where((C > 0) == upper, high, lower)

    bounds = {}
    if derivative[0]*derivative[1] > 0 and np.all(s[:,0] >= s[:,1]):
        for mode in ("tangent", "ec"):
            bounds[mode] = sorted(brentq(envelope, A, B, args=(mode == "ec", u), xtol=1e-14)
                                  for u in (False, True))
    data = dict(source=src, roles=list(ROLES), points=[A, B], E=e.tolist(), dE=s.tolist(),
                F=f.tolist(), dF=(C@s).tolist(), R=(f/(e[1]-e[0])).tolist(),
                hermite_dF=float(cubic(roots["hermite"], 1)), derivative_range=derivative,
                conditional_brackets=bounds, roots=roots)
    encoded = json.dumps(data, indent=2, allow_nan=False)
    with Path("proposals.json").open("x") as out:
        out.write(encoded+"\n")
    print("PROPOSAL", roots, flush=True)


if __name__ == "__main__":
    check(sys.argv[1] == "0", "single task")
    main()
