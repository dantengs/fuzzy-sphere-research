"""Noiseless g=1 ground-state illustration, not a PQMC estimate or parameter scan.

Run python -B krylov_demo.py. The fit uses sparse exponential actions only.
Excited-state diagonalization follows the fits and serves solely to score them.
"""
import json
import os
import sys
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import eye
from scipy.sparse.linalg import eigsh, expm_multiply
from threadpoolctl import threadpool_limits
from dqcp_v2 import ed, operators

N, G, DT = 5, 1., .04
T0, TD, LO, HI = 1, 4, 7, 18  # fixed grid indices, common to every channel


def fit(h, op, vacuum):
    # h = H_target - E_vacuum.  [H,O]|0> = h O|0>.
    a = (op @ vacuum).real
    basis = np.column_stack([a, h @ a])
    basis /= np.linalg.norm(basis, axis=0)
    evolution = expm_multiply(-h, basis, start=0., stop=HI*DT, num=HI+1)
    corr = basis.T @ evolution
    assert np.max(np.abs(corr-corr.swapaxes(-1, -2))) < 1e-10
    vals, vecs = eigh(corr[TD], corr[T0])
    assert np.all((vals > 0) & (vals <= 1))
    v = vecs[:, -1]  # largest generalized eigenvalue, fixed thereafter
    time = DT*np.arange(LO, HI+1)

    def slope(y):
        assert y.min() > 0
        return float(-np.polyfit(time, np.log(y[LO:HI+1]), 1)[0])

    return dict(original=slope(corr[:, 0, 0]), krylov=slope(v @ corr @ v),
                metric_condition=float(np.linalg.cond(corr[T0])),
                generalized_eigenvalues=vals.tolist(), vector_normalized_basis=v.tolist())


def reference(energies, states, sym, spec, vacuum_parity):
    # Check the entire degenerate energy subspace against all symmetry constraints.
    # The first matching energy is selected without an overlap or energy target.
    ell = spec.spin_L
    targets = (ell*(ell+1), spec.casimir, spec.parity*vacuum_parity*(-1)**ell)
    for begin in range(len(energies)):
        if begin and energies[begin]-energies[begin-1] < 1.e-9:
            continue
        end = np.searchsorted(energies, energies[begin]+1.e-9)
        u = states[:, begin:end]
        equations = np.vstack([m @ u - x*u for m, x in zip(sym, targets)])
        residual = np.linalg.svd(equations, compute_uv=False)[-1]
        if residual < 1.e-8:
            return float(energies[begin]), float(residual)
    raise ArithmeticError("no state with all requested quantum numbers")


def main():
    src, h0 = ed.hamiltonian(N, G)
    ev, vs = eigsh(h0, k=1, which="SA", tol=1.e-13, v0=ed.trial_vector(N))
    vacuum = vs[:, 0]
    sign = int(np.rint(vacuum @ (ed.particle_hole_parity(src, src, N) @ vacuum)))
    assert abs(sign) == 1
    results = {}
    for delta, names in [(1, ("phi_perp", "dJ")), (2, ("tensor_T", "dT"))]:
        dst, ht = ed.hamiltonian(N, G, delta)
        h = ht - ev[0]*eye(len(dst), format="csr")
        specs = {}
        for name in names:
            specs[name], op = operators.sector_channel(N, name)
            assert np.all(op.data.imag == 0)
            results[name] = fit(h, op, vacuum)
        energies, states = np.linalg.eigh(h.toarray())
        sym = (ed.angular_momentum_squared(dst, N), ed.so5_casimir(dst, N),
               ed.particle_hole_parity(dst, dst, N))
        for name, spec in specs.items():
            gap, residual = reference(energies, states, sym, spec, sign)
            r = results[name]
            r.update(L=spec.spin_L, C2=spec.casimir, P_phys=spec.parity,
                     target_gap=gap, symmetry_residual=residual,
                     original_bias=r["original"]-gap, krylov_bias=r["krylov"]-gap)
    doc = dict(N=N, g=G, E0=float(ev[0]), dt_grid=DT, t0=T0*DT, td=TD*DT,
               window=[LO*DT, HI*DT], columns=["O|0>", "[H,O]|0>"],
               estimator="Equal-time normalized columns. Largest GEVP eigenvalue. Free log-linear slope.",
               benchmark="Lowest target-sector state with the given L, C2 and physical parity, after fitting.",
               limitations="Exact ground state and continuous-time propagation on a discrete grid. No noise, finite projection or Trotter error. No inference of N=12 performance.",
               channels=results)
    Path(__file__).with_suffix(".json").write_text(json.dumps(doc, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
