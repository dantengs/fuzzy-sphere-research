"""Release only. Compare with the finite transfer target before testing true levels."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.stats import t as student


TIMES = (.008, .020, .032)
PARAMS = (5, 5, 3.16, 9.5, 2.)
TOL = 1e-9


def require(ok):
    if not ok:
        raise ValueError("invalid comparison input")


def entries(c):
    return [c[0, 0], c[0, 1], c[1, 1]]


def reference(e):
    d = e["diagnostics"]
    spectrum = np.asarray(e["spectrum"], dtype=float)
    require(spectrum.shape == (d["dim_scalar"],) and d["dim_scalar"] >= 2)
    require(np.all(np.isfinite(spectrum)) and np.all(np.diff(spectrum) >= -1e-11))
    for key in ("angular_residual", "eigen_residual", "orthogonality", "commutator", "direct_residual"):
        require(0 <= d[key] <= TOL)
    true = np.array([e["E0"], e["E1"], e["gap"]], dtype=float)
    require(np.max(abs(true[:2] - spectrum[:2])) < 1e-10)
    require(true[1] > true[0] and abs(true[2] - true[1] + true[0]) < 1e-10)
    require(len(e["rows"]) == 3 and len(e["gevp"]) == 2)
    mats, target = [], []
    for row, time in zip(e["rows"], TIMES):
        c = np.asarray(row["C"], dtype=float)
        require(abs(row["t"] - time) < 1e-12 and c.shape == (2, 2))
        require(np.linalg.norm(c - c.T) < 1e-11)
        c = (c + c.T) / 2
        require(np.linalg.eigvalsh(c)[0] > 1e-8 and np.linalg.cond(c) <= 1e8)
        mats.append(c)
        target.extend(entries(c))
    # This solve uses only C. The separately computed ED GEVPs are cross-checks.
    previous = None
    for i, check in enumerate(e["gevp"]):
        t0, t1 = TIMES[i:i+2]
        lambdas = eigvalsh(mats[i+1], mats[i])[::-1]
        require(lambdas[0] > lambdas[1] > 0)
        energies = -np.log(lambdas) / (t1 - t0)
        finite = np.array([*energies, energies[1] - energies[0]])
        require(abs(check["t0"] - t0) < 1e-12 and abs(check["t1"] - t1) < 1e-12)
        require(np.max(abs(finite - [check["E0"], check["E1"], check["gap"]])) <= TOL)
        require(np.all(energies >= true[:2] - TOL))
        if previous is not None:
            require(np.all(energies <= previous + TOL))
        previous = energies
        target.extend(finite)
    closure = mats[2] - mats[1] @ np.linalg.solve(mats[0], mats[1])
    require(np.linalg.eigvalsh(closure)[0] >= -TOL)
    target.extend(entries(closure))
    return np.array(target), true


def compare(m, e):
    for data in (m, e):
        require(tuple(data[k] for k in ("N", "Ne", "h", "V0", "V1")) == PARAMS)
    require(tuple(m["times"]) == TIMES and m["seed"] == "0x6e57d4bc190a2000")
    require((m["samples"], m["blocks"], m["width"]) == (8192, 64, 128))
    require(m["draws"] >= m["samples"] and 0 < m["weight_ess"] <= m["samples"] + 1e-8)
    require(0 <= m["worst_residual"] < TOL and 1 <= m["worst_condition"] <= 1e8)
    require(m["min_gram_eigenvalue"] > 1e-8 and 1 <= m["control_condition"] <= 1e8)
    require(0 <= m["max_metric_residual"] < 1e-10 and 0 <= m["max_imaginary"] < 1e-10)
    ref, true = reference(e)
    center = np.asarray(m["main"]["center"], dtype=float)
    err = np.asarray(m["main"]["se"], dtype=float)
    require(center.shape == err.shape == ref.shape == (18,))
    require(np.all(err > 0) and np.all(np.isfinite(center + err)))
    for p in (9, 12):
        require(center[p+2] > 0 and abs(center[p+1] - center[p] - center[p+2]) < 1e-10)
    tc = float(student.isf(.05 / (2 * len(ref)), 63))
    delta = center - ref
    check = abs(delta) <= tc * err + TOL
    finite_gate = bool(check.all())
    windows = []
    for i, p in enumerate((9, 12)):
        sl = slice(p, p+3)
        projection = ref[sl] - true
        uncertainty = tc * err[sl]
        total = abs(delta[sl]) + abs(projection) + uncertainty
        # Undefined relative targets cannot pass a percentage criterion.
        budget = [float(x / abs(y)) if y != 0 else None for x, y in zip(total, true)]
        passed = [finite_gate and b is not None and b <= .01 for b in budget]
        windows.append(dict(t0=TIMES[i], t1=TIMES[i+1], finite=ref[sl].tolist(),
                            estimate=center[sl].tolist(), se=err[sl].tolist(),
                            mc_minus_finite=delta[sl].tolist(), finite_minus_true=projection.tolist(),
                            mc_minus_true=(center[sl]-true).tolist(), t_se=uncertainty.tolist(),
                            budget=budget, pass_roots_and_gap=passed))
    primary = windows[1]
    passed = primary["pass_roots_and_gap"]
    return dict(tcrit=tc, reference=ref.tolist(), true=true.tolist(), center=center.tolist(),
                se=err.tolist(), delta=delta.tolist(), z=(delta/err).tolist(), checks=check.tolist(),
                n_pass=int(check.sum()), pass_finite=finite_gate, windows=windows,
                primary_index=1, budget=primary["budget"], pass_gap=passed[2], pass_all=all(passed))


def synthetic(weight):
    # Two trial vectors in a three-dimensional space. One mixes two exact levels.
    diagnostics = dict(dim_scalar=3, angular_residual=0, eigen_residual=0, orthogonality=0,
                       commutator=0, direct_residual=0)
    e = dict(N=5, Ne=5, h=3.16, V0=9.5, V1=2., E0=-.7, E1=.9, gap=1.6,
             spectrum=[-.7, .9, 3.], rows=[], gevp=[], diagnostics=diagnostics)
    q = np.array([[.6, .8], [-.8, .6]])
    x, f = [], []
    for t in TIMES:
        f.append((1-weight)*np.exp(.7*t) + weight*np.exp(-3*t))
        c = q @ np.diag([f[-1], np.exp(-.9*t)]) @ q.T
        e["rows"].append(dict(t=t, C=c.tolist()))
        x.extend(entries(c))
    for i, t in enumerate(TIMES[:2]):
        root = -np.log(f[i+1]/f[i]) / .012
        e["gevp"].append(dict(t0=t, t1=TIMES[i+1], E0=root, E1=.9, gap=.9-root))
        x.extend([root, .9, .9-root])
    x.extend(entries(q @ np.diag([f[2] - f[1]**2 / f[0], 0.]) @ q.T))
    m = dict(N=5, Ne=5, h=3.16, V0=9.5, V1=2., times=TIMES, seed="0x6e57d4bc190a2000",
             blocks=64, width=128, samples=8192, draws=8193, weight_ess=8123.,
             worst_condition=2., worst_residual=1e-14, min_gram_eigenvalue=.8,
             control_condition=2., max_metric_residual=1e-14, max_imaginary=1e-14,
             main=dict(center=x, se=[.000001]*18))
    return m, e


def test():
    m, e = synthetic(0.)
    require(compare(m, e)["pass_all"])
    m["main"]["center"][1] += .1
    require(not compare(m, e)["pass_finite"])
    m, e = synthetic(0.)
    m["main"]["se"][14] = .05
    require(not compare(m, e)["pass_gap"])
    m, e = synthetic(.05)
    out = compare(m, e)
    require(out["pass_finite"] and not out["pass_gap"] and out["reference"][15] > 0)
    e["gevp"][0]["gap"] += .1
    try:
        compare(m, e)
    except ValueError:
        return
    raise AssertionError("inconsistent ED solve accepted")


if __name__ == "__main__":
    if sys.argv[1:] == ["--test"]:
        test()
    else:
        m, e = [json.loads(Path(f).read_text()) for f in sys.argv[1:]]
        out = compare(m, e)
        with open("comparison.json", "x") as stream:
            json.dump(out, stream, allow_nan=False, indent=2)
