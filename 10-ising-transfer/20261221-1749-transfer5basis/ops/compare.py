"""One sealed comparison. The only public reference interface is JSON."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.stats import t as student


TIMES = (.008, .020, .032)
PARAMS = (5, 5, 3.16, 9.5, 2.)
PSET = (2, 3, 4)
SEED = "0xd892e3a7c15b4000"
TOL = 1e-9
B = 64
COUNT = 79


def require(ok):
    if not ok:
        raise ValueError("invalid comparison input")


def numeric(x, shape):
    v = np.asarray(x, dtype=float)
    require(v.shape == shape and np.all(np.isfinite(v)))
    return v


def upper(p):
    return [(i, j) for j in range(p) for i in range(j+1)]


def entries(c):
    return [c[i, j] for i, j in upper(len(c))]


def layout():
    names = ["C%d_%d%d" % (t, i, j) for t in range(3) for i, j in upper(4)]
    levels, closures = {}, {}
    for p in PSET:
        for t in range(2):
            begin = len(names)
            prefix = "p%d_w%d_" % (p, t)
            names += [prefix + "E%d" % i for i in range(p)]
            names += [prefix + "gap%d" % i for i in range(1, p)]
            levels[p, t] = slice(begin, len(names))
    for p in PSET:
        begin = len(names)
        names += ["p%d_D_%d%d" % (p, i, j) for i, j in upper(p)]
        closures[p] = slice(begin, len(names))
    require(len(names) == COUNT)
    return names, levels, closures


NAMES, LEVELS, CLOSURES = layout()


def vector(energies):
    return np.r_[energies, energies[1:] - energies[0]]


def gram(c):
    require(np.linalg.norm(c-c.T) < 1e-11)
    ev = np.linalg.eigvalsh(c)
    require(ev[0] > 1e-8 and ev[-1]/ev[0] <= 1e8)
    return float(ev[-1]/ev[0])


def matrices(row):
    mats = np.empty((3, 4, 4))
    for t in range(3):
        for k, (i, j) in enumerate(upper(4)):
            mats[t, i, j] = mats[t, j, i] = row[10*t+k]
    return mats


def transfer(mats):
    """Derive all targets directly from the three matrices."""
    vals = np.empty(COUNT)
    vals[:30] = [x for a in mats for x in entries(a)]
    condition, closure = {}, {}
    for p in PSET:
        c = mats[:, :p, :p]
        condition[p] = [gram(a) for a in c]
        for t in range(2):
            a, b = c[t:t+2]
            lam, v = eigh(b, a)
            require(lam[0] > 0 and np.all(np.diff(lam) > 0))
            require(np.linalg.norm(b@v - (a@v)*lam) < TOL)
            require(np.linalg.norm(v.T@a@v - np.eye(p)) < TOL)
            vals[LEVELS[p, t]] = vector(-np.log(lam[::-1])/(TIMES[t+1]-TIMES[t]))
        d = c[2] - c[1] @ np.linalg.solve(c[0], c[1])
        require(np.linalg.norm(d-d.T) < TOL)
        closure[p] = (d+d.T)/2
        vals[CLOSURES[p]] = entries(closure[p])
    return vals, condition, closure


def reference(e):
    d = e["diagnostics"]
    require(type(d["dim_scalar"]) is int and d["dim_scalar"] >= 4)
    spectrum = numeric(e["spectrum"], (d["dim_scalar"],))
    require(np.all(np.diff(spectrum) >= -1e-11))
    for key in ("angular_residual", "eigen_residual", "orthogonality", "commutator", "direct_residual"):
        require(0 <= d[key] <= TOL)
    require(len(e["rows"]) == 3 and len(e["gevp"]) == 6)
    mats = []
    for row, time in zip(e["rows"], TIMES):
        c = numeric(row["C"], (4, 4))
        require(abs(row["t"] - time) < 1e-12)
        gram(c)
        mats.append((c + c.T)/2)
    vals, cond, closure = transfer(np.asarray(mats))
    for p in PSET:
        require(np.linalg.eigvalsh(closure[p])[0] >= -TOL)
        if len(spectrum) == p:
            require(np.linalg.norm(closure[p]) <= TOL)
        for t in range(2):
            item = e["gevp"][2*(p-2)+t]
            require(item["p"] == p and abs(item["t0"]-TIMES[t]) < 1e-12)
            require(abs(item["t1"]-TIMES[t+1]) < 1e-12)
            require(abs(item["cond_G"]-cond[p][t]) <= TOL*cond[p][t])
            levels = vals[LEVELS[p, t]][:p]
            require(np.max(abs(levels-numeric(item["energies"], (p,)))) <= TOL)
            require(np.all(levels >= spectrum[:p] - TOL))
            require(np.all(levels <= spectrum[-p:] + TOL))
            if t:
                require(np.all(levels <= vals[LEVELS[p, 0]][:p] + TOL))
            if p > 2:
                smaller = vals[LEVELS[p-1, t]][:p-1]
                require(np.all(levels[:-1] <= smaller + TOL))
                require(np.all(levels[1:] >= smaller - TOL))
    return vals, spectrum, cond, closure


def jack_se(x):
    return np.sqrt((B-1)/B * np.sum((x-x.mean(axis=0))**2, axis=0))


def validate_order(row):
    for p in PSET:
        for t in range(2):
            v = row[LEVELS[p, t]]
            require(np.all(np.diff(v[:p]) > 0) and np.all(v[p:] > 0))
            require(np.max(abs(v-vector(v[:p]))) < 1e-10)


def validate_mc(m, outer):
    require(tuple(m["times"]) == TIMES and m["seed"] == SEED)
    require((m["samples"], m["blocks"], m["width"]) == (8192, B, 128))
    require(m["draws"] >= m["samples"] and 0 < m["weight_ess"] <= m["samples"] + 1e-8)
    require(0 <= m["worst_residual"] < TOL and 1 <= m["worst_condition"] <= 1e8)
    require(m["min_gram_eigenvalue"] > 1e-8 and 1 <= m["control_condition"] <= 1e8)
    require(0 <= m["max_metric_residual"] < 1e-10 and 0 <= m["max_imaginary"] < 1e-10)
    require(np.all(abs(numeric(m["avg_sign"], (3,))) <= 1 + 1e-12))
    negative = numeric(m["negative_counts"], (3,))
    require(np.all((negative >= 0) & (negative <= 16384) & (negative % 1 == 0)))
    for label in ("main", "fine", "medium", "coarse", "linear", "plain", "shift"):
        x = m[label]
        raw = numeric(x["raw"], (COUNT,))
        center = numeric(x["center"], (COUNT,))
        require(np.all(numeric(x["se"], (COUNT,)) >= 0))
        if label != "shift":
            validate_order(center)
            validate_order(raw)
            # Nonlinear bias correction is applied to observables. Only
            # the uncorrected quantities can be exactly reconstructed from C.
            recomputed, _, _ = transfer(matrices(raw))
            require(np.max(abs(raw-recomputed)) < TOL)
    for k in ("raw", "center"):
        a = np.asarray(m["main"][k])
        f, h, q = [np.asarray(m[x][k]) for x in ("fine", "medium", "coarse")]
        linear = np.asarray(m["linear"][k])
        require(np.max(abs((a-(8*f-6*h+q)/3)[:30])) < TOL)
        require(np.max(abs((linear-2*f+h)[:30])) < TOL)
        require(np.max(abs(a-linear-np.asarray(m["shift"][k]))) < TOL)
    center = numeric(m["main"]["center"], (COUNT,))
    err = numeric(m["main"]["se"], (COUNT,))
    require(np.all(err > 0))
    gram_values = np.array([[gram(c[:p, :p]) for c in matrices(center)] for p in PSET])
    require(np.allclose(gram_values.ravel(), numeric(m["condition"], (9,)), rtol=TOL, atol=TOL))
    outer = numeric(outer, (B, COUNT))
    cond_outer = []
    for row in outer:
        validate_order(row)
        mats = matrices(row)
        cond_outer.append([[gram(c[:p, :p]) for c in mats] for p in PSET])
    require(np.allclose(jack_se(outer), err, rtol=1e-8, atol=1e-12))
    return center, err, gram_values, jack_se(np.asarray(cond_outer)), outer


def compare(m, e, outer):
    for data in (m, e):
        require(tuple(data[k] for k in ("N", "Ne", "h", "V0", "V1")) == PARAMS)
    center, err, cond, cond_se, outer = validate_mc(m, outer)
    ref, spectrum, ref_cond, ref_closure = reference(e)
    tc = float(student.isf(.05 / (2 * COUNT), B-1))
    delta = center - ref
    check = abs(delta) <= tc * err + TOL
    finite_gate = bool(check.all())
    bases = {}
    for p in PSET:
        true = vector(spectrum[:p])
        windows = []
        sl = CLOSURES[p]
        shared = [t*10+i for t in range(3) for i in range(len(upper(p)))]
        own = shared + list(range(LEVELS[p, 0].start, LEVELS[p, 1].stop)) + list(range(sl.start, sl.stop))
        closure = dict(estimate=center[sl].tolist(), se=err[sl].tolist(), reference=ref[sl].tolist(),
                       reference_eigenvalues=np.linalg.eigvalsh(ref_closure[p]).tolist(),
                       checks=check[sl].tolist())
        for t in range(2):
            indices = LEVELS[p, t]
            projection = ref[indices] - true
            uncertainty = tc * err[indices]
            total = abs(delta[indices]) + abs(projection) + uncertainty
            budget = [float(x/abs(y)) if y != 0 else None for x, y in zip(total, true)]
            within = [b is not None and b <= .01 for b in budget]
            passed = [finite_gate and ok for ok in within]
            windows.append(dict(
                t0=TIMES[t], t1=TIMES[t+1], names=NAMES[indices], true=true.tolist(),
                finite=ref[indices].tolist(), estimate=center[indices].tolist(), se=err[indices].tolist(),
                mc_minus_finite=delta[indices].tolist(), finite_minus_true=projection.tolist(),
                mc_minus_true=(center[indices]-true).tolist(), t_se=uncertainty.tolist(),
                absolute_budget=total.tolist(), budget=budget, within_budget=within,
                finite_checks=check[indices].tolist(), passed=passed, pass_energies=all(passed[:p]),
                pass_gap=passed[p], pass_gaps=all(passed[p:]), pass_all=all(passed)))
        lo, hi = LEVELS[p, 0], LEVELS[p, 1]
        bases["p%d" % p] = dict(
            p=p, condition=cond[p-2].tolist(), condition_se=cond_se[p-2].tolist(),
            condition_ref=ref_cond[p], closure=closure, windows=windows,
            own_finite_checks_all=bool(check[own].all()), own_finite_count=len(own),
            late_minus_early=dict(estimate=(center[hi]-center[lo]).tolist(),
                                  reference=(ref[hi]-ref[lo]).tolist(),
                                  se=jack_se(outer[:, hi]-outer[:, lo]).tolist()))
    paired = []
    for p, q in ((2, 3), (3, 4), (2, 4)):
        for t in range(2):
            x = LEVELS[p, t]
            start = LEVELS[q, t].start
            y = np.r_[start:start+p, start+q:start+q+p-1]
            paired.append(dict(larger=q, smaller=p, t0=TIMES[t], t1=TIMES[t+1],
                               estimate=(center[y]-center[x]).tolist(),
                               reference=(ref[y]-ref[x]).tolist(),
                               se=jack_se(outer[:, y]-outer[:, x]).tolist()))
    primary = bases["p4"]["windows"][1]
    return dict(tcrit=tc, tests=COUNT, names=NAMES, reference=ref.tolist(), spectrum=spectrum.tolist(),
                center=center.tolist(), se=err.tolist(), delta=delta.tolist(), z=(delta/err).tolist(),
                checks=check.tolist(), n_pass=int(check.sum()), pass_finite=finite_gate,
                bases=bases, paired_larger_minus_smaller=paired, primary_p=4, primary_index=1,
                primary=primary, pass_four_energies=primary["pass_energies"],
                pass_three_gaps=primary["pass_gaps"], pass_gap=primary["pass_gap"],
                pass_all=primary["pass_all"])


def synthetic(weight=0., large_error=False, mismatch=False):
    # A two-state rotation plus two independent directions, optionally
    # mixing the first eigenstate with one extra orthogonal state.
    spectrum = [-.7, .9, 1.6, 3.] + ([4.6] if weight else [])
    diagnostics = dict(dim_scalar=len(spectrum), angular_residual=0, eigen_residual=0,
                       orthogonality=0, commutator=0, direct_residual=0)
    e = dict(N=5, Ne=5, h=3.16, V0=9.5, V1=2., spectrum=spectrum,
             rows=[], gevp=[], diagnostics=diagnostics)
    q = np.eye(4)
    q[:2, :2] = [[.6, .8], [-.8, .6]]
    f = []
    for t in TIMES:
        diag = np.exp(-np.asarray(spectrum[:4])*t)
        diag[0] = (1-weight)*diag[0] + weight*np.exp(-4.6*t)
        f.append(diag)
        e["rows"].append(dict(t=t, C=(q @ np.diag(diag) @ q.T).tolist()))
    raw = [x for a in e["rows"] for x in entries(np.asarray(a["C"]))]
    for p in PSET:
        for t in range(2):
            roots = -np.log(f[t+1][:p]/f[t][:p])/.012
            g = f[t][:p]
            e["gevp"].append(dict(p=p, t0=TIMES[t], t1=TIMES[t+1], energies=roots.tolist(),
                                  cond_G=float(max(g)/min(g))))
            raw.extend(vector(roots))
    d = q @ np.diag(f[2]-f[1]**2/f[0]) @ q.T
    for p in PSET:
        raw.extend(entries(d[:p, :p]))
    raw = np.asarray(raw)
    center = raw.copy()
    if mismatch:
        center[1] += .01
    a = np.ones(COUNT)*1e-7
    for p in PSET:
        for t in range(2):
            v = 1e-7*np.arange(1, p+1)
            if large_error and p == 4 and t == 1:
                v[-1] += .005
            a[LEVELS[p, t]] = vector(v)
    outer = center[None, :] + (-1.)**np.arange(B)[:, None]*a
    err = jack_se(outer)
    cond = [gram(c[:p, :p]) for p in PSET for c in matrices(center)]
    m = dict(N=5, Ne=5, h=3.16, V0=9.5, V1=2., times=TIMES, seed=SEED,
             blocks=B, width=128, samples=8192, draws=8193, weight_ess=8123.,
             worst_condition=2., worst_residual=1e-14, min_gram_eigenvalue=.8,
             control_condition=2., max_metric_residual=1e-14, max_imaginary=1e-14,
             condition=cond, avg_sign=[1.]*3, negative_counts=[0]*3)
    for label in ("main", "fine", "medium", "coarse", "linear", "plain"):
        m[label] = dict(raw=raw.tolist(), center=center.tolist(), se=err.tolist())
    m["shift"] = dict(raw=[0.]*COUNT, center=[0.]*COUNT, se=[0.]*COUNT)
    return m, e, outer


def test():
    require(compare(*synthetic())["pass_all"])
    require(not compare(*synthetic(mismatch=True))["pass_finite"])
    out = compare(*synthetic(large_error=True))
    require(out["pass_finite"] and not out["pass_four_energies"] and out["pass_gap"])
    out = compare(*synthetic(weight=.05))
    require(out["pass_finite"] and not out["pass_gap"] and out["reference"][60] > 0)
    for problem in ("gevp", "replica", "seed"):
        m, e, outer = synthetic()
        if problem == "gevp":
            e["gevp"][0]["energies"][0] += .1
        elif problem == "replica":
            outer[1, 29] += .01
        else:
            m["seed"] = "invalid"
        try:
            compare(m, e, outer)
        except ValueError:
            continue
        raise AssertionError("inconsistent input accepted")


if __name__ == "__main__":
    if sys.argv[1:] == ["--test"]:
        test()
    else:
        mc, ed = map(Path, sys.argv[1:])
        outer = np.loadtxt(mc.with_name("jackknife.tsv"))
        out = compare(json.loads(mc.read_text()), json.loads(ed.read_text()), outer)
        with open("comparison.json", "x") as stream:
            json.dump(out, stream, allow_nan=False, indent=2)
