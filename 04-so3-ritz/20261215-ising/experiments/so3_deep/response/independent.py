"""Independent response audit. Static blind review only, no execution or data checks.
Git was restricted. Branch verification was supplied by the dispatcher.
Input authentication and protection against pre-audit mutation remain with the caller.
"""
import math
import numpy as np
from scipy import linalg as la

L = np.longdouble
CUTS = (1.e-8, 1.e-7, 1.e-9)


def need(ok):
    if not ok:
        raise ArithmeticError("independent response audit mismatch")


def check(a, b, tol=0.):
    if type(b) is dict:
        need(type(a) is dict and a.keys() == b.keys())
        for key in b:
            check(a[key], b[key], tol)
    elif type(b) is list:
        need(type(a) is list and len(a) == len(b))
        for x, y in zip(a, b):
            check(x, y, tol)
    elif b is None or type(b) in (int, str):
        need(type(a) is type(b) and a == b)
    else:
        need(type(a) in (float, int) or isinstance(a, np.floating))
        x, y = L(a), L(b)
        need(np.isfinite(x) and np.isfinite(y) and abs(x-y) <= tol*max(1., abs(y)))


def array(a, shape):
    v = np.asarray(a)
    need(v.shape == shape and v.dtype.kind in "fiu" and np.isfinite(v).all())
    return v.astype(L)


def joined(a, b, shape):
    hi, lo = array(a, shape), array(b, shape)
    c = hi + lo
    need(np.array_equal(c.astype(float), hi) and np.array_equal(c-hi, lo))
    return c


def sym(a):
    return (a+a.T)/2


def coeff(root, m):
    return joined(root["coefficients"], root["low"], (m,))


def unit(c, g):
    mass = c @ g @ c
    need(np.isfinite(mass) and mass > 0)
    return c/np.sqrt(mass)


def calibrated(e):
    ground, *excited = e["S"]
    s = excited[0]-ground if excited else None
    j, t = (e[key][0]-ground for key in "JT")
    valid = s is not None and s > 0
    return dict(vacuum=ground, s=s, j=j, t=t,
                DeltaS_J=2*s/j if valid and j > 0 else None,
                DeltaS_T=3*s/t if valid and t > 0 else None,
                ratio=2*t/(3*j) if j > 0 and t > 0 else None)


def pencil(n, key, depth, cut, matrices, step, previous, reported, complete):
    m = depth*(len(matrices[0])//8)
    g, b, k = (a[:m, :m] for a in matrices)
    u = 2*n-1
    lam, vec = np.linalg.eigh(g.astype(float))
    need(lam[-1] > 0 and lam[0] > -1.e-10*max(1., lam[-1]))
    edge = cut*lam[-1]
    keep = lam > edge
    rank = int(keep.sum())
    wanted = 2 if key == "S" else 1
    count = min(rank, wanted)
    check(step["depth"], depth)
    check(step["cut"], cut)
    check(step["rank"], rank)
    check(step["metric"], lam.tolist(), 64*m*np.finfo(float).eps)
    roots = step["roots"]
    need(type(roots) is list and len(roots) == count)

    # Preserve the binary64 retained projector. Solve the original retained
    # generalized problem directly to obtain a different whitening.
    basis = vec[:, keep].astype(L)
    y = basis/np.sqrt(lam[keep].astype(L))
    def reduced(a):
        return sym(y.T @ a @ y).astype(float)
    d, rot = la.eigh(reduced(b), reduced(g), lower=False, driver="gv")
    f = y @ rot.astype(L)
    cond = lam[-1]/lam[keep][0]
    noise = 2.e-11 + 64*(np.finfo(float).eps*np.sqrt(cond)+np.finfo(L).eps*cond)
    need(np.max(abs(f.T @ g @ f-np.eye(rank))) <= min(2.e-7, 8*noise))

    # In the original Ritz eigenbasis b is diagonal. No corrected pencil solve.
    diag = np.diag(d.astype(L))
    denom = 6*u-d.astype(L)
    need(np.isfinite(denom).all() and np.all(denom > 0))
    loss = sym(f.T @ k @ f)-diag @ diag
    corrected = diag-loss/np.sqrt(np.outer(denom, denom))
    z = la.eigvalsh(sym(corrected).astype(float), lower=False, driver="ev")+u
    en = d+u
    need(np.isfinite(z).all() and np.isfinite(en).all())
    need(np.all(z <= en+1.e-6*np.maximum(1., abs(en))))
    # Compare both constructions on every retained direction, including
    # high roots that do not enter the physical estimator.
    check(complete, z.tolist(), 1.e-6)
    need(np.all(np.diff(complete) >= 0))
    need(np.all(np.asarray(complete) <= en+1.e-6*np.maximum(1., abs(en))))
    check(reported, complete[:count])

    c = np.column_stack([coeff(r, m) for r in roots])
    need(np.max(abs(c.T @ g @ c-np.eye(count))) <= min(2.e-7, 8*noise))
    need(np.all(np.sum((c-basis @ (basis.T @ c))**2, axis=0)
                <= 4.e-16*np.sum(c*c, axis=0)))
    flags = ["METRIC_EDGE"] if np.min(abs(lam-edge)) <= .01*edge else []
    if count < wanted:
        flags.append("MISSING")
    energies = []
    for i, root in enumerate(roots):
        a = c[:, i]
        ga, ba, ka = g @ a, b @ a, k @ a
        e = a @ b @ a
        energy = float(e+u)
        check(root["energy"], energy)
        check(energy, en[i], 1.e-7)
        need(reported[i] <= energy+1.e-6*max(1., abs(energy)))
        defect = f.T @ (ba-e*ga)
        gal = float(np.sqrt(defect @ defect))
        check(root["galerkin"], gal, min(5.e-8, 8*noise*max(1., abs(e))))
        if gal > 1.e-7:
            flags.append("GALERKIN_"+str(i))
        variance = a @ ka-2*e*(a @ ba)+e*e*(a @ ga)
        r2 = float(variance)
        check(root["width_sq"], r2)
        check(root["width_sq_tail"], float(variance-r2))
        check(root["width"], math.sqrt(r2) if r2 >= 0 else None)
        if r2 < 0:
            flags.append(("NEGATIVE_K_" if r2 < -1.e-7 else "ROUNDING_K_")+str(i))
        if i < len(previous) and energy > previous[i]+1.e-7:
            flags.append("NONNESTED_"+str(i))
        energies.append(energy)
    check(step["flags"], flags)
    return energies, c, en, f, [key+"_"+tag for tag in flags]


def contact(n, g, x, q, step, c, en, f):
    u = unit(c[:, 0], g)
    d = u @ (x @ u)
    square = u @ (q @ u)-d*d
    length = float(np.sqrt(square)) if square >= 0 else None
    width = step["roots"][0]["width"]
    flags = ["NEGATIVE_CONNECTED"] if square < 0 else []
    valid = length is not None and length > 1.e-12
    if not valid:
        flags.append("NO_NORM")
    if width is None:
        flags.append("NO_VACUUM_WIDTH")
    out = dict(mean=float(d), connected_sq=float(square), connected=length,
               r0_over_connected=width/length if valid and width is not None else None,
               m=None, weight=None, multiplicity=0, cluster_weight=None,
               point=None, flags=flags)
    if c.shape[1] < 2:
        flags.append("NO_S")
        return out
    v = unit(c[:, 1], g)
    signal = (x-d*g) @ u
    amp = float(abs(v @ signal))
    check(amp, abs(v @ (x @ u)-d*(v @ (g @ u))), 1.e-9)
    out["m"] = amp
    if amp <= 1.e-12:
        flags.append("NO_TRANSITION")
    if step["roots"][1]["energy"] <= step["roots"][0]["energy"]:
        flags.append("NONPOSITIVE")
    gaps = np.diff(en)
    if gaps[0] <= 1.e-8:
        flags.append("VACUUM_CLUSTER")
        return out
    breaks = np.flatnonzero(gaps[1:] > 1.e-8)
    stop = int(breaks[0])+2 if breaks.size else len(en)
    out["multiplicity"] = stop-1
    if stop > 2:
        flags.append("S_CLUSTER")
    if valid:
        w = float(L(amp)**2/square)
        projections = signal @ f[:, 1:stop]
        total = float(np.sum(projections**2, dtype=L)/square)
        out.update(weight=w, cluster_weight=total)
        if max(w, total) > 1+1.e-6:
            flags.append("EXCESS_WEIGHT")
        if w > total+1.e-6 or (stop == 2 and abs(w-total) > 1.e-6):
            flags.append("UNRESOLVED_WEIGHT")
    out["point"] = n*n*amp/((2*math.pi*(n-1))**2*(2*n-1))
    return out


def audit(raw, studies, x, q, rows):
    need(np.finfo(L).nmant == 63 and len(raw) == len(studies) == 3)
    need(type(rows) is list and len(rows) == 24)
    n = raw[0]["n"]
    need(type(n) is int and 3 <= n <= 16)
    data = {}
    for doc in raw:
        key = doc["sector"]
        need(key in ("S", "J", "T") and key not in data and doc["n"] == n)
        need(doc["leg"] == raw[0]["leg"] and doc["library"] == raw[0]["library"])
        m = 8*((n-1)//2 if key == "S" else 1)
        data[key] = [sym(joined(doc[k], doc["tail"][k], (m, m))) for k in "GBK"]
    shape = data["S"][0].shape
    need(x.dtype == q.dtype == np.dtype(L))
    x, q = (sym(array(a, shape)) for a in (x, q))
    anchors = studies[0]["channels"]
    pencils = contacts = 0
    for t, cut in enumerate(CUTS):
        trial = studies[t]
        check(trial["cut"], cut)
        channels = trial["channels"]
        need(set(channels) == set("SJT") and len(trial["estimates"]) == 8)
        need(all(len(channels[k]) == 8 for k in "SJT"))
        previous = {k: [] for k in "SJT"}
        for i in range(8):
            row = rows[8*t+i]
            need(set(row) == set("n depth cut original contact fidelity energies all_energies filtered".split()))
            meta = dict(n=n, depth=i+1, cut=cut)
            check({k: row[k] for k in meta}, meta)
            need(set(row["all_energies"]) == set(row["energies"]) == set(row["fidelity"]) == set("SJT"))
            flags = []
            for key in "SJT":
                step = channels[key][i]
                e, c, en, f, tags = pencil(n, key, i+1, cut, data[key], step,
                                            previous[key], row["energies"][key],
                                            row["all_energies"][key])
                previous[key] = e
                flags.extend(tags)
                pencils += 1
                G, m = data[key][0], len(c)
                g = G[:m, :m]
                fidelity = []
                for a, ref in zip(c.T, anchors[key][7]["roots"]):
                    b = unit(coeff(ref, len(G)), G)
                    val = float((unit(a, g) @ (G[:m, :] @ b))**2)
                    need(0 <= val <= 1+1.e-6)
                    fidelity.append(val)
                check(row["fidelity"][key], fidelity, 1.e-9)
                if key == "S":
                    expected = contact(n, g, x[:m, :m], q[:m, :m], step, c, en, f)
                    check(row["contact"], expected, 1.e-9)
                    check(row["contact"]["connected_sq"], expected["connected_sq"])
                    contacts += 1
            original = calibrated(previous)
            if original["s"] is None or original["s"] <= 0:
                flags.append("S_GAP")
            if original["j"] <= 0:
                flags.append("J_SCALE")
            if original["t"] <= 0:
                flags.append("T_SCALE")
            original.update(meta, flags=flags)
            check(trial["estimates"][i], original)
            check(row["original"], original)
            # Ratios use independently verified reported roots to avoid
            # amplifying eigensolver roundoff through vanishing denominators.
            check(row["filtered"], calibrated(row["energies"]))
    need(pencils == 72 and contacts == 24)
    return dict(rows=len(rows), pencils=pencils, contacts=contacts)
