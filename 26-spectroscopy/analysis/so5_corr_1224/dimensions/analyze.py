"""Reanalyse saved SO(5) ED spectra and ground-state moments. No eigensolver."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.interpolate import PchipInterpolator

OUT = Path(__file__).resolve().parent
SRC = OUT.parents[1] / "cpt_1224"
NS = np.arange(5, 13)
OBS = ("S", "phi", "t", "stress")
def g_code(u):
    return 8 * u / (1 + 3 * u)

G = g_code(.175)  # spherical QMC reference, NOT an ED estimate


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def spectrum(rows):
    return np.array([[float(r[k]) for k in OBS] for r in rows])


def interp(rows, x, linear=False):
    grid = np.array([float(r["g"]) for r in rows])
    a = spectrum(rows)
    assert np.all(np.diff(grid) > 0) and grid.min() <= x <= grid.max()
    assert np.all(np.isfinite(a))
    if linear:
        return np.array([np.interp(x, grid, series) for series in a.T])
    return PchipInterpolator(grid, a, extrapolate=False)(x)


def design(ns, offset, p, model):
    # 12 is a reference scale, including in the fit that holds out the last point.
    x = (ns - offset) / (12 - offset)
    cols = [np.ones(len(x))]
    if model in ("log_power", "log_only"):
        cols.append(np.log(x))
    if model in ("log_power", "power_only"):
        cols.append(x ** (-p))
    return np.column_stack(cols)


def fit(y, lo, offset, p, model):
    x = design(NS[NS >= lo], offset, p, model)
    y = y[NS >= lo]
    coeff = np.linalg.lstsq(x, y, rcond=None)[0]
    test = np.linalg.lstsq(x[:-1], y[:-1], rcond=None)[0]
    assert np.linalg.matrix_rank(x[:-1]) == len(coeff)
    out = dict(model=model, Nmin=lo, shift=offset, power=p if model != "log_only" else "",
               corr_log_power=np.corrcoef(x[:, 1:].T)[0, 1] if model == "log_power" else "")
    for i, k in enumerate(OBS):
        out[k] = coeff[0, i]
        out[k+"_log"] = coeff[1, i] if model != "power_only" else 0.
        out[k+"_power"] = coeff[-1, i] if model != "log_only" else 0.
        out[k+"_rms"] = np.mean((x @ coeff[:, i] - y[:, i])**2)**.5
        out[k+"_heldout12_minus_data"] = x[-1] @ test[:, i] - y[-1, i]
    return out


def main():
    files = [SRC/"fixed.csv", SRC/"matched.csv", OUT.parent/"ED.csv", OUT.parent/"crossings.csv"]
    raw, tuned, states, crossings = map(table, files)
    tuned.sort(key=lambda r: int(r["N"]))
    assert [int(r["N"]) for r in tuned] == list(NS)
    assert len(raw) == 160 and len(states) == 211
    gs = {(int(r["N"]), float(r["g"])):float(r["S0"]) for r in states}
    # The historical spectral table uses the sum over five components.
    discrepancies = [abs(float(r["m2"]) - 5*gs[int(r["N"]),float(r["g"])])
                     for r in raw if r["m2"] and (int(r["N"]),float(r["g"])) in gs]
    assert len(discrepancies) >= 16 and max(discrepancies) < 1e-8
    grid = [sorted([r for r in raw if int(r["N"]) == n and .5 <= float(r["g"]) <= 2],
                   key=lambda r:float(r["g"])) for n in NS]
    assert all(len(rows) == 16 for rows in grid)

    def fixed(g, linear=False):
        return np.stack([interp(rows, g, linear) for rows in grid])

    matched = spectrum(tuned)
    gmatch = np.array([float(r["g"]) for r in tuned])
    check = np.stack([interp(rows,g) for rows,g in zip(grid,gmatch)])
    y, lin = fixed(G), fixed(G,True)
    # Independent, direct measured grids bracketing the interpolation point.
    for g in (.9, 1.):
        direct = spectrum([next(r for r in rows if float(r["g"]) == g) for rows in grid])
        assert np.allclose(fixed(g), direct, rtol=0, atol=1e-12)
        assert (np.diff(direct[:,:3],axis=0)<0).all()
    assert (np.diff(y[:,:3], axis=0) < 0).all()
    comp = []
    for j, n in enumerate(NS):
        row = dict(N=n, g_matched=gmatch[j], g_ref=G)
        for i,k in enumerate(OBS):
            row[k+"_matched"] = matched[j,i]
            row[k+"_fixed"] = y[j,i]
            row[k+"_change"] = y[j,i]-matched[j,i]
            row[k+"_linear"] = lin[j,i]
            row[k+"_matched_grid_residual"] = check[j,i]-matched[j,i]
            row[k+"_fixed_T_units"] = 3*y[j,i]/y[j,3]
        comp.append(row)
    write("corrected.csv",comp)

    tests, fits = [], []
    for label, g in [("QMC_sphere",G), ("ED_0.9",.9), ("ED_1.0",1.),
                     ("u_0.163",g_code(.163)), ("u_0.189",g_code(.189))]:
        data = fixed(g)
        for j,n in enumerate(NS):
            tests.append(dict(source=label, g=g, N=n, **dict(zip(OBS, data[j]))))
        for scale,arr in [("J",data), ("T",3*data/data[:,3,None])]:
            for shift in (0,1):
                for lo in (5,6,7,8,9):
                    for model in ("power_only","log_only","log_power"):
                        for p in ([1.] if model=="log_only" else [.64,.9,.95,1.,1.45]):
                            fits.append(dict(source=label,g=g,units=scale,**fit(arr,lo,shift,p,model)))
    write("fixed_g.csv",tests)
    write("models.csv",fits)
    examples = [r for r in fits if r["source"]=="QMC_sphere" and r["units"]=="J"
                and r["Nmin"]==8 and r["shift"]==0 and r["power"] in (1.,"")]
    main_fit = next(r for r in examples if r["model"]=="log_power")
    local = [dict(N=n, **{k:y[j,i]-main_fit[k+"_power"]*12/n for i,k in enumerate(OBS)})
             for j,n in enumerate(NS) if n>=8]
    write("local_power_subtracted.csv",local)
    audit = dict(sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
                 numpy=np.__version__,scipy=scipy.__version__,g_ref=G,order=OBS,
                 m2_overlaps=len(discrepancies),m2_max_difference=max(discrepancies),
                 last_crossings=[r for r in crossings if r["field"]=="R" and r["M"]=="12"
                                 and r["N"] in ("10","11")],
                 matched_grid_max_abs=np.max(abs(check-matched),axis=0).tolist(),
                 linear_minus_pchip_N12=(lin[-1]-y[-1]).tolist(),
                 matched_N12_minus_N8=(matched[-1]-matched[3]).tolist(),
                 fixed_N12_minus_N8=(y[-1]-y[3]).tolist(),
                 fitted_examples=examples)
    (OUT/"audit.json").write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding="utf-8")
    print("Fixed N12", y[-1], "shift", y[-1]-matched[-1])
    print("Max matched-grid difference", audit["matched_grid_max_abs"])
    for row in examples:
        print(row["model"], np.round([row[k] for k in OBS],6),
              "holdout", np.round([row[k+"_heldout12_minus_data"] for k in OBS],6))


if __name__=="__main__":
    main()
