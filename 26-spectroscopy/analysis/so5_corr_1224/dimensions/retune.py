"""Test stress-tensor retuning with archived ED data. No eigensolver calls."""
from analyze import G, NS, OBS, OUT, SRC, design, spectrum, table, write
import numpy as np
from scipy.interpolate import PchipInterpolator, PPoly
from scipy.optimize import brentq
import hashlib
import json

D = OUT / "retune"
N = NS[3:]
RAW = table(SRC / "fixed.csv")
GRID = np.arange(5, 21) / 10
FULL = np.r_[.3, GRID, 3., 10.]
lookup = {(int(r["N"]), float(r["g"])): r for r in RAW}
Y = np.stack([spectrum([lookup[n, g] for g in GRID]) for n in NS])
assert np.isfinite(Y).all()
F = PchipInterpolator(GRID, Y, axis=1, extrapolate=False)
stress = np.array([[float(lookup[n, g]["stress"]) for g in FULL] for n in NS])
WIDE = PchipInterpolator(FULL, stress, axis=1, extrapolate=False)


def weights(lo=8, p=1., shift=0, omit=0):
    mask = (NS >= lo) & (NS != omit)
    x = design(NS, shift, p, "log_power")
    assert np.linalg.matrix_rank(x[mask]) == 3 and mask.sum() >= 4
    w = np.zeros(len(NS))
    w[mask] = np.linalg.pinv(x[mask])[-1]
    # Removing only the selected power must preserve constant and log terms.
    np.testing.assert_allclose(w @ x, [0, 0, 1], atol=1e-11)
    return w, x[:, -1]


def residual(n, w, power, freeze=None, wide=False):
    """Exact piecewise cubic in g for measured Y_T minus fitted power minus 3."""
    i = n - 5
    raw = WIDE.c if wide else F.c[..., -1]
    grid = FULL if wide else GRID
    coeff = raw[..., i].copy()
    if freeze is None:
        coeff -= power[i] * (raw @ w)
    else:
        coeff[-1] -= power[i] * (w @ F(freeze)[:, 3])
    coeff[-1] -= 3
    return PPoly(coeff, grid, extrapolate=False)


def root_test(label, lo=8, p=1., shift=0, omit=False, freeze=None, wide=False):
    out = []
    for n in N:
        if n < lo:
            continue
        i = n - 5
        w, h = weights(lo, p, shift, n if omit else 0)
        fun = residual(n, w, h, freeze, wide)
        stationary = fun.derivative().roots()
        points = np.r_[fun.x, stationary[np.isfinite(stationary)]]
        arg = points[fun(points).argmin()]
        roots = fun.roots()
        assert np.isfinite(roots).all()
        # Cross-check the polynomial with direct least squares + scalar bracketing.
        mask = (NS >= lo) & ((NS != n) if omit else True)
        x = design(NS, shift, p, "log_power")[mask]
        def direct(g):
            vals = WIDE(g) if wide else F(g)[:, 3]
            train = vals if freeze is None else F(freeze)[:, 3]
            c = np.linalg.lstsq(x, train[mask], rcond=None)[0][-1]
            return vals[i] - c*h[i] - 3.
        z = np.unique(points)
        alt = [brentq(direct, a, b) for a,b in zip(z[:-1],z[1:]) if direct(a)*direct(b)<0]
        np.testing.assert_allclose(roots, alt, atol=1e-8, rtol=0)
        for j, g in enumerate(roots if len(roots) else [None]):
            row = dict(case=label, N=n, Nmin=lo, p=p, shift=shift, omit_target=omit,
                       frozen_g=freeze, g_low=fun.x[0], g_high=fun.x[-1],
                       nroots=len(roots), branch=j+1 if len(roots) else None, g=g,
                       min_at=arg, min_YT=3+fun(arg), dYT_dg=fun.derivative()(G),
                       S=None, phi=None, t=None, corrected_stress=None)
            if g is not None and not wide:
                c = w @ F(g if freeze is None else freeze)
                val = F(g)[i] - h[i]*c
                assert abs(val[3]-3) < 1e-10
                row.update(S=val[0],phi=val[1],t=val[2],corrected_stress=val[3])
            out.append(row)
    return out


def fits():
    y = F(G)[3:]
    corrected = spectrum(table(OUT/"local_power_subtracted.csv"))
    w, h = weights()
    np.testing.assert_allclose(corrected, y-np.outer(h[3:],w@F(G)), atol=1e-11,rtol=0)
    z = 12/N
    rows = []
    for label, data, cols, limit in [
        ("corrected_log",corrected,[-np.log(z)],False),
        ("corrected_half",corrected,[z**.5],True),
        ("corrected_one",corrected,[z],True),
        ("raw_log_one",y,[-np.log(z),z],False),
        ("raw_one_two",y,[z,z**2],True),
        ("raw_CPT_candidate",y,[z**.9,z**1.45],True)]:
        x = np.column_stack([np.ones(5),*cols])
        v = np.linalg.lstsq(x,data,rcond=None)[0]
        err = x@v-data
        # This check for corrected data conditions on the previous full-sample correction.
        hold = x[-1]@np.linalg.lstsq(x[:-1],data[:-1],rcond=None)[0]-data[-1]
        for j,k in enumerate(OBS):
            rows.append(dict(model=label,operator=k,A=v[0,j],B=v[1,j],
                             C=v[2,j] if len(cols)>1 else None,
                             limit_if_assumed=v[0,j] if limit else None,
                             max_abs=np.abs(err[:,j]).max(),last_residual=hold[j]))
    return rows


def main():
    D.mkdir(exist_ok=True)
    roots = []
    cases = dict(variable={},frozen=dict(freeze=G), frozen090=dict(freeze=.9),
                 frozen100=dict(freeze=1.), leave_one_out=dict(omit=True),
                 wide_stress=dict(wide=True), Nmin7=dict(lo=7), Nmin9=dict(lo=9),
                 p090=dict(p=.9), p095=dict(p=.95), p145=dict(p=1.45), shift1=dict(shift=1))
    for label, kw in cases.items():
        r = root_test(label,**kw)
        roots.extend(r)
        print(label,[(int(a["N"]),None if a["g"] is None else round(float(a["g"]),6)) for a in r])
    write("retune/roots.csv",roots)
    models = fits()
    write("retune/models.csv",models)
    g = np.array([r["g"] for r in roots if r["case"]=="frozen"])
    a = np.polyfit(N-12,g,2)
    info = dict(inputs={f.name:hashlib.sha256(f.read_bytes()).hexdigest()
                        for f in (SRC/"fixed.csv", OUT/"local_power_subtracted.csv")},
                G=G, N=N.tolist(), order=OBS, c=(weights()[0]@F(G)).tolist(),
                raw_dT_dg=F.derivative()(G)[-1,3],
                corrected_dT_dg=float(residual(12,*weights()).derivative()(G)),
                frozen_g_poly_descending_powers_Nminus12=a.tolist(),
                max_g_poly_error=float(max(abs(np.polyval(a,N-12)-g))))
    (D/"audit.json").write_text(json.dumps(info,indent=2),encoding="utf-8")


if __name__=="__main__":
    main()
