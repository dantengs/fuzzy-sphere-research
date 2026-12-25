"""N12a (job 3888) analysis: validation, spectrum trends vs N<=11, KK census, OPE, Delta_S.

Inputs: inputs/<run>/N*/ (physics_report.toml, physics_primaries.csv, summary.tsv, kk/*, ope/*)
copied verbatim from the cluster (tarball n12a_text_20261023.tgz, sha 69c9eec2...).
Outputs: out/*.csv, out/*.png, out/summary.json.  Blind boundary: no paper values are read here.
"""
import json
import re
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
INP = HERE / "inputs"
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
RUNS = {n: f"supp_v027_20261016/N{n}" for n in range(5, 11)}
RUNS.update({11: "supp_v0116_20261012/N11", 12: "supp_v0116_20261012/N12"})
NS = sorted(RUNS)
# sectors present in N12a (job 3888); N12b (3889) adds (0,0) odd L and (0,1) even L
N12A_SECTORS = {("s0_s0", 0), ("s0_s0", 2), ("s0_s1", 1), ("s0_s1", 3),
                ("s0_s2", 0), ("s0_s2", 1), ("s0_s2", 2), ("s0_s2", 3)}
KAPPA_CUT = 0.04217  # frozen blind v0.3.4 threshold (pool N6-10), kappa = K2/(2 Delta)


def rd(n, rel):
    return INP / RUNS[n] / rel


def report(n):
    with open(rd(n, "physics_report.toml"), "rb") as f:
        return tomllib.load(f)


REP = {n: report(n) for n in NS}


# ---------------------------------------------------------------- A. per-N scalars
def per_n_table():
    rows = []
    for n in NS:
        r = REP[n]; o = r.get("ope", {})
        lev = lambda key, i=0: (r.get(key) or [np.nan] * (i + 1))[i]
        rows.append(dict(
            N=n, g=r["g"], F=r["F"], alpha=r["alpha"], E0=r["E0"],
            Delta_phi=lev("Delta_s0_s0_L0_C2_2"), Delta_T=lev("Delta_s0_s0_L0_C2_5"),
            Delta_S=lev("Delta_s0_s0_L0_C2_0", 1), Delta_S2=lev("Delta_s0_s0_L0_C2_0", 2),
            Delta_C2_9=lev("Delta_s0_s0_L0_C2_9"), Delta_C2_14=lev("Delta_s0_s0_L0_C2_14"),
            Delta_J=lev("Delta_s0_s1_L1_C2_3"), Delta_J2=lev("Delta_s0_s1_L1_C2_3", 1),
            Delta_stress=lev("Delta_s0_s0_L2_C2_0"), Delta_phi_L2=lev("Delta_s0_s0_L2_C2_2"),
            descendant_gap_error=r.get("descendant_gap_error"), vacuum_leakage=r.get("vacuum_leakage"),
            primary_candidates=r.get("primary_candidates"),
            f_T=o.get("raw:phi_phi_T14"), f_S=o.get("raw:phi_phi_S"), f_J=o.get("f_phi_phi_J"),
            f_stress=o.get("raw:phi_phi_stress"), f_T_half=o.get("f_phi_phi_T_half"),
            half_int_phi_diff=o.get("half_vs_integer_phi_energy_difference"),
            half_conj_err=o.get("half_signed_conjugacy_error"),
            singlet_phiphi_2=(r.get("singlet_tower_phiphi") or [np.nan] * 4)[3],
        ))
    return pd.DataFrame(rows)


def ols(x, y, deg=1):
    X = np.vstack([x ** k for k in range(deg + 1)]).T
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    dof = len(x) - deg - 1
    if dof <= 0:
        return beta, np.nan
    res = y - X @ beta
    cov = (res @ res / dof) * np.linalg.inv(X.T @ X)
    return beta, float(np.sqrt(cov[0, 0]))


FIT_SPECS = [  # (label, sizes, power p in 1/N^p, degree)
    ("lin_N6-11", range(6, 12), 1, 1), ("lin_N6-12", range(6, 13), 1, 1),
    ("lin_N7-11", range(7, 12), 1, 1), ("lin_N8-12", range(8, 13), 1, 1),
    ("quad_N6-11", range(6, 12), 1, 2), ("quad_N6-12", range(6, 13), 1, 2),
    ("quad_N8-12", range(8, 13), 1, 2), ("invN2_N8-12", range(8, 13), 2, 1),
]


def extrapolate(tab, cols):
    out = []
    for c in cols:
        d = dict(zip(tab.N, tab[c]))
        for lab, sizes, p, deg in FIT_SPECS:
            ns = [n for n in sizes if np.isfinite(d.get(n, np.nan))]
            if len(ns) < deg + 2:
                continue
            b, se = ols(1 / np.array(ns, float) ** p, np.array([d[n] for n in ns]), deg)
            out.append(dict(quantity=c, fit=lab, Ns=f"{ns[0]}-{ns[-1]}", intercept=b[0], SE=se))
    return pd.DataFrame(out)


# ---------------------------------------------------------------- B. spectrum trends
def primaries(n):
    df = pd.read_csv(rd(n, "physics_primaries.csv"))
    df["N"] = n
    df["kappa"] = df.K2 / (2 * df.Delta.where(df.Delta > 0))
    return df


def track_levels(prim, dmax=6.5, tol=0.12):
    """Within each (pair,L,C2) channel, chain N10->N11->N12 by greedy nearest-Delta matching,
    and compare Delta(N12) with the 1/N linear extrapolation from N10,N11."""
    rows = []
    for (pair, L, c2), g12 in prim[12].groupby(["pair", "L", "C2"]):
        g11 = prim[11][(prim[11].pair == pair) & (prim[11].L == L) & (prim[11].C2 == c2)]
        g10 = prim[10][(prim[10].pair == pair) & (prim[10].L == L) & (prim[10].C2 == c2)]
        used11, used10 = set(), set()
        for _, a in g12[g12.Delta <= dmax].sort_values("Delta").iterrows():
            if a.Delta == 0:
                continue
            c11 = g11[~g11.index.isin(used11)]
            if c11.empty:
                rows.append(dict(pair=pair, L=L, C2=c2, D12=a.Delta, K2_12=a.K2, status="no_N11_partner")); continue
            j = (c11.Delta - a.Delta).abs().idxmin(); b = c11.loc[j]
            r = dict(pair=pair, L=L, C2=c2, irrep=a.SO5_irrep_types, D12=a.Delta, D11=b.Delta,
                     K2_12=a.K2, K2_11=b.K2, kappa12=a.kappa, kappa11=b.kappa)
            if abs(b.Delta - a.Delta) > tol:
                r["status"] = "N11_partner_far"; rows.append(r); continue
            used11.add(j)
            c10 = g10[~g10.index.isin(used10)]
            if not c10.empty:
                k = (c10.Delta - b.Delta).abs().idxmin(); cc = c10.loc[k]
                if abs(cc.Delta - b.Delta) <= tol:
                    used10.add(k)
                    pred = b.Delta + (b.Delta - cc.Delta) * (1 / 12 - 1 / 11) / (1 / 11 - 1 / 10)
                    r.update(D10=cc.Delta, D12_pred=pred, resid=a.Delta - pred,
                             step_11_12=a.Delta - b.Delta, step_10_11=b.Delta - cc.Delta)
            r["status"] = "tracked" if "resid" in r else "N10_partner_missing"
            rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- C. KK census
def kk_census():
    rows = []
    for n in (10, 11, 12):
        ps = pd.read_csv(rd(n, "kk/projected_states.csv"))
        ps = ps[ps.threshold == ps.threshold.min()] if "threshold" in ps else ps
        ps["sec"] = list(zip(ps.pair, ps.L))
        sub = ps[ps.sec.isin(N12A_SECTORS) & (ps.delta <= 6.25) & (ps.delta > 0)].copy()
        sub["kappa"] = sub.K2 / (2 * sub.delta)
        cc = pd.read_csv(rd(n, "kk/channel_coverage.csv"))
        cc["sec"] = [(f"s{a}_s{b}", l) for a, b, l in zip(cc.sA, cc.sB, cc.L)]
        ccs = cc[cc.sec.isin(N12A_SECTORS)]
        rows.append(dict(N=n, states_le_6p25=len(sub),
                         kappa_below_cut=int((sub.kappa < KAPPA_CUT).sum()),
                         kappa_above_cut=int((sub.kappa >= KAPPA_CUT).sum()),
                         statuses=";".join(f"{k}:{v}" for k, v in sub.status.value_counts().items()),
                         channels=len(ccs),
                         channel_status=";".join(f"{k}:{v}" for k, v in ccs.status.value_counts().items())))
    return pd.DataFrame(rows)


def kappa_hist(prim):
    fig, ax = plt.subplots(figsize=(6, 3.6))
    bins = np.arange(-8, 0.01, 0.25)
    for n, col in ((10, "#999999"), (11, "#4477aa"), (12, "#cc3311")):
        p = prim[n]
        insec = np.array([(a, l) in N12A_SECTORS for a, l in zip(p.pair, p.L)])
        p = p[insec & (p.Delta > 0).values & (p.Delta <= 6.25).values]
        k = np.log10(p.kappa.clip(lower=1e-8))
        ax.hist(k, bins=bins, histtype="step", lw=1.5, color=col, label=f"N{n} ({len(p)})")
    ax.axvline(np.log10(KAPPA_CUT), color="k", ls="--", lw=1, label="frozen cut 0.04217")
    ax.set_xlabel(r"$\log_{10}\kappa,\ \kappa=K^2/(2\Delta)$"); ax.set_ylabel("count")
    ax.set_title("KK $\\kappa$, N12a sectors, $0<\\Delta\\leq6.25$"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "kappa_hist.png", dpi=150); plt.close(fig)


# ---------------------------------------------------------------- D. phi x phi towers
def towers():
    rows = []
    for n in NS:
        p = rd(n, "ope/phi_phi_towers.csv")
        if not p.exists():
            continue
        t = pd.read_csv(p)
        t = t[t.basis == "raw"]
        t["N"] = n
        rows.append(t[["N", "C2", "delta_current_scaled", "finite_N_magnitude"]])
    return pd.concat(rows, ignore_index=True)


def tower_track(tw, dmax=6.5, tol=0.15):
    out = []
    for c2 in (0, 5):
        t12 = tw[(tw.N == 12) & (tw.C2 == c2) & (tw.delta_current_scaled <= dmax) & (tw.finite_N_magnitude > 1e-3)]
        for _, a in t12.iterrows():
            r = dict(C2=c2, D12=a.delta_current_scaled, f12=a.finite_N_magnitude)
            for n in (11, 10):
                tn = tw[(tw.N == n) & (tw.C2 == c2) & (tw.finite_N_magnitude > 1e-4)]
                if tn.empty:
                    continue
                j = (tn.delta_current_scaled - a.delta_current_scaled).abs().idxmin()
                if abs(tn.delta_current_scaled[j] - a.delta_current_scaled) <= tol:
                    r[f"D{n}"] = tn.delta_current_scaled[j]; r[f"f{n}"] = tn.finite_N_magnitude[j]
            out.append(r)
    return pd.DataFrame(out)


# ---------------------------------------------------------------- figures
def fig_scalars(tab, cols, fname, title):
    fig, axs = plt.subplots(1, len(cols), figsize=(3.3 * len(cols), 3.2))
    for ax, c in zip(axs, cols):
        x = 1 / tab.N; y = tab[c]
        ax.plot(x, y, "o", color="#4477aa"); ax.plot(x.iloc[-1:], y.iloc[-1:], "o", color="#cc3311")
        xs = np.linspace(0, 1 / 5.5, 50)
        for sizes, ls in ((range(6, 12), ":"), (range(6, 13), "-")):
            m = tab.N.isin(list(sizes))
            b, _ = ols(1 / tab.N[m].values.astype(float), tab[c][m].values, 2)
            ax.plot(xs, b[0] + b[1] * xs + b[2] * xs ** 2, ls, color="k", lw=0.8)
        ax.set_title(c, fontsize=9); ax.set_xlabel("1/N"); ax.set_xlim(0, None)
    fig.suptitle(title, fontsize=10); fig.tight_layout()
    fig.savefig(OUT / fname, dpi=150); plt.close(fig)


def main():
    tab = per_n_table()
    tab.to_csv(OUT / "per_N_scalars.csv", index=False)
    qcols = ["Delta_phi", "Delta_T", "Delta_S", "Delta_S2", "Delta_C2_9", "Delta_C2_14", "Delta_J2",
             "Delta_phi_L2", "f_T", "f_S", "f_J", "f_stress"]
    ex = extrapolate(tab, qcols)
    ex.to_csv(OUT / "extrapolations.csv", index=False)
    piv = ex.pivot(index="quantity", columns="fit", values="intercept")
    piv.to_csv(OUT / "extrapolations_pivot.csv")

    prim = {n: primaries(n) for n in (10, 11, 12)}
    tr = track_levels(prim)
    tr.to_csv(OUT / "level_tracking_N10_N12.csv", index=False)
    kk = kk_census()
    kk.to_csv(OUT / "kk_census_N12a_sectors.csv", index=False)
    kappa_hist(prim)
    tw = towers()
    tt = tower_track(tw)
    tt.to_csv(OUT / "phiphi_tower_tracking.csv", index=False)

    fig_scalars(tab, ["Delta_phi", "Delta_T", "Delta_S", "Delta_J2"], "dims_vs_invN.png",
                "low-lying dimensions (dotted: quad N6-11, solid: quad N6-12)")
    fig_scalars(tab, ["f_T", "f_S", "f_J", "f_stress"], "ope_vs_invN.png",
                "Tcc raw OPE (dotted: quad N6-11, solid: quad N6-12)")

    trk = tr[tr.status == "tracked"]
    summ = dict(
        N12=dict(g=REP[12]["g"], F=REP[12]["F"], Delta_stress=REP[12]["Delta_s0_s0_L2_C2_0"][0],
                 Delta_J=REP[12]["Delta_s0_s1_L1_C2_3"][0]),
        tracked=int(len(trk)), resid_abs_median=float(trk.resid.abs().median()),
        resid_abs_p90=float(trk.resid.abs().quantile(0.9)),
        n_resid_gt_0p05=int((trk.resid.abs() > 0.05).sum()),
        status_counts=tr.status.value_counts().to_dict(),
    )
    (OUT / "summary.json").write_text(json.dumps(summ, indent=1))
    pd.set_option("display.width", 220); pd.set_option("display.max_columns", 40)
    print(tab.to_string(index=False))
    print(piv.to_string())
    print(kk.to_string(index=False))
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
