# sanity_plots.py -- physical sanity checks, g-continuity flags and Delta(g) figures for stfig5_wide.csv.
#   python -X utf8 sanity_plots.py
# Only this project's own numbers are used (no literature values).
import csv, os, math, statistics, collections, json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
rows = list(csv.DictReader(open(os.path.join(HERE, "stfig5_wide.csv"), encoding="utf-8")))
num = lambda x: float(x) if x not in ("", None) else math.nan
W = collections.defaultdict(dict)
for r in rows:
    W[int(r["N"])][r["g"]] = r
SIZES = sorted(W)
GF = ["0.5", "0.6", "0.7", "0.8", "0.9", "1", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7", "1.8", "1.9", "2"]
GS = ["0.3", "0.4"] + GF                                  # uniform 0.1 grid for continuity
D = lambda n, g, op: num(W[n][g][f"Delta_{op}"])

# ---- 1. protected / descendant relations ----------------------------------------------------------------
rel = {"curlJ - 3": lambda n, g: D(n, g, "curlJ") - 3, "stress - 3": lambda n, g: D(n, g, "stress") - 3,
       "dphi - phi - 1": lambda n, g: D(n, g, "dphi") - D(n, g, "phi") - 1,
       "ddphi - phi - 2": lambda n, g: D(n, g, "ddphi") - D(n, g, "phi") - 2}
lines = ["| 关系 | g | " + " | ".join(f"N{n}" for n in SIZES) + " |", "|---|---|" + "---|" * len(SIZES)]
for name, f in rel.items():
    for g in ("0.7", "0.9", "1", "1.2", "1.5", "2"):
        lines.append(f"| {name} | {g} | " + " | ".join(f"{f(n, g):+.3f}" for n in SIZES) + " |")
rel_table = "\n".join(lines)

# ---- 2. g-continuity: second differences on the uniform grid ------------------------------------------------
flags = []
for op in ["S", "T", "phi", "curlJ", "dphi", "stress", "ddphi"]:
    for n in SIZES:
        gs = [g for g in GS if not math.isnan(D(n, g, op))]
        y = [D(n, g, op) for g in gs]
        d2 = [abs(y[i - 1] - 2 * y[i] + y[i + 1]) for i in range(1, len(y) - 1)]
        if len(d2) < 3:
            continue
        med = statistics.median(d2)
        for i, v in enumerate(d2):
            if v > max(8 * med, 0.02):
                flags.append({"op": op, "N": n, "g": gs[i + 1], "d2": round(v, 4), "median_d2": round(med, 5)})
# window-index changes along g for newly computed rows (reordering of the label inside its window)
long = list(csv.DictReader(open(os.path.join(HERE, "stfig5_long.csv"), encoding="utf-8")))
idx = collections.defaultdict(dict)
for r in long:
    if r["window_index"] not in ("",):
        idx[(int(r["N"]), r["operator"])][r["g"]] = int(r["window_index"])
idx_changes = []
for (n, op), m in sorted(idx.items()):
    seq = [(g, m[g]) for g in GS + ["3", "10"] if g in m]
    for (g1, a), (g2, b) in zip(seq, seq[1:]):
        if a != b:
            idx_changes.append({"N": n, "op": op, "from_g": g1, "to_g": g2, "index": f"{a}->{b}"})

# ---- 3. S and T versus N at fixed g -------------------------------------------------------------------
stn = ["| g | 量 | " + " | ".join(f"N{n}" for n in SIZES) + " |", "|---|---|" + "---|" * len(SIZES)]
for g in ("0.3", "0.7", "0.9", "1", "1.5", "3", "10"):
    for op in ("S", "T"):
        stn.append(f"| {g} | Δ{op} | " + " | ".join(f"{D(n, g, op):.4f}" for n in SIZES) + " |")
st_table = "\n".join(stn)

# ---- 4. figures -------------------------------------------------------------------------------------------
cmap = plt.get_cmap("viridis")
col = {n: cmap(i / (len(SIZES) - 1)) for i, n in enumerate(SIZES)}
panels = [("S", "Δ_S"), ("T", "Δ_T (14)"), ("phi", "Δ_φ"), ("curlJ", "Δ_curlJ"), ("stress", "Δ_stress"),
          ("dphi", "Δ_∂φ"), ("ddphi", "Δ_∂²φ"), ("dphi-phi", "Δ_∂φ − Δ_φ"), ("ddphi-phi", "Δ_∂²φ − Δ_φ")]
ref = {"curlJ": 3, "stress": 3, "dphi-phi": 1, "ddphi-phi": 2}
fig, axs = plt.subplots(3, 3, figsize=(13, 11), constrained_layout=True)
for ax, (op, lab) in zip(axs.flat, panels):
    for n in SIZES:
        gs = GS if op in ("S", "T", "phi") else GF
        if "-" in op:
            a, b = op.split("-"); y = [D(n, g, a) - D(n, g, b) for g in gs]
        else:
            y = [D(n, g, op) for g in gs]
        ax.plot([float(g) for g in gs], y, "o-", ms=3, lw=1, color=col[n], label=f"N={n}")
    if op in ref:
        ax.axhline(ref[op], color="0.5", ls="--", lw=0.8)
    ax.set_title(lab); ax.set_xlabel("g = V/U"); ax.grid(alpha=0.3)
axs[0, 0].legend(fontsize=8, ncol=2)
fig.suptitle("stfig5: fixed-g scaling dimensions, Δ_X = 2(E_X−E0)/(E_J−E0)  (candidates: lowest state of each (sector, C2, P_phys) label)", fontsize=10)
os.makedirs(os.path.join(HERE, "figs"), exist_ok=True)
fig.savefig(os.path.join(HERE, "figs", "delta_vs_g.png"), dpi=140); fig.savefig(os.path.join(HERE, "figs", "delta_vs_g.pdf"))

fig2, axs2 = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
for ax, op in zip(axs2, ("S", "T")):
    for g, c in zip(("0.3", "0.7", "0.9", "1", "1.5", "2", "3", "10"), plt.get_cmap("plasma")(range(0, 256, 32))):
        ax.plot([1 / n for n in SIZES], [D(n, g, op) for n in SIZES], "o-", ms=3, color=c, label=f"g={g}")
    ax.set_xlabel("1/N"); ax.set_title(f"Δ_{op} vs 1/N at fixed g"); ax.grid(alpha=0.3)
axs2[0].legend(fontsize=8, ncol=2)
fig2.savefig(os.path.join(HERE, "figs", "ST_vs_invN.png"), dpi=140); fig2.savefig(os.path.join(HERE, "figs", "ST_vs_invN.pdf"))

out = {"continuity_flags": flags, "window_index_changes": idx_changes}
json.dump(out, open(os.path.join(HERE, "sanity.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
open(os.path.join(HERE, "sanity_tables.md"), "w", encoding="utf-8").write(
    "## 守恒流 / 后裔关系偏离\n\n" + rel_table + "\n\n## ΔS、ΔT 随 N\n\n" + st_table + "\n")
print(rel_table); print(); print(st_table); print()
print("continuity flags:", len(flags)); [print(" ", f) for f in flags]
print("window-index changes:", len(idx_changes)); [print(" ", c) for c in idx_changes]
