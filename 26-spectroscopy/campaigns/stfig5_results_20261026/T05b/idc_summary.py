# idc_summary.py -- summarise idcheck_readonly.jl output (direct overlap to g*, level isolation).
#   python -X utf8 idc_summary.py IDC_DIR OUT_DIR
# Gaps are reported in energy units (same units as the 1e-9 energy-match tolerance) and also in scaling-dimension units,
# 2*gap/(E_J - E0), with E0, E_J of the same (N, g) from stfig5_wide.csv.
# chain_product_diag (product of consecutive overlaps) is kept in idc_rows.csv as a grid-dependent diagnostic only:
# it is neither the end-to-end fidelity nor a bound on it, and is not reported.
import csv, glob, os, sys, math, json, collections

IDC, OUT = sys.argv[1:3]
WIDE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "stfig5_wide.csv")
TV_G = [0.3, 0.7, 0.9, 1.0, 1.5, 3.0, 10.0]
OPS = ["S", "T", "J", "curlJ", "dphi", "stress", "ddphi", "phi", "dT", "dJ"]
GSTAR = {5: 0.8642902899515241, 6: 0.8614354464649371, 7: 0.8715829719358338, 8: 0.8903705662882018,
         9: 0.9149510000000001, 10: 0.9437, 11: 0.9753477137817606, 12: 1.0092383457693275}
f = lambda x: float(x) if x not in ("", "NaN", "nan") else math.nan
wide = {(int(r["N"]), round(float(r["g"]), 9)): (float(r["E_E0"]), float(r["E_J"])) for r in csv.DictReader(open(WIDE, encoding="utf-8"))}

rows = []
for fn in sorted(glob.glob(os.path.join(IDC, "idc_N*.csv"))):
    rows += list(csv.DictReader(open(fn, encoding="utf-8")))
prim = collections.defaultdict(dict)      # (N, t) -> g -> row
dups = [r for r in rows if r["role"] == "dup"]
for r in rows:
    if r["role"] == "primary":
        prim[(int(r["N"]), r["target"])][float(r["g"])] = r

def cumprod(chain, g, gs):
    """Product of consecutive overlaps from g* to g along primary rows; NaN if a step is missing or crosses bases."""
    n, t = chain; gs_ = sorted(gs); gst = GSTAR[n]
    if g == gst:
        return 1.0
    if gst not in gs_:
        return math.nan
    path = [x for x in gs_ if min(g, gst) < x <= max(g, gst)] if g > gst else [x for x in gs_ if g <= x < gst]
    p = 1.0
    for x in path:
        # the step INTO x (from the previous g) for g > g*; for g < g* the step out of x towards g* is the step into x's successor
        y = x if g > gst else gs_[gs_.index(x) + 1]
        ov = f(prim[chain][y]["ov_prev"])
        if math.isnan(ov):
            return math.nan
        p *= ov
    return p

out = []
for (n, t), byg in sorted(prim.items()):
    if t not in OPS:
        continue
    gs = list(byg)
    for g in sorted(gs):
        r = byg[g]; k = (n, round(g, 9))
        scale = 2.0 / (wide[k][1] - wide[k][0]) if k in wide else math.nan
        gb, ga = f(r["gap_below"]), f(r["gap_above"])
        out.append({"N": n, "op": t, "g": g, "is_tableV_g": any(abs(g - x) < 1e-12 for x in TV_G), "is_gstar": abs(g - GSTAR[n]) < 1e-12,
                    "root": r["root"], "ov_ref": f(r["ov_ref"]), "chain_product_diag": cumprod((n, t), g, gs),
                    "ov_prev": f(r["ov_prev"]), "g_prev": f(r["g_prev"]), "n_same": int(r["n_same"]),
                    "gap_below_E": gb, "gap_above_E": ga, "gap_below_Delta": gb * scale, "gap_above_Delta": ga * scale,
                    "tol_Delta": 1e-9 * scale, "above_in_window": r["above_in_window"] == "true",
                    "sector": r["sector"], "window_k": int(r["window_k"])})
os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "idc_rows.csv"), "w", newline="", encoding="utf-8") as fo:
    w = csv.DictWriter(fo, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)

# ---- tables ---------------------------------------------------------------------------------------------------
def cell(n, t, g, key):
    r = next((x for x in out if x["N"] == n and x["op"] == t and abs(x["g"] - g) < 1e-12), None)
    return math.nan if r is None else r[key]
md = ["# 只读身份检查汇总（idcheck_readonly.jl）", "",
      "直接重叠的平方 > 1/2 表示：在该 g 的正交本征态中，这个态与 g* 锚定向量的重叠唯一占优。"
      "这是很强的匹配证据，但不证明整个耦合区间始终对应同一个共形算符，也不等于该 g 经过 KK 验证。", ""]
for key, title in (("ov_ref", "与 g* 向量的直接重叠 |<v(g*)|v(g)>|（同一基底才有值，— 表示无同基底向量）"),):
    for n in sorted({x["N"] for x in out}):
        md += [f"## N{n}：{title}", "", "| 算符 | " + " | ".join(str(g) for g in TV_G) + " |", "|---|" + "---|" * len(TV_G)]
        for t in OPS:
            vals = [cell(n, t, g, key) for g in TV_G]
            if all(math.isnan(v) for v in vals):
                continue
            md.append(f"| {t} | " + " | ".join("—" if math.isnan(v) else f"{v:.4f}" for v in vals) + " |")
        md.append("")
# isolation at Table V g, in energy units (same units as the energy-match tolerance 1e-9)
md += ["## 能级隔离：表 V 各 g 处到最近同标签态的能隙（能量单位），各 N 取最小", "",
       "与能量匹配容差 1e-9（同为能量单位）比较。", "",
       "| 算符 | " + " | ".join(str(g) for g in TV_G) + " |", "|---|" + "---|" * len(TV_G)]
iso = {}
for t in OPS:
    row = []
    for g in TV_G:
        xs = [x for x in out if x["op"] == t and abs(x["g"] - g) < 1e-12]
        gaps = [min(v for v in (x["gap_below_E"], x["gap_above_E"]) if not math.isnan(v)) for x in xs
                if not (math.isnan(x["gap_below_E"]) and math.isnan(x["gap_above_E"]))]
        unresolved = [x["N"] for x in xs if not x["above_in_window"]]
        iso[(t, g)] = (min(gaps) if gaps else math.nan, len(xs), unresolved)
        row.append("—" if not xs else (f"{min(gaps):.3f}" if gaps else "n/r") + (f"（上方未解析：N{','.join(map(str, unresolved))}）" if unresolved else ""))
    md.append(f"| {t} | " + " | ".join(row) + " |")
md += ["", "上方未解析：窗口里没有更高的同标签态，上方间隔未解析（不是无穷大）；表中数值此时只来自下方间隔。"
       "n/r：上下都没有同标签态可比。", ""]
tolD = [x["tol_Delta"] for x in out if x["is_tableV_g"] and not math.isnan(x["tol_Delta"])]
gapD = [min(v for v in (x["gap_below_Delta"], x["gap_above_Delta"]) if not math.isnan(v)) for x in out if x["is_tableV_g"]
        and not (math.isnan(x["gap_below_Delta"]) and math.isnan(x["gap_above_Delta"]))]
md += [f"换算到 Δ 单位：最小能隙 {min(gapD):.3f}，容差 1e-9 对应 {min(tolD):.2e}–{max(tolD):.2e}。", ""]
summ = {"rows": len(out), "dup_rows": len(dups),
        "dup_min_overlap": min((f(r["ov_prev"]) for r in dups if not math.isnan(f(r["ov_prev"]))), default=math.nan),
        "dup_basis_mismatch": sum(1 for r in dups if math.isnan(f(r["ov_prev"]))),
        "min_ov_ref_tableV_g": {f"N{n}": min((x["ov_ref"] for x in out if x["N"] == n and x["is_tableV_g"] and not math.isnan(x["ov_ref"])), default=math.nan)
                                for n in sorted({x["N"] for x in out})},
        "min_gap_E_tableV_g": min((v[0] for v in iso.values() if not math.isnan(v[0])), default=math.nan),
        "energy_match_tol_E": 1e-9, "min_gap_Delta_tableV_g": min(gapD), "tol_Delta_range": [min(tolD), max(tolD)],
        "upper_gap_unresolved": {f"{t}@{g}": v[2] for (t, g), v in iso.items() if v[2]}}
md += ["## 摘要", "", "```", json.dumps(summ, indent=1, ensure_ascii=False), "```"]
open(os.path.join(OUT, "idc_summary.md"), "w", encoding="utf-8").write("\n".join(md))
json.dump(summ, open(os.path.join(OUT, "idc_summary.json"), "w"), indent=1)
print(json.dumps(summ, indent=1, ensure_ascii=False))
