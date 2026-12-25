# tableV_merge.py -- assemble Table V (N6-12 x 7 couplings x 6 panels = 294 cells) from the Table V supplement,
# the stfig5 merged table, the T05b N6 re-solve, Fig.3 phi and the curlJ values extracted from saved B windows.
#   python -X utf8 tableV_merge.py
# Delta_X = 2 (E_X - E0)/(E_J - E0) with E0, E_J of the same (N, g) from stfig5 (cross-checked against every new E0).
# Panels: a Delta_stress; b Delta_dphi - Delta_phi; c Delta_ddphi - Delta_phi; d Delta_curlJ; e Delta_dJ; f Delta_dT - Delta_T.
# Identities: lowest state of each (sector, C2, P_phys) label (spectrum matching, not KK-certified).  No literature numbers.
import csv, glob, os, json, collections

HERE = os.path.dirname(os.path.abspath(__file__)); RAW = os.path.join(HERE, "results_raw")
WIDE = os.path.join(os.path.dirname(HERE), "stfig5_wide.csv")
NS = [5, 6, 7, 8, 9, 10, 11, 12]               # N5 column added 2026-10-27 (tv2_xeon 5681)
GS = ["0.3", "0.7", "0.9", "1", "1.5", "3", "10"]
gk = lambda g: format(float(g), ".12g")
num = lambda x: float(x) if x not in ("", None) else None

wide = {(int(r["N"]), gk(r["g"])): r for r in csv.DictReader(open(WIDE, encoding="utf-8"))}
new = collections.defaultdict(dict)          # (N, g) -> op -> (E, source, P, Pres)
checks = {"E0_new_vs_wide": [], "E0J_curl_vs_wide": [], "missing": [], "dup": []}

def take(f, label):
    for r in csv.DictReader(open(f, encoding="utf-8")):
        if r["status"].strip('"') != "ok":
            raise SystemExit(f"non-ok row in {f}: {r['point_id']}")
        k = (int(r["N"]), gk(r["g"]))
        if k in wide:
            checks["E0_new_vs_wide"].append(abs(float(r["E_E0"]) - float(wide[k]["E_E0"])))
        for op in ("phi", "dT", "dJ", "dphi", "stress", "ddphi", "curlJ"):
            if f"idx_{op}" in r and int(r[f"idx_{op}"]) > 0:
                if op in new[k]:
                    checks["dup"].append([k, op]); continue
                new[k][op] = (float(r[f"E_{op}"]), label, int(r[f"P_{op}"]), float(r[f"Pres_{op}"]))

for f in sorted(glob.glob(os.path.join(RAW, "N*", "results_*.csv"))):
    take(f, "tableV:" + os.path.relpath(f, RAW).replace("\\", "/"))
# extract/partial_N12_*.csv were interim snapshots; the final results_*.csv now contain every N12 point.
t05b_n6 = {}
for f in glob.glob(os.path.join(RAW, "T05b_N6", "results_*.csv")):
    for r in csv.DictReader(open(f, encoding="utf-8")):
        t05b_n6[gk(r["g"])] = r
curl = {}
for r in csv.DictReader(open(os.path.join(RAW, "extract", "curlJ_outer_from_windows.csv"), encoding="utf-8")):
    k = (int(r["N"]), gk(r["g"])); curl[k] = float(r["E_curlJ"])
    w = wide[k]; checks["E0J_curl_vs_wide"].append(max(abs(float(r["E0_same_ckpt"]) - float(w["E_E0"])),
                                                       abs(float(r["EJ_same_ckpt"]) - float(w["E_J"]))))

def energy(n, g, op):
    """(E, source) by priority: Table V new > T05b N6 re-solve (inner) > curlJ window extraction > stfig5 merged."""
    k = (n, gk(g))
    if op in new.get(k, {}):
        return new[k][op][0], new[k][op][1]
    if n == 6 and gk(g) in t05b_n6 and op in ("stress", "dphi", "ddphi", "curlJ", "T"):
        r = t05b_n6[gk(g)]
        if int(r[f"idx_{op}"]) > 0:
            return float(r[f"E_{op}"]), "T05b:N6/results_5649.csv"
    if op == "curlJ" and k in curl:
        return curl[k], "window:curlJ_outer_from_windows.csv"
    w = wide.get(k, {}); e = num(w.get(f"E_{op}"))
    return (e, "stfig5:" + w.get(f"src_{op}", "")) if e is not None else (None, "")

panels = {"a": ("Delta_stress", ["stress"]), "b": ("Delta_dphi - Delta_phi", ["dphi", "phi"]),
          "c": ("Delta_ddphi - Delta_phi", ["ddphi", "phi"]), "d": ("Delta_curlJ", ["curlJ"]),
          "e": ("Delta_dJ", ["dJ"]), "f": ("Delta_dT - Delta_T", ["dT", "T"])}
cells = []
for p, (name, ops) in panels.items():
    for n in NS:
        for g in GS:
            w = wide[(n, gk(g))]; e0, ej = float(w["E_E0"]), float(w["E_J"]); assert ej > e0
            D = lambda e: 2 * (e - e0) / (ej - e0)
            es = [energy(n, g, op) for op in ops]
            if any(e is None for e, _ in es):
                checks["missing"].append([p, n, g, [op for op, (e, _) in zip(ops, es) if e is None]])
                val = None
            else:
                val = D(es[0][0]) - (D(es[1][0]) if len(es) > 1 else 0.0)
            cells.append({"panel": p, "quantity": name, "N": n, "g": g, "value": "" if val is None else f"{val:.6f}",
                          "sources": " | ".join(f"{op}<-{s}" for op, (e, s) in zip(ops, es))})

with open(os.path.join(HERE, "tableV_cells.csv"), "w", newline="", encoding="utf-8") as f:
    wr = csv.DictWriter(f, fieldnames=list(cells[0])); wr.writeheader(); wr.writerows(cells)
md = ["# 表 V（本项目数据，N5–12；按量子数最低态，未经 KK 认证）", "",
      "Δ_X = 2(E_X − E0)/(E_J − E0)。空格“—”表示仍在计算。来源逐格见 tableV_cells.csv。", ""]
for p, (name, _) in panels.items():
    md += [f"## {p}. {name}", "", "| g | " + " | ".join(f"N{n}" for n in NS) + " |", "|---|" + "---|" * len(NS)]
    for g in GS:
        row = [next(c["value"] for c in cells if c["panel"] == p and c["N"] == n and c["g"] == g) or "—" for n in NS]
        md.append(f"| {g} | " + " | ".join(f"{float(v):.3f}" if v != "—" else v for v in row) + " |")
    md.append("")
open(os.path.join(HERE, "tableV_panels.md"), "w", encoding="utf-8").write("\n".join(md))
summ = {"cells": len(cells), "filled": sum(1 for c in cells if c["value"]), "missing": checks["missing"], "dup_new": checks["dup"],
        "max_E0_new_vs_wide": max(checks["E0_new_vs_wide"]), "n_E0_checks": len(checks["E0_new_vs_wide"]),
        "max_E0J_curl_vs_wide": max(checks["E0J_curl_vs_wide"]),
        "new_parity": dict(collections.Counter(f"{op}:P={v[2]}" for k in new for op, v in new[k].items())),
        "max_new_Pres": max(v[3] for k in new for v in new[k].values())}
json.dump(summ, open(os.path.join(HERE, "tableV_checks.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=str)
print(json.dumps(summ, indent=1, ensure_ascii=False, default=str))
