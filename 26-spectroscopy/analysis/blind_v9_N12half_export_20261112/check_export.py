"""Post-checks of the 7289 export: (a) smoke N8 (lean v2) vs the old N8 export used by blind_audit_v1;
(b) N12 export internal consistency vs the 7219 outputs pulled earlier."""
import hashlib, json, pathlib, numpy as np, csv
H = pathlib.Path(__file__).parent
OLD8 = pathlib.Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\stageB_export_20261021\exportB\half\N8")
NEW8 = H / "download_7289/extract/smoke_N8/exportB_half_N8"
N12 = H / "download_7289/extract/exportB/half/N12"
RT12 = H / "download_7289/extract/rawtarget/half/N12/export"
O7219 = pathlib.Path(r"E:\CCFiles\fuzzy sphere\DQCP\stageB_N12_half_kkope_7219_20261112\outputs")
def meta(d): return json.loads((d / "stageB_meta.json").read_text(encoding="utf-8"))
def f64(d, rel): return np.fromfile(d / rel, dtype="<f8")
a, b = meta(OLD8), meta(NEW8)
print("(a) smoke N8 vs old N8 export")
print("  windows", sorted(a["windows"]) == sorted(b["windows"]), "kk_edges", len(a["kk_edges"]), len(b["kk_edges"]),
      "ope_edges", len(a["ope_edges"]), len(b["ope_edges"]))
wd = max(float(np.max(np.abs(np.array(a["windows"][k]["energy"]) - np.array(b["windows"][k]["energy"])))) for k in a["windows"])
cd = max(float(np.max(np.abs(np.array(a["windows"][k]["c2"]) - np.array(b["windows"][k]["c2"])))) for k in a["windows"])
pd_ = max(int(np.sum(np.array(a["windows"][k]["pseg"]) != np.array(b["windows"][k]["pseg"]))) for k in a["windows"])
print(f"  window max|dE|={wd:.2e} max|dC2|={cd:.2e} pseg mismatches={pd_}")
def cmp_edges(ea, eb, da, db, tag):
    ia = {e["name"]: e for e in ea}; worst = 0.0; same = 0
    for e in eb:
        if e["name"] not in ia: print("  only new:", tag, e["name"]); continue
        x, y = f64(da, ia[e["name"]]["bin"]), f64(db, e["bin"])
        if x.shape != y.shape: print("  shape differs", e["name"]); continue
        same += ia[e["name"]]["bin_sha256"] == e["bin_sha256"]
        worst = max(worst, float(np.max(np.abs(x - y))) / max(float(np.max(np.abs(x))), 1e-300))
    print(f"  {tag}: {len(eb)} new edges, bitwise-equal {same}, worst rel diff {worst:.2e}")
cmp_edges(a["kk_edges"], b["kk_edges"], OLD8, NEW8, "kk")
cmp_edges(a["ope_edges"], b["ope_edges"], OLD8, NEW8, "ope")
md = 0.0
for L in a["kk_modes"]:
    for x, y in zip(a["kk_modes"][L]["modes"], b["kk_modes"][L]["modes"]):
        assert x["label"] == y["label"]; md = max(md, float(np.max(np.abs(np.array(x["coeff"]) - np.array(y["coeff"])))))
print(f"  kk modes labels equal, max|d coeff|={md:.2e}")
m = meta(N12)
print("(b) N12 export")
print("  windows", {k: v["n"] for k, v in m["windows"].items()}, "kk_edges", [e["name"] for e in m["kk_edges"]])
print("  ope_edges", [e["name"] for e in m["ope_edges"]], "kk_modes", {k: len(v["modes"]) for k, v in m["kk_modes"].items()})
for e in m["kk_edges"] + m["ope_edges"]:
    assert hashlib.sha256((N12 / e["bin"]).read_bytes()).hexdigest() == e["bin_sha256"], e["name"]
print("  all bin sha256 match meta")
spec = {(r["L"], r["raw_index"]): r for r in csv.DictReader(open(O7219 / "raw_spectrum_Lle2.csv", encoding="utf-8-sig"))}
dE = max(abs(float(spec[(k[1:], str(i + 1))]["energy"]) - E) for k, w in m["windows"].items() for i, E in enumerate(w["energy"]))
print(f"  window energies vs 7219 raw_spectrum: max|dE|={dE:.1e}")
print("  L2 independent_min_margin in export:", m["windows"]["L2"].get("independent_min_margin"))
rt = json.loads((RT12 / "rawtarget_meta.json").read_text(encoding="utf-8"))
print("  rawtarget edges", [(e["name"], e["nt"], e["ns"], f'{e["regression_projection_rel"]:.1e}') for e in rt["edges"]])
for e in rt["edges"]:
    assert hashlib.sha256((RT12 / e["bin"]).read_bytes()).hexdigest() == e["bin_sha256"], e["name"]
print("  rawtarget bin sha256 match meta")
p = H / "download_7289/extract/production_rows/half/N12/xy_blocks_raw.csv"
print("  production rows sha", hashlib.sha256(p.read_bytes()).hexdigest()[:16])
