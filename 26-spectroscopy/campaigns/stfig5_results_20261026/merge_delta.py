# merge_delta.py -- merge the stfig5 fixed-(N, g) energies with the reused energies and compute scaling dimensions.
#   python -X utf8 merge_delta.py
# Inputs (read-only):
#   raw/<root>/results_<tag>.csv   copied from cluster results/stfig5_20261025/<root>/ (N5..N11, N12_B, N12_L)
#   PLAN/02_existing_targets_do_not_recompute.csv   reused energies (merged_compute_plan_20261025_v2)
#   PLAN/inputs/fig3_existing_observables.csv       phi energies (Fig.3 runs; also an E0 cross-check)
# Outputs: stfig5_long.csv (one row per N, g, operator), stfig5_wide.csv (one row per N, g), checks.json
# Delta_X = 2 (E_X - E0) / (E_J - E0)  (current normalised to Delta_J = 2).  Identity of every state is the
# lowest state of its (sector, C2, P_phys) label: a candidate, not KK-certified.
import csv, glob, json, os, math, collections

HERE = os.path.dirname(os.path.abspath(__file__))
PLAN = r"E:\CodeXFiles\DQCP_vstmixing\merged_compute_plan_20261025_v2"
GRID = ["0.3", "0.4", "0.5", "0.6", "0.7", "0.8", "0.9", "1", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7",
        "1.8", "1.9", "2", "3", "10"]
SIZES = [5, 6, 7, 8, 9, 10, 11, 12]
OPS = ["E0", "S", "T", "J", "curlJ", "phi", "dphi", "stress", "ddphi"]
LEDGER_NAME = {"E0": "E0", "S": "S", "T_internal14": "T", "J": "J", "curlJ": "curlJ", "phi": "phi",
               "dphi_L1": "dphi", "stress_tensor": "stress", "ddphi_L2": "ddphi"}
SECTOR = {"E0": "s0_s0_L0 X+ C2=0", "S": "s0_s0_L0 X+ C2=0 P+ (above E0)", "T": "s0_s0_L0 X+ C2=5 P+",
          "J": "s0_s1_L1 C2=3 P+", "curlJ": "s0_s1_L1 C2=3 P-", "phi": "s0_s0_L0 X- C2=2 P-",
          "dphi": "s0_s0_L1 X- C2=2 P-", "stress": "s0_s0_L2 X+ C2=0 P+", "ddphi": "s0_s0_L2 X- C2=2 P-"}
gkey = lambda g: format(float(g), ".12g")

vals = collections.defaultdict(dict)        # (N, g) -> op -> dict(E, source, ...)
e0_aux = {}                                 # (N, g) -> auxiliary E0 (A0 vacuum reference)
checks = {"duplicate_new": [], "e0_aux_vs_reused": [], "e0_vs_fig3": [], "e0_B_vs_L": [], "missing": []}

# ---- new energies ---------------------------------------------------------------------------------------
for root in ["N5", "N7", "N8", "N9", "N10", "N11", "N12_B", "N12_L"]:
    for f in sorted(glob.glob(os.path.join(HERE, "raw", root, "results_*.csv"))):
        tag = os.path.basename(f)[8:-4]
        for r in csv.DictReader(open(f, encoding="utf-8")):
            assert r["status"].strip('"') == "ok", (f, r["point_id"])
            k = (int(r["N"]), gkey(r["g"]))
            for op in OPS:
                if op == "phi" or int(r[f"idx_{op}"]) == 0:
                    continue
                if op == "E0" and r["E0_role"].strip('"') != "target":
                    e0_aux.setdefault(k, []).append((float(r["E_E0"]), root)); continue
                rec = dict(E=float(r[f"E_{op}"]), source=f"new:{root}/{tag}", P_phys=int(r[f"P_{op}"]),
                           index=int(r[f"idx_{op}"]), H_res=float(r[f"Hres_{op}"]), C2_res=float(r[f"C2res_{op}"]),
                           P_res=float(r[f"Pres_{op}"]), status="computed; P_phys measured; identity = lowest of label")
                if op in vals[k]:
                    checks["duplicate_new"].append([k, op]); continue
                vals[k][op] = rec

# ---- reused energies (v2 ledger) -----------------------------------------------------------------------
for r in csv.DictReader(open(os.path.join(PLAN, "02_existing_targets_do_not_recompute.csv"), encoding="utf-8-sig")):
    k = (int(r["N"]), gkey(r["g_decimal"])); op = LEDGER_NAME[r["target"]]
    if op == "phi":
        continue                                  # phi taken from the Fig.3 table below (covers g = 0.3, 0.4 too)
    rec = dict(E=float(r["existing_energy"]), source="reuse:" + r["evidence_source"], P_phys="", index="",
               H_res="", C2_res="", P_res="", status="reused; " + r["evidence_status"])
    if op in vals[k]:
        if op == "E0":
            checks["e0_aux_vs_reused"].append([k, abs(vals[k][op]["E"] - rec["E"])])
        continue
    vals[k][op] = rec

# ---- phi energies and E0 cross-check from Fig.3 ------------------------------------------------------------
fig3 = {}
for r in csv.DictReader(open(os.path.join(PLAN, "inputs", "fig3_existing_observables.csv"), encoding="utf-8-sig")):
    fig3[(int(r["N"]), gkey(r["g"]))] = r
for k in list(vals) + [(n, gkey(g)) for n in SIZES for g in GRID]:
    r = fig3.get(k)
    if r is None or "phi" in vals[k]:
        continue
    vals[k]["phi"] = dict(E=float(r["E_phi"]), source="reuse:fig3_existing_observables.csv", P_phys=int(float(r["phi_P_phys"])),
                          index="", H_res=float(r["phi_H_res"]), C2_res=float(r["phi_C2_res"]), P_res="",
                          status="reused Fig.3 phi (lowest C2=2 of s0_s0_L0 X-, P_phys measured)")

# ---- consistency of E0 between sources -----------------------------------------------------------------
for k, lst in e0_aux.items():
    for e, root in lst:
        if "E0" in vals[k]:
            d = abs(e - vals[k]["E0"]["E"])
            (checks["e0_B_vs_L"] if root == "N12_L" else checks["e0_aux_vs_reused"]).append([k, d])
        else:   # only auxiliary E0 computed and nothing reused: keep it as E0
            vals[k]["E0"] = dict(E=e, source=f"new:{root} (auxiliary A0)", P_phys=1, index=1, H_res="", C2_res="",
                                 P_res="", status="computed auxiliary vacuum reference")
for k, v in vals.items():
    if k in fig3 and "E0" in v:
        checks["e0_vs_fig3"].append([k, abs(v["E0"]["E"] - float(fig3[k]["E0"]))])

# ---- Delta and outputs ---------------------------------------------------------------------------------
want = {g: (["E0", "S", "T", "J"] + (["curlJ", "phi", "dphi", "stress", "ddphi"] if g not in ("0.3", "0.4", "3", "10") else []))
        for g in GRID}
long_rows, wide_rows = [], []
for n in SIZES:
    for g in GRID:
        k = (n, gkey(g)); v = vals.get(k, {})
        for op in want[g]:
            if op not in v:
                checks["missing"].append([n, g, op])
        e0 = v.get("E0", {}).get("E"); ej = v.get("J", {}).get("E")
        w = {"N": n, "g": g}
        for op in OPS:
            if op not in v:
                w[f"E_{op}"] = ""; w[f"Delta_{op}"] = ""; w[f"src_{op}"] = ""; continue
            rec = v[op]
            d = 2 * (rec["E"] - e0) / (ej - e0) if (e0 is not None and ej is not None and op != "E0") else (0.0 if op == "E0" else "")
            w[f"E_{op}"] = rec["E"]; w[f"Delta_{op}"] = d; w[f"src_{op}"] = rec["source"]
            long_rows.append({"N": n, "g": g, "operator": op, "sector_label": SECTOR[op], "E": rec["E"], "Delta": d,
                              "source": rec["source"], "P_phys": rec["P_phys"], "window_index": rec["index"],
                              "H_res": rec["H_res"], "C2_res": rec["C2_res"], "P_res": rec["P_res"], "status": rec["status"]})
        if e0 is not None and ej is not None:
            assert ej > e0, k
        wide_rows.append(w)

with open(os.path.join(HERE, "stfig5_long.csv"), "w", newline="", encoding="utf-8") as f:
    wr = csv.DictWriter(f, fieldnames=list(long_rows[0])); wr.writeheader(); wr.writerows(long_rows)
with open(os.path.join(HERE, "stfig5_wide.csv"), "w", newline="", encoding="utf-8") as f:
    wr = csv.DictWriter(f, fieldnames=list(wide_rows[0])); wr.writeheader(); wr.writerows(wide_rows)

mx = lambda L: max((d for _, d in L), default=None)
summary = {"long_rows": len(long_rows), "points": len(wide_rows), "missing": checks["missing"],
           "duplicate_new": checks["duplicate_new"], "max_e0_B_vs_L": mx(checks["e0_B_vs_L"]),
           "n_e0_B_vs_L": len(checks["e0_B_vs_L"]), "max_e0_aux_vs_reused": mx(checks["e0_aux_vs_reused"]),
           "n_e0_aux_vs_reused": len(checks["e0_aux_vs_reused"]), "max_e0_vs_fig3": mx(checks["e0_vs_fig3"]),
           "n_e0_vs_fig3": len(checks["e0_vs_fig3"]),
           "sources": collections.Counter(r["source"].split("/")[0].split(":")[0] + ":" + r["source"].split(":")[1].split("/")[0]
                                          for r in long_rows)}
json.dump(summary, open(os.path.join(HERE, "checks.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=str)
print(json.dumps(summary, indent=1, ensure_ascii=False, default=str))
