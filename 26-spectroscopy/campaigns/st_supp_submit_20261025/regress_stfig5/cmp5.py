import csv, json, sys
d = sys.argv[1]; inp = sys.argv[2]
stj = {r["N"]: r for r in json.load(open(inp + r"\existing_STJ_g090.json", encoding="utf-8-sig"))["records"]}
f5 = {r["N"]: r for r in json.load(open(inp + r"\existing_Fig5_g090.json", encoding="utf-8-sig"))["records"]}
led = {}
for r in csv.DictReader(open(sys.argv[3], encoding="utf-8-sig")):
    led[(int(r["N"]), float(r["g_decimal"]), r["target"])] = float(r["existing_energy"]) if r["existing_energy"] else None
fig = {}
for r in csv.DictReader(open(inp + r"\fig3_existing_observables.csv", encoding="utf-8-sig")):
    fig[(int(r["N"]), float(r["g"]))] = r
tmap = {"E0": "E0", "S": "S", "T": "T_internal14", "J": "J", "curlJ": "curlJ", "stress": "stress_tensor"}
worst = 0
for f in ["rf5_N5", "rf5_N5_A0", "rf5_N7", "rf5_N8", "rf5_N9", "rf5_N10"]:
    for r in csv.DictReader(open(f"{d}/{f}.csv")):
        N, g = int(r["N"]), float(r["g"]); out = [f"{f}: N{N} g={g}"]
        for t, lt in tmap.items():
            if int(r[f"idx_{t}"]) == 0: continue
            ref = led.get((N, g, lt))
            if ref is not None:
                dv = abs(float(r[f"E_{t}"]) - ref); worst = max(worst, dv); out.append(f"d{t}={dv:.0e}")
        fr = fig.get((N, g))
        if fr:
            dv = abs(float(r["E_E0"]) - float(fr["E0"])); worst = max(worst, dv); out.append(f"dE0fig3={dv:.0e}")
            ephi = float(fr["E_phi"]); e0 = float(r["E_E0"])
            ej = float(r["E_J"]) if int(r["idx_J"]) else (led.get((N, g, "J")) or float("nan"))
            D = lambda e: 2 * (e - e0) / (ej - e0)
            dphi = D(ephi)
            ex = [f"Dphi={dphi:.4f}"]
            if int(r["idx_dphi"]): ex.append(f"Ddphi-Dphi={D(float(r['E_dphi']))-dphi:.4f}")
            if int(r["idx_ddphi"]): ex.append(f"Dddphi-Dphi={D(float(r['E_ddphi']))-dphi:.4f}")
            if int(r["idx_stress"]): ex.append(f"Dstress={D(float(r['E_stress'])):.4f}")
            if int(r["idx_curlJ"]): ex.append(f"DcurlJ={D(float(r['E_curlJ'])):.4f}")
            out += ex
        anyp = [t for t in ("S","T","J","curlJ","dphi","stress","ddphi") if int(r[f"idx_{t}"]) and r[f"anyP_idx_{t}"] != r[f"idx_{t}"]]
        out.append(f"parity-skips={anyp or 'none'} Hmax={float(r['Hres_max']):.0e} Pmax={float(r['Pres_max']):.0e} degen='{r['degenerate_targets']}' {r['status']}")
        print(" ".join(out))
print("worst |dE| vs existing ledger/Fig3:", worst)