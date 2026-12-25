"""Collect our fuzzy-sphere OPE estimates per N, exactly as stored (no conversion).
Sources: dqcp-vst-mixing-data/fuzzy_sphere/raw/tcc_production/N??/Tcc_v0.0.1_20261011/results/
  ope3_*/N*/ope3_named.csv   (three-point coefficients)
  supp_*/N*/ope/ope.toml     (g, f_phi_phi_J)
Writes ../fs_native_by_N.csv and ../fs_native_extrapolations.csv.
Run: python -I extract_fs_native.py
"""
import csv, glob, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
RAW = r"E:/CodeXFiles/DQCP_vstmixing/dqcp-vst-mixing-data/fuzzy_sphere/raw/tcc_production"

FIELDS = [  # (column, ope3_named channel)
    ("phiphis_Gamma2", "phi_phi_S_Gamma2"),
    ("phiphis_Os", "phi_phi_S_Os"),
    ("phiphit_Gamma2", "phi_phi_T14_Gamma2"),
    ("phiphiT_canonical", "phi_phi_stress_canonical"),
    ("sss", "SSS"),
    ("stt_singlet_insertion", "STT_singlet_insertion"),
    ("stt_tensor_insertion", "STT_tensor_insertion"),
    ("ttt_trace", "TTT_trace"),
    ("ttt_isometric", "TTT_isometric"),
]


def toml_value(path, key):
    for line in open(path, encoding="utf-8"):
        m = re.match(r"\s*%s\s*=\s*(\S+)" % re.escape(key), line)
        if m:
            return float(m.group(1))
    return None


rows = []
for N in range(5, 13):
    base = os.path.join(RAW, "N%02d" % N, "Tcc_v0.0.1_20261011", "results")
    named = sorted(f for f in glob.glob(base + "/ope3_*/N*/ope3_named.csv") if "snapshot" not in f)
    toml = sorted(glob.glob(base + "/supp_*/N*/ope/ope.toml"))
    assert len(named) == 1 and len(toml) == 1, (N, named, toml)
    vals = {r["channel"]: float(r["value"]) for r in csv.DictReader(open(named[0], encoding="utf-8"))}
    row = {"N": N, "g": toml_value(toml[0], "g")}
    for col, ch in FIELDS:
        row[col] = vals.get(ch)
    row["f_phiphiJ"] = toml_value(toml[0], "f_phi_phi_J")
    # t-insertion route for phi phi t: <phi|Q_G|phi>/|<T|Q_G|0>| from ope3_three_point.csv (raw, no CG);
    # f convention: x sqrt(5)/2 because (E_G)_22 = 4/sqrt(20) (same CG as the Gamma2 route)
    tp = os.path.join(os.path.dirname(named[0]), "ope3_three_point.csv")
    qg = [r for r in csv.DictReader(open(tp, encoding="utf-8"))
          if r["basis"] == "raw" and r["insertion"] == "Q_G" and r["C2_ket"] == "2" and r["C2_bra"] == "2"
          and r["ket"] == r["bra"] and float(r["Delta_ket"]) < 0.7]
    assert len(qg) == 1, (N, len(qg))
    row["phiphit_Qg_ratio_noCG"] = float(qg[0]["value"])
    row["phiphit_Qg"] = float(qg[0]["value"]) * 5 ** 0.5 / 2
    row["phiphiT_fH_half"] = row["phiphiT_canonical"] / 2 if row["phiphiT_canonical"] else None
    row["src_ope3_named"] = os.path.relpath(named[0], RAW).replace("\\", "/")
    row["src_ope_toml"] = os.path.relpath(toml[0], RAW).replace("\\", "/")
    rows.append(row)

cols = ["N", "g", "phiphis_Gamma2", "phiphis_Os", "phiphit_Gamma2", "phiphit_Qg", "phiphit_Qg_ratio_noCG", "f_phiphiJ", "phiphiT_canonical",
        "phiphiT_fH_half", "sss", "stt_singlet_insertion", "stt_tensor_insertion", "ttt_trace",
        "ttt_isometric", "src_ope3_named", "src_ope_toml"]
with open(os.path.join(OUT, "fs_native_by_N.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    for r in rows:
        w.writerow({c: r[c] for c in cols})


def fit(Ns, ys):  # y = a + b/N, least squares; returns a
    xs = [1 / n for n in Ns]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return my - b * mx


with open(os.path.join(OUT, "fs_native_extrapolations.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["quantity", "fit", "N_range", "value_at_N_inf"])
    for q in ["phiphis_Gamma2", "phiphis_Os", "phiphit_Gamma2", "phiphit_Qg", "f_phiphiJ", "phiphiT_canonical"]:
        for lo, hi in [(5, 10), (6, 10), (6, 12), (8, 12)]:
            sel = [r for r in rows if lo <= r["N"] <= hi and r[q] is not None]
            w.writerow([q, "a+b/N", "%d-%d" % (lo, hi), "%.6f" % fit([r["N"] for r in sel], [r[q] for r in sel])])

for r in rows:
    print(r["N"], r["g"], *["%.6f" % r[c] if r[c] is not None else "-" for c in cols[2:8]])
