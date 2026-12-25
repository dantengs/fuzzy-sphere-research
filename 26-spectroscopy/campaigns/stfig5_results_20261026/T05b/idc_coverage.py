# idc_coverage.py -- which Table V cells that lacked tracking now have a direct same-basis overlap with the g* state.
#   python -X utf8 idc_coverage.py IDC_OUT_DIR
# Criterion: |<v(g*)|v(g)>|^2 > 1/2.  Then among the orthogonal eigenstates at that g, v(g) has the uniquely dominant
# overlap with the KK-anchored g* vector.  Strong matching evidence; it does not prove the same conformal operator over the
# whole coupling interval, nor is it a KK check at that g.
import csv, sys, os, math, collections, json

rows = list(csv.DictReader(open(os.path.join(sys.argv[1], "idc_rows.csv"), encoding="utf-8")))
TV_G = [0.3, 0.7, 0.9, 1.0, 1.5, 3.0, 10.0]
UNTRACKED = {op: [0.3, 3.0, 10.0] for op in ("curlJ", "dphi", "stress", "ddphi")}
UNTRACKED.update({op: TV_G for op in ("phi", "dT", "dJ")})
get = {(int(r["N"]), r["op"], round(float(r["g"]), 9)): r for r in rows}
cov = collections.defaultdict(list); lines = []
for op, gl in UNTRACKED.items():
    for g in gl:
        for n in range(5, 13):
            r = get.get((n, op, round(g, 9)))
            ov = float(r["ov_ref"]) if r and r["ov_ref"] not in ("nan", "NaN", "") else math.nan
            cov[op, g].append((n, ov))
for (op, g), lst in cov.items():
    have = [(n, ov) for n, ov in lst if not math.isnan(ov)]
    ok = [n for n, ov in have if ov * ov > 0.5]
    lines.append({"op": op, "g": g, "N_with_overlap": " ".join(str(n) for n, _ in have),
                  "min_ov_ref": min((ov for _, ov in have), default=math.nan), "N_pass": " ".join(map(str, ok)),
                  "N_missing": " ".join(str(n) for n, ov in lst if math.isnan(ov))})
with open(os.path.join(sys.argv[1], "idc_coverage.csv"), "w", newline="", encoding="utf-8") as fo:
    w = csv.DictWriter(fo, fieldnames=list(lines[0])); w.writeheader(); w.writerows(lines)
for l in lines:
    print(f"{l['op']:6s} g={l['g']:<4} overlap at N=[{l['N_with_overlap']}] min={l['min_ov_ref']:.4f} pass=[{l['N_pass']}] missing=[{l['N_missing']}]")
tot = sum(len(v) for v in cov.values()); done = sum(1 for v in cov.values() for n, ov in v if not math.isnan(ov) and ov * ov > 0.5)
print(f"untracked cells (N5-12): {tot}, now covered by direct overlap^2>1/2: {done}")
