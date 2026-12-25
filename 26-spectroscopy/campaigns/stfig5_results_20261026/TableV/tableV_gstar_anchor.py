# tableV_gstar_anchor.py -- anchor the Table V operators new to this project (phi, dT, dJ) at each N's g*
# against the frozen blind classification (gate090 raw_levels_classified, KK-certified).  Same matching rule as
# t05b_analyze.py: same (N, block, L, C2, P_phys) and |dE| <= 1e-7.  Only this project's own numbers.
#   python -X utf8 tableV_gstar_anchor.py
import csv, glob, os, json, collections

HERE = os.path.dirname(os.path.abspath(__file__)); RAW = os.path.join(HERE, "results_raw", "gstar")
BLIND = r"E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090\raw_levels_classified.csv"
LABEL = {"phi": ("s0_s0", 0, 2, -1), "dT": ("s0_s0", 1, 5, 1), "dJ": ("s0_s1", 2, 3, 1)}
EXPECT = {"phi": ("primary", None), "dT": ("descendant", "14|L0|P+1"), "dJ": ("descendant", "10|L1|P+1")}
ETOL = 1e-7

blind = collections.defaultdict(list)
for r in csv.DictReader(open(BLIND, encoding="utf-8")):
    blind[(int(r["N"]), r["block"], int(r["L"]), int(r["C2"]), int(r["P"]))].append(r)

rows = []
for f in sorted(glob.glob(os.path.join(RAW, "*", "results_*.csv"))):
    for r in csv.DictReader(open(f, encoding="utf-8")):
        assert r["status"].strip('"') == "ok" and r["point_id"].strip('"').endswith("_gstar"), f
        n = int(r["N"])
        for t, lab in LABEL.items():
            if int(r[f"idx_{t}"]) <= 0:
                continue
            e = float(r[f"E_{t}"]); cand = blind[(n,) + lab]
            hits = [b for b in cand if abs(float(b["energy"]) - e) <= ETOL]
            near = min((abs(float(b["energy"]) - e) for b in cand), default=float("nan"))
            via = ""
            if not hits:   # blind keeps one representative per physical level (n_copies); it may sit in another block
                hits = [b for (bn, blk, L, c2, P), lst in blind.items() if (bn, L, c2, P) == (n,) + lab[1:]
                        for b in lst if abs(float(b["energy"]) - e) <= ETOL]
                via = "copy:" + hits[0]["block"] if hits else ""
            out = {"N": n, "op": t, "g_star": r["g"], "E": f"{e:.12f}", "Delta_new": r[f"Delta_{t}"],
                   "P": r[f"P_{t}"], "Pres": r[f"Pres_{t}"], "source": os.path.relpath(f, RAW).replace("\\", "/")}
            if not hits:
                out.update(status="no_blind_match", cls="", parent="", blind_key="", dE=f"{near:.3e}", w_primary="")
            else:
                b = min(hits, key=lambda b: abs(float(b["energy"]) - e))
                parent = b["parent_blind_name"] or b["parent_track"]
                want, pref = EXPECT[t]
                ok = b["cls"] == want and (pref is None or parent.startswith(pref))
                out.update(status=("match_expected" if ok else "match_unexpected") + (f"({via})" if via else ""), cls=b["cls"], parent=parent,
                           blind_key=b["phys_level_key"], dE=f"{abs(float(b['energy']) - e):.3e}", w_primary=b["w_primary"])
            rows.append(out)

rows.sort(key=lambda x: (x["op"], x["N"]))
with open(os.path.join(HERE, "tableV_gstar_anchor.csv"), "w", newline="", encoding="utf-8") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for x in rows:
    print(f"N{x['N']:<2} {x['op']:5s} {x['status']:17s} cls={x['cls']:11s} parent={x['parent']:16s} w_pri={x['w_primary'][:8]:8s} dE={x['dE']}")
summ = collections.Counter((x["op"], x["status"]) for x in rows)
print({f"{k[0]}:{k[1]}": v for k, v in sorted(summ.items())})
json.dump({f"{k[0]}:{k[1]}": v for k, v in sorted(summ.items())}, open(os.path.join(HERE, "tableV_gstar_anchor.json"), "w"), indent=1)
