# t05b_analyze.py -- T05b identity verdict: g* anchoring against the frozen blind classification + overlap tracking.
#   python -X utf8 t05b_analyze.py RESULTS_DIR OVERLAP_DIR OUT_DIR
# RESULTS_DIR: results_*.csv of the T05b runs (any depth; g* rows have point_id ending in "_gstar") plus, for linking,
#              the stfig5 raw results (raw/).  OVERLAP_DIR: overlap_chain.jl CSVs.  Only this project's own numbers.
import csv, glob, os, sys, collections, json

RES, OVL, OUT = sys.argv[1:4]
BLIND = r"E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090\raw_levels_classified.csv"
LABEL = {"E0": ("s0_s0", 0, 0, 1), "S": ("s0_s0", 0, 0, 1), "T": ("s0_s0", 0, 5, 1), "J": ("s0_s1", 1, 3, 1),
         "curlJ": ("s0_s1", 1, 3, -1), "dphi": ("s0_s0", 1, 2, -1), "stress": ("s0_s0", 2, 0, 1), "ddphi": ("s0_s0", 2, 2, -1)}
EXPECT = {"S": ("primary", None), "T": ("primary", None), "J": ("primary", None), "stress": ("primary", None),
          "curlJ": ("descendant", "10|L1|P+1"), "dphi": ("descendant", "5|L0|P-1"), "ddphi": ("descendant", "5|L0|P-1")}
ETOL, OVMIN = 1e-7, 0.5
gk = lambda g: format(float(g), ".15g")

blind = collections.defaultdict(list)
for r in csv.DictReader(open(BLIND, encoding="utf-8")):
    blind[(int(r["N"]), r["block"], int(r["L"]), int(r["C2"]), int(r["P"]))].append(r)

# energies of every computed (N, g, target) node, per root
E = collections.defaultdict(dict)          # (N, g, t) -> {root: E}
gstar = {}
for f in glob.glob(os.path.join(RES, "**", "results_*.csv"), recursive=True):
    root = os.path.basename(os.path.dirname(f))
    for r in csv.DictReader(open(f, encoding="utf-8")):
        n, g = int(r["N"]), gk(r["g"])
        if r["point_id"].strip('"').endswith("_gstar"):
            gstar[n] = g
        for t in LABEL:
            if int(r[f"idx_{t}"]) > 0:
                E[(n, g, t)][root] = float(r[f"E_{t}"])

# ---- anchoring at g* -----------------------------------------------------------------------------------
anchor = {}
for (n, g, t), byroot in E.items():
    if gstar.get(n) != g or t == "E0":
        continue
    e = next(iter(byroot.values())); key = (n,) + LABEL[t]
    hits = [b for b in blind[key] if abs(float(b["energy"]) - e) <= ETOL]
    if not hits:   # blind keeps one representative per physical level (n_copies); it may sit in another block
        hits = [b for (bn, blk, L, c2, P), lst in blind.items() if (bn, L, c2, P) == (key[0],) + key[2:]
                for b in lst if abs(float(b["energy"]) - e) <= ETOL]
    if not hits:
        anchor[(n, t)] = dict(status="no_blind_match", cls="", parent="", blind_key="", dE="")
        continue
    b = min(hits, key=lambda b: abs(float(b["energy"]) - e)); cls = b["cls"]
    want, parent_pref = EXPECT[t]
    parent = b["parent_blind_name"] or b["parent_track"]
    ok = cls == want and (parent_pref is None or (parent or "").startswith(parent_pref))
    anchor[(n, t)] = dict(status="match_expected" if ok else "match_unexpected", cls=cls, parent=parent,
                          blind_key=b["phys_level_key"], dE=abs(float(b["energy"]) - e),
                          primary_blind_name=b["primary_blind_name"], w_primary=b["w_primary"])

# ---- overlap graph: nodes (N, t, g, root); edges = overlap >= OVMIN within a basis, or equal energy at equal g ------
adj = collections.defaultdict(set); edge_ov = {}
for f in glob.glob(os.path.join(OVL, "*.csv")):
    for r in csv.DictReader(open(f, encoding="utf-8")):
        if r["status"] != "ok":
            continue
        a = (int(r["N"]), r["target"], gk(r["g_from"]), r["root_from"]); b = (int(r["N"]), r["target"], gk(r["g_to"]), r["root_to"])
        ov = float(r["overlap"]); edge_ov[(a, b)] = edge_ov[(b, a)] = ov
        if ov >= OVMIN:
            adj[a].add(b); adj[b].add(a)
nodes = set(adj) | {(n, t, g, root) for (n, g, t), d in E.items() for root in d}
bykey = collections.defaultdict(list)
for nd in nodes:
    bykey[nd[:3]].append(nd)
for (n, t, g), lst in bykey.items():           # same state seen in two roots (different bases) at the same g
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            ea, eb = E[(n, g, t)].get(lst[i][3]), E[(n, g, t)].get(lst[j][3])
            if ea is not None and eb is not None and abs(ea - eb) <= 1e-9:
                adj[lst[i]].add(lst[j]); adj[lst[j]].add(lst[i]); edge_ov[(lst[i], lst[j])] = edge_ov[(lst[j], lst[i])] = 1.0

def component_with_min(start):
    """BFS from start; returns {node: (hops, min overlap on the path)}."""
    seen = {start: (0, 1.0)}; q = [start]
    while q:
        a = q.pop(0)
        for b in adj[a]:
            if b not in seen:
                seen[b] = (seen[a][0] + 1, min(seen[a][1], edge_ov.get((a, b), 1.0))); q.append(b)
    return seen

rows = []
for n in sorted({k[0] for k in E}):
    gs_ = sorted({k[1] for k in E if k[0] == n}, key=float)
    for t in LABEL:
        if t == "E0":
            continue
        starts = [nd for nd in nodes if nd[:3] == (n, t, gstar.get(n))]
        comp = {}
        for s in starts:
            comp.update(component_with_min(s))
        for g in gs_:
            here = [nd for nd in nodes if nd[:3] == (n, t, g)]
            if not here:
                continue
            reach = [comp[nd] for nd in here if nd in comp]
            a = anchor.get((n, t), {})
            tracked = bool(reach)
            if tracked and a.get("status") == "match_expected":
                verdict = "anchored_tracked"
            elif tracked:
                verdict = "tracked_only"
            else:
                verdict = "flagged"
            rows.append({"N": n, "target": t, "g": g, "verdict": verdict, "is_gstar": g == gstar.get(n),
                         "min_overlap_to_gstar": min((m for _, m in reach), default=""), "hops": min((h for h, _ in reach), default=""),
                         "anchor_status": a.get("status", "no_gstar_run"), "blind_cls": a.get("cls", ""),
                         "blind_parent": a.get("parent", ""), "blind_key": a.get("blind_key", "")})

os.makedirs(OUT, exist_ok=True)
with open(os.path.join(OUT, "identity_verdict.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
summ = {"anchors": {f"N{n}:{t}": v for (n, t), v in sorted(anchor.items())},
        "verdict_counts": collections.Counter(r["verdict"] for r in rows)}
json.dump(summ, open(os.path.join(OUT, "identity_summary.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=str)
for (n, t), v in sorted(anchor.items()):
    print(f"ANCHOR N{n} {t:6s} {v['status']:17s} cls={v['cls']:28s} parent={v['parent']:18s} key={v['blind_key']} dE={v['dE']}")
print("verdicts:", dict(summ["verdict_counts"]))
