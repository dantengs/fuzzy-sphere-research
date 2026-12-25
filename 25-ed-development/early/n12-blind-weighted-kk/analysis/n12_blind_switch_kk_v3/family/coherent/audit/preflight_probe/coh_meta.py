import json, sys
m = json.load(open(sys.argv[1] + "/inputs/kk/N12/meta.json", encoding="utf-8"))
print(m.keys()); print(m["calibration"].keys())
b = m["blocks"]
for k, v in sorted(b.items()):
    print(k, len(v["energy"]), list(v.keys()))
e = m["edges"][0]
print({k: (v if not isinstance(v, list) else f"list{len(v)}") for k, v in e.items()})
al = m["calibration"]["alpha"]; e0 = m["calibration"]["E0"]
src = {}
for x in m["edges"]:
    src[f"s{x['a']}_s{x['b']}_L{x['li']}"] = x["source_colsha"]
for e in m["edges"]:
    fr = None if e["target_frontier"] is None else round(al * (e["target_frontier"] - e0), 3)
    key = f"s{e['a']}_s{e['b']}_L{e['lf']}"
    g = src.get(key)
    shared = sum(1 for i, x in enumerate(e["target_colsha"]) if g and i < len(g) and x == g[i]) if g else None
    anyshared = sum(1 for x in e["target_colsha"] if g and x in g) if g else None
    print(e["key"], e["li"], "->", e["lf"], "nt", e["nt"], "ns", e["ns"], e["target_status"], "frontier", fr,
          "colsha same-pos:", shared, "any:", anyshared)
