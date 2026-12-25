"""Print per-stage progress of a run directory (reads <out>/<target>/results.json).
    python scripts/progress.py OUT_DIR [REFERENCE.toml]"""
import json, os, sys
try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib
out = sys.argv[1]
ref = tomllib.load(open(sys.argv[2], "rb")) if len(sys.argv) > 2 else {}
for t in ("vacuum", "V", "T14", "S", "current", "stress"):
    p = os.path.join(out, t, "results.json")
    if not os.path.exists(p):
        print(f"{t:8s} -"); continue
    r = json.load(open(p))
    for s in r["stages"]:
        err = f"{s['energy_physical'] - ref[t]:+.2e}" if t in ref else ""
        print(f"{t:8s} M={s['bond_dim']:5d} E={s['energy_physical']:.10f} {err} dw={s['discarded_weight']:.1e} "
              f"L2={s['L2']:.1e} t={s['dmrg_seconds']:.0f}s sw={s['n_sweeps']} {r.get('status','')}")
