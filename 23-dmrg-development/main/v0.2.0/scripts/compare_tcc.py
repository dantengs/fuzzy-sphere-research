"""Compare finished targets with the Tcc spectrum.  python scripts/compare_tcc.py RESULTS_DIR N [REF_TOML]"""
import json, os, sys
try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib
R, N = sys.argv[1], sys.argv[2]
ref = tomllib.load(open(sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(__file__), "..", "references", "tcc_spectrum_gstar.toml"), "rb"))[f"N{N}"]
alpha = 2.0 / (ref["J"] - ref["vacuum"])
MAP = dict(vacuum="vacuum", phi00="phi", V="phi", T00="T", T14="T", current="J", S="S", stress="stress", stress00="stress")
print(f"N={N} g={ref['g']} alpha={alpha:.10f}")
print(f"{'target':9s} {'M':>6s} {'E':>16s} {'E-E_Tcc':>10s} {'Delta':>9s} {'Delta_Tcc':>9s} {'t_dmrg[s]':>9s} {'L2':>8s} {'C2':>8s}")
for t, k in MAP.items():
    f = os.path.join(R, t, "results.json")
    if not os.path.exists(f):
        continue
    r = json.load(open(f)); s = r["stages"][-1]
    E = s["energy_physical"]
    tot = sum(x["dmrg_seconds"] for x in r["stages"])
    print(f"{t:9s} {s['bond_dim']:6d} {E:16.10f} {E - ref[k]:+10.2e} {alpha * (E - ref['vacuum']):9.5f} "
          f"{alpha * (ref[k] - ref['vacuum']):9.5f} {tot:9.0f} {s['L2']:8.1e} {s['C2']:8.4f}"
          + ("" if r.get("status") == "computed" else "  (running)"))
