"""Regression table: per output group, largest |magnitude| difference ref-vs-ref2 (production noise) and ref-vs-new.
  python summarize.py N [N ...] > table.md
"""
import json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
GROUPS = [
    ("spectrum, coverage (`summary.tsv` energies/Δ/C₂; residual columns excluded)", ["run/summary.tsv", "run/coverage.toml"]),
    ("KK projection (`projected_states`, `channel_coverage`, primaries)", ["run/kk/projected_states.csv", "run/kk/channel_coverage.csv", "run/physics_primaries.csv"]),
    ("pipeline OPE, physics report", ["run/ope/ope.toml", "run/ope/phi_phi_towers.csv", "run/physics_report.toml"]),
    ("ope3 (all tables)", None),
    ("parity (states, KK modes) and φφ-tower join", ["parity/parity.csv", "parity/parity_kk.csv", "ope3/ope3_phiphi_spin_parity.csv"]),
    ("full-Q integer sectors", ["fullq/N%d/xy_blocks_raw.csv"]),
    ("Stage B (½,½), spins 0–4", ["stageb_half/xy_blocks_raw.csv", "stageb_half/projected_catalog.csv", "stageb_half/kk_coverage.csv", "stageb_half/raw_current_control.toml"]),
    ("Stage B (1,1), spins 0–4", ["stageb_11/xy_blocks_raw.csv", "stageb_11/projected_catalog.csv", "stageb_11/kk_coverage.csv"]),
    ("Stage B (½,½), spins 0–3 (N11/N12 route)", ["stageb_half_L3/xy_blocks_raw.csv", "stageb_half_L3/projected_catalog.csv", "stageb_half_L3/kk_coverage.csv", "stageb_half_L3/raw_spectrum_Lle4.csv"]),
    ("raw targets (15 binary edges)", "bin"),
]
RESID = ("H_res", "C2_res", "residual", "max_residual", "rh", "rc")
def group_stats(d, N, files):
    if files is None: files = [k for k in d if k.startswith("ope3/") and k != "ope3/ope3_phiphi_spin_parity.csv"]
    elif files == "bin": files = [k for k in d if "/export/bin/" in k]
    else: files = [f % N if "%d" in f else f for f in files]
    mag, rel, rows, txt, flipcols, miss = 0.0, 0.0, 0, 0, set(), []
    for f in files:
        s = d.get(f)
        if s is None or "missing" in s: miss.append(f); continue
        w = s.get("worst")
        m = s["max_mag"]
        mag = max(mag, m); rel = max(rel, s["max_mag_rel"]); txt += s["text_diff"]
        r = s.get("rows"); rows += r[0] if isinstance(r, list) and r[0] == r[1] else 0
        flipcols |= set(s["flips"])
    return (mag, rel), rows, txt, sorted(flipcols), miss
out = []
for N in map(int, sys.argv[1:]):
    a = json.load(open(os.path.join(here, "compare_N%d_ref_ref2.json" % N)))
    b = json.load(open(os.path.join(here, "compare_N%d_ref_new.json" % N)))
    out.append("**N%d**\n\n| outputs | rows / values | production run twice: max abs. difference of magnitudes | production vs v0.3.0: same | text differences | sign flips (columns) |\n|---|---|---|---|---|---|" % N)
    for name, files in GROUPS:
        ma, ra, ta, fa, mia = group_stats(a, N, files); mb, rb, tb, fb, mib = group_stats(b, N, files)
        if mia or mib:
            out.append("| %s | missing: %s | | | | |" % (name, ", ".join(sorted(set(mia + mib))))); continue
        out.append("| %s | %d | %.1e (rel %.1e) | %.1e (rel %.1e) | %d / %d | %s |" % (name, rb, ma[0], ma[1], mb[0], mb[1], ta, tb, ", ".join(sorted(set(fa) | set(fb))) or "—"))
    out.append("")
print("\n".join(out))
