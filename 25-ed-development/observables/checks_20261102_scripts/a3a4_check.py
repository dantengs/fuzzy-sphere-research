"""Read-only check whether audit defects A3 / A4 were ever triggered in production (cluster, /nfs/work/researcher).

A3: an ope3 half window (half/blocks/L*/eig.ckpt) replaced in the same output directory leaves
    eig.ckpt.stale.<t>; edges built before the replacement would then be reused.  Report every stale entry and,
    where both still exist, whether each half edge was written after the windows it uses.
A4: a stage finished before one of its upstream stages (manifest.toml 'finished' timestamps).
"""
import os, re, sys, time


def read_manifest(path):
    """Minimal TOML reader for the fields used here (Python 3.9 on the cluster has no tomllib)."""
    out = {"stages": {}, "invocations": []}; sec = None
    for line in open(path, errors="replace"):
        s = line.strip()
        m = re.match(r"^\[\[?([^\]]+)\]\]?$", s)
        if m:
            name = m.group(1)
            if s.startswith("[[") and name == "invocations": out["invocations"].append({}); sec = None
            elif name.startswith("stages."): sec = out["stages"].setdefault(name.split(".", 1)[1].strip('"'), {})
            else: sec = None
            continue
        m = re.match(r'^(status|finished)\s*=\s*"?([^"]*)"?\s*$', s)
        if m and sec is not None: sec[m.group(1)] = m.group(2)
    return out

ROOT = "/nfs/work/researcher"
SEARCH = [ROOT + "/Tcc_v0.0.1_20261011/results", ROOT + "/review", ROOT + "/Tcc_XY_Missing_20261017", ROOT + "/Tcc_XY_Lean_20261028"]
ORDER = ["basis", "tune", "spectrum", "targets", "kk", "ope", "summary"]

ope3_dirs, manifests = [], []
for base in SEARCH:
    for r, ds, fs in os.walk(base):
        if "ope3.toml" in fs or "ope3_half_only.toml" in fs or os.path.basename(r) == "half" and "blocks" in ds:
            ope3_dirs.append(r if os.path.basename(r) != "half" else os.path.dirname(r))
        if "manifest.toml" in fs and "stages" in open(os.path.join(r, "manifest.toml"), errors="replace").read():
            manifests.append(os.path.join(r, "manifest.toml"))
        ds[:] = [d for d in ds if not d.endswith(".ckpt") and ".stale" not in d and d != "attempts"]
ope3_dirs = sorted(set(ope3_dirs))

print("== A3: ope3 directories", len(ope3_dirs))
stale_total = 0; late_total = 0; checked_edges = 0
for od in ope3_dirs:
    hd = os.path.join(od, "half")
    stale = []
    for r, ds, fs in os.walk(od):
        for x in ds + fs:
            if ".stale." in x: stale.append(os.path.relpath(os.path.join(r, x), od))
    stale_total += len(stale)
    # eig windows and half edges still present: compare mtimes (sha256.txt is written at save time)
    eig_t = {}
    bdir = os.path.join(hd, "blocks")
    if os.path.isdir(bdir):
        for L in os.listdir(bdir):
            s = os.path.join(bdir, L, "eig.ckpt", "sha256.txt")
            if os.path.exists(s): eig_t[L] = os.path.getmtime(s)
    late = []
    edir = os.path.join(hd, "edges")
    if os.path.isdir(edir):
        for e in os.listdir(edir):
            m = re.match(r"half_gamma2_r(\d+)_(phi|rev)_L(\d+)\.ckpt$", e)
            s = os.path.join(edir, e, "sha256.txt")
            if not m or not os.path.exists(s): continue
            L = "L" + m.group(3); te = os.path.getmtime(s)
            for w in ("L0", L):
                if w in eig_t:
                    checked_edges += 1
                    if te < eig_t[w]: late.append((e, w))
    late_total += len(late)
    print(f"  {os.path.relpath(od, ROOT)}: half windows present {sorted(eig_t)}; stale entries {len(stale)}; "
          f"edges older than their windows {len(late)}" + (f" {stale[:6]}" if stale else "") + (f" {late[:4]}" if late else ""))
print(f"A3 summary: stale entries {stale_total}; edge-vs-window comparisons {checked_edges}; edges older than a window {late_total}")

print("== A4: run manifests", len(manifests))
viol = 0
for mp in sorted(manifests):
    try:
        m = read_manifest(mp)
    except Exception as e:
        print("  unreadable", mp, e); continue
    st = m.get("stages", {})
    fin = {s: int(v["finished"]) for s, v in st.items() if isinstance(v, dict) and v.get("status") == "done" and str(v.get("finished", "")).isdigit()}
    bad = []
    for s in fin:
        for u in ORDER[:ORDER.index(s)] if s in ORDER else []:
            if u in fin and fin[u] > fin[s]: bad.append(f"{u}({time.strftime('%m-%d %H:%M', time.localtime(fin[u]))}) after {s}({time.strftime('%m-%d %H:%M', time.localtime(fin[s]))})")
    viol += bool(bad)
    inv = len(m.get("invocations", []))
    print(f"  {os.path.relpath(mp, ROOT)}: stages done {sorted(fin, key=ORDER.index)}; invocations {inv}" + (f"  ORDER: {bad}" if bad else ""))
print(f"A4 summary: manifests {len(manifests)}; with an upstream stage finished after a downstream stage: {viol}")
