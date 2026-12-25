"""Compare two chains of one N (e.g. ref vs ref2 = production code run twice, ref vs new = production vs v0.3.0).

  python compare.py N A B [out.json]        A, B in {ref, ref2, new}

CSV files are compared row by row in file order.  Numeric cells: |a - b| ("raw"), ||a| - |b|| ("mag") and the
number of sign flips (a = -b != 0) per column; text cells exactly.  Columns that only carry identities of code
or files (SHA, identity, paths, script/config digests, timings) are skipped and listed.  TOML files are
flattened and compared the same way; binary float64 exports element-wise.
An eigenvector's sign is arbitrary, so matrix elements may flip sign between processes (the frozen code is not
bitwise reproducible across processes, ledger B-lean 11-01); a flip anywhere else (P, energies, C2) is an error.
"""
import csv, json, math, os, struct, sys, tomllib, collections

N = int(sys.argv[1]); A_, B_ = sys.argv[2], sys.argv[3]; here = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(here, A_, "N%d" % N); W = os.path.join(here, B_, "N%d" % N)
SKIP = ("sha", "identity", "path", "source_run", "ope3_source", "code", "script", "config", "tree", "commit",
        "support_count", "time", "elapsed", "seconds", "wall", "rss", "exporter", "stagebdir", "stageb_dir", "variant", "tcc_version", "run_toml")
def skipcol(name):
    n = name.lower().replace(".", "_")
    return any(k in n for k in SKIP) or n in ("run", "version", "opts_cache", "cache") or n.endswith("_run") or n.endswith(".run")

def num(s):
    if isinstance(s, bool): return None
    try: return float(s)
    except (TypeError, ValueError): return None

def newstat():
    return {"max_raw": 0.0, "max_mag": 0.0, "max_mag_rel": 0.0, "worst": None, "flips": collections.Counter(),
            "text_diff": 0, "text_examples": [], "skipped": set()}

RESID = ("H_res", "C2_res", "residual", "max_residual", "max_H_residual", "max_C2_residual", "parity_residual", "orthogonality")
def cell(col, key, a, b, st):
    x, y = num(a), num(b)
    if x is not None and y is not None:
        if math.isnan(x) and math.isnan(y): return
        if any(r in col for r in RESID):        # residuals are noise diagnostics: tracked apart
            st["max_resid_diff"] = max(st.get("max_resid_diff", 0.0), abs(x - y)); return
        d = abs(x - y); m = abs(abs(x) - abs(y))
        if d > st["max_raw"]: st["max_raw"] = d
        if m > st["max_mag"]: st["max_mag"] = m; st["worst"] = (key, a, b)
        if m > 0 and abs(x) > 1e-6: st["max_mag_rel"] = max(st["max_mag_rel"], m / abs(x))   # relative only away from zero
        if x * y < 0 and m <= 1e-6 * max(1.0, abs(x)): st["flips"][col] += 1
    elif str(a) != str(b):
        st["text_diff"] += 1
        if len(st["text_examples"]) < 5: st["text_examples"].append((key, str(a)[:80], str(b)[:80]))

def cmp_csv(a, b):
    st = newstat(); sep = "\t" if a.endswith(".tsv") else ","
    A = list(csv.reader(open(a, newline=""), delimiter=sep)); B = list(csv.reader(open(b, newline=""), delimiter=sep))
    st["rows"] = (len(A) - 1, len(B) - 1)
    if A[0] != B[0]: st["header_diff"] = (A[0], B[0])
    ha, hb = A[0], B[0]; common = [h for h in ha if h in hb]
    st["skipped"] = {h for h in common if skipcol(h)}
    for i, (ra, rb) in enumerate(zip(A[1:], B[1:])):
        da = dict(zip(ha, ra)); db = dict(zip(hb, rb))
        for h in common:
            if h not in st["skipped"]: cell(h, "row%d.%s" % (i + 2, h), da[h], db[h], st)
    return st

def flat(d, p=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items(): out.update(flat(v, p + "." + k if p else k))
    elif isinstance(d, list):
        for i, v in enumerate(d): out.update(flat(v, "%s[%d]" % (p, i)))
    else:
        out[p] = d
    return out

def cmp_toml(a, b):
    st = newstat(); A = flat(tomllib.load(open(a, "rb"))); B = flat(tomllib.load(open(b, "rb")))
    st["keys_only_A"] = sorted(k for k in A if k not in B and not skipcol(k))
    st["keys_only_B"] = sorted(k for k in B if k not in A and not skipcol(k))
    for k in A:
        if k not in B: continue
        if skipcol(k): st["skipped"].add(k); continue
        cell(k.split("[")[0], k, A[k], B[k], st)
    return st

def cmp_bin(a, b):
    st = newstat(); x = open(a, "rb").read(); y = open(b, "rb").read(); st["rows"] = (len(x) // 8, len(y) // 8)
    for i, (u, v) in enumerate(zip(struct.iter_unpack("<d", x), struct.iter_unpack("<d", y))):
        cell("element", "elem%d" % i, u[0], v[0], st)
    return st

def loc(root, chain, rel):
    """Paths that differ by layout between the production scripts (ref) and v0.3.0 (new)."""
    if chain == "new":
        rel = rel.replace("fullq/N%d/" % N, "fullq/").replace("rawtarget_half/", "stageb_half/rawtarget/")
    return os.path.join(root, rel)

PAIRS = ["run/summary.tsv", "run/coverage.toml", "run/physics_report.toml", "run/physics_primaries.csv",
         "run/kk/projected_states.csv", "run/kk/channel_coverage.csv", "run/ope/ope.toml", "run/ope/phi_phi_towers.csv",
         "ope3/ope3.toml", "parity/parity.csv", "parity/parity_kk.csv", "parity/parity_summary.toml",
         "fullq/N%d/xy_blocks_raw.csv" % N,
         "stageb_half/xy_blocks_raw.csv", "stageb_half/projected_catalog.csv", "stageb_half/kk_coverage.csv",
         "stageb_half/raw_current_control.toml", "stageb_half/stageB_manifest.toml",
         "stageb_11/xy_blocks_raw.csv", "stageb_11/projected_catalog.csv", "stageb_11/kk_coverage.csv",
         "rawtarget_half/rawtarget_manifest.toml",
         "stageb_half_L3/xy_blocks_raw.csv", "stageb_half_L3/projected_catalog.csv", "stageb_half_L3/kk_coverage.csv",
         "stageb_half_L3/raw_spectrum_Lle4.csv", "stageb_half_L3/raw_current_control.toml"]
if os.path.isdir(os.path.join(R, "ope3")):
    PAIRS += ["ope3/" + f for f in sorted(os.listdir(os.path.join(R, "ope3"))) if f.endswith(".csv")]
rb = os.path.join(R, "rawtarget_half", "export", "bin")
if os.path.isdir(rb): PAIRS += ["rawtarget_half/export/bin/" + f for f in sorted(os.listdir(rb))]

res = {}
for rel in PAIRS:
    pa = loc(R, A_, rel); pb = loc(W, B_, rel)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        res[rel] = {"missing": [p for p in (pa, pb) if not os.path.exists(p)]}
        print("%-52s MISSING %s" % (rel, "both" if not os.path.exists(pa) and not os.path.exists(pb) else res[rel]["missing"]))
        continue
    st = cmp_csv(pa, pb) if rel.endswith((".csv", ".tsv")) else cmp_toml(pa, pb) if rel.endswith(".toml") else cmp_bin(pa, pb)
    st["skipped"] = sorted(st["skipped"]); st["flips"] = dict(st["flips"]); res[rel] = st
    extra = "" if not st.get("keys_only_A") and not st.get("keys_only_B") else " keys_only=%s/%s" % (st.get("keys_only_A"), st.get("keys_only_B"))
    print("%-52s raw=%.1e mag=%.1e mag_rel=%.1e rows=%s text=%d flips=%s%s%s" % (rel, st["max_raw"], st["max_mag"], st["max_mag_rel"],
          st.get("rows", "-"), st["text_diff"], st["flips"] or "-", " HEADER_DIFF" if "header_diff" in st else "", extra))
out = sys.argv[4] if len(sys.argv) > 4 else os.path.join(here, "compare_N%d_%s_%s.json" % (N, A_, B_))
json.dump(res, open(out, "w"), indent=1, default=str)
print("COMPARE N=%d %s vs %s files=%d -> %s" % (N, A_, B_, len(PAIRS), out))
