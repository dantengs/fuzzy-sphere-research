"""Zero check: blind_v9 inputs with stageB half sizes 5-11 must reproduce gate090_v051 (blind_audit_v1, v0.5.1 code)
except run ids, paths and input hashes.  Compares every output file of run/, harden/, resolve/ and harden_config.json.
For files that are not byte-identical: CSVs are compared cell by cell (numeric |diff| and string mismatches);
JSON files are compared leaf by leaf and the differing keys are listed."""
import csv, hashlib, io, json, math, pathlib, sys
H = pathlib.Path(__file__).parent
REF = pathlib.Path(r"E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\blind\results\gate090_v051")
NEW = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else H / "runs/zero_check"
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()

def leaves(x, p=""):
    if isinstance(x, dict):
        for k, v in x.items(): yield from leaves(v, f"{p}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x): yield from leaves(v, f"{p}[{i}]")
    else:
        yield p, x

def cmp_csv(a, b):
    ra = list(csv.reader(io.StringIO(a.read_text(encoding="utf-8-sig"))))
    rb = list(csv.reader(io.StringIO(b.read_text(encoding="utf-8-sig"))))
    if len(ra) != len(rb) or ra[0] != rb[0]:
        return f"shape/header differ: {len(ra)}x{len(ra[0])} vs {len(rb)}x{len(rb[0])}"
    num, strs, cols = 0.0, 0, set()
    for x, y in zip(ra[1:], rb[1:]):
        for c, (u, v) in enumerate(zip(x, y)):
            if u == v: continue
            try:
                d = abs(float(u) - float(v)); num = max(num, d if not math.isnan(d) else 0.0)
            except ValueError:
                strs += 1
            cols.add(ra[0][c])
    return f"rows equal in number; max numeric |diff| {num:.2e}; string cells differ {strs}; columns {sorted(cols)}"

def cmp_json(a, b):
    la, lb = dict(leaves(json.loads(a.read_text(encoding="utf-8")))), dict(leaves(json.loads(b.read_text(encoding="utf-8"))))
    keys = sorted(k for k in set(la) | set(lb) if la.get(k) != lb.get(k))
    tops = sorted({k.split("[")[0].split(".")[1] if k.count(".") else k for k in keys})
    return f"{len(keys)} leaves differ, top-level keys: {tops[:12]}"

same, diff, missing = [], [], []
for f in sorted(p for p in REF.rglob("*") if p.is_file()):
    rel = f.relative_to(REF); g = NEW / rel
    if not g.exists():
        missing.append(str(rel)); continue
    if sha(f) == sha(g):
        same.append(str(rel)); continue
    info = cmp_csv(f, g) if f.suffix == ".csv" else cmp_json(f, g) if f.suffix == ".json" else "binary/text differs"
    diff.append((str(rel), info))
extra = sorted(str(p.relative_to(NEW)) for p in NEW.rglob("*") if p.is_file() and not (REF / p.relative_to(NEW)).exists())
print(f"reference files {len(same) + len(diff) + len(missing)}: byte-identical {len(same)}, differ {len(diff)}, missing {len(missing)}, extra {len(extra)}")
for r, i in diff: print(f"  DIFF {r}: {i}")
for r in missing: print(f"  MISSING {r}")
for r in extra: print(f"  EXTRA {r}")
