"""Pure-blind step 1 (local side): compare the SSD re-export and the cluster sha256 listing with the local copies.

python -X utf8 -B scripts/step1_compare.py <extracted re-export dir> <out csv>

Rules (fixed before the re-export was run):
  KK, fullQ OPE, stageB (full exporter): every exported file byte-identical to the local copy, same file set.
  Pre-registered exception (plan provenance section 3: 81 eig.ckpt are on HDD): in KK meta.json a block field
  eig_ckpt_sha may be null in the re-export only when the local value is listed in the HDD backup manifests
  (provenance/hdd_source_sha/*.sha256); after nulling exactly those fields the parsed JSON must be equal.
  stageB (no-window exporter, windows on HDD): parsed stageB_meta.json equal to the local one with its "windows" key
  removed; every bin byte-identical; same bin set.
  Production files that are not exports (parity, ope3, coverage_run, fullQ / stageB rows, raw-target edges, the N12
  blind_v9 stageB export, imagenorm): local sha256 == sha256 printed on the cluster.
  blind_v9 half library: local files == its SHA256SUMS.
Any other difference -> exit code 1 (stop).
"""
import csv, glob, hashlib, json, os, sys

AUD = r"E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101"
BPI = r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs"
V9 = os.path.join(BPI, "stageB_half_v9_20261112")
HDD = r"E:\CodeXFiles\fuzzy sphere计算事务\pure_blind_plan_20261102\provenance\hdd_source_sha"
LOCAL = dict(
    kk=lambda N: os.path.join(AUD, "blind", "inputs", "kk", f"N{N}"),
    ope=lambda N: os.path.join(AUD, "blind", "inputs", "ope", f"N{N}"),
    phys=lambda N: os.path.join(AUD, "blind", "inputs", "physics", f"N{N}"),
    fullq=lambda N: (os.path.join(AUD, "data", f"N{N:02d}", "authoritative", "cluster", "Tcc_XY_Missing_20261017", "fullQ", f"N{N}", "xy_blocks_raw.csv")
                     if N <= 11 else os.path.join(AUD, "blind", "inputs", "ope", "N12", "xy_blocks_raw.csv")),
    half=lambda N: os.path.join(V9, "exportB", "half", f"N{N}"),
    half_rows=lambda N: os.path.join(V9, "production_rows", "half", f"N{N}", "xy_blocks_raw.csv"),
    raw=lambda N: os.path.join(V9, "rawtarget", "half", f"N{N}", "export"),
    b11=lambda N: os.path.join(BPI, "stageB_export_20261021", "exportB", "11", f"N{N}"),
    b11_rows=lambda N: os.path.join(AUD, "data", f"N{N:02d}", "authoritative", "cluster", "Tcc_XY_Missing_20261017", "stageB", "11", f"N{N}", "xy_blocks_raw.csv"),
    imagenorm=os.path.join(BPI, "stageB_imagenorm_20261022", "imgnorm_v2.csv"),
)
SIZES = range(5, 13)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def files(d, skip=()):
    out = {}
    for r, _, fs in os.walk(d):
        for f in fs:
            rel = os.path.relpath(os.path.join(r, f), d).replace(os.sep, "/")
            if rel not in skip:
                out[rel] = os.path.join(r, f)
    return out


ROWS = []


def row(item, N, n_files, ok, note=""):
    ROWS.append(dict(item=item, N=N, files=n_files, identical=bool(ok), note=note))
    print(("OK   " if ok else "FAIL ") + f"{item} N{N}: {n_files} files {note}", flush=True)


def tree_equal(item, N, new, old, only=None, skip_old=()):
    a, b = files(new), files(old, skip_old)
    if only is not None:
        b = {k: v for k, v in b.items() if only(k)}
    if set(a) != set(b):
        row(item, N, len(a), False, f"file sets differ: only_new={sorted(set(a) - set(b))[:5]} only_local={sorted(set(b) - set(a))[:5]}")
        return
    bad = [k for k in a if sha(a[k]) != sha(b[k])]
    row(item, N, len(a), not bad, f"differing={bad[:5]}" if bad else "byte-identical")
    return bad


def main(reexp, out_csv):
    hdd = set()
    for p in glob.glob(os.path.join(HDD, "*.sha256")):
        for line in open(p, encoding="utf-8"):
            if line.strip():
                hdd.add(line.split()[0])
    # ---- KK
    for N in SIZES:
        new, old = os.path.join(reexp, "kk", f"N{N}"), LOCAL["kk"](N)
        bad = tree_equal("kk_export", N, new, old)
        if bad == ["meta.json"]:
            ROWS.pop()
            a = json.load(open(os.path.join(new, "meta.json"))); b = json.load(open(os.path.join(old, "meta.json")))
            nulled = []
            for k, blk in b["blocks"].items():
                if a["blocks"].get(k, {}).get("eig_ckpt_sha") is None and blk.get("eig_ckpt_sha") is not None:
                    if blk["eig_ckpt_sha"] not in hdd:
                        row("kk_export", N, len(files(new)), False, f"eig_ckpt_sha of {k} null on SSD and not in the HDD manifests")
                        break
                    nulled.append(k); blk["eig_ckpt_sha"] = None
            else:
                ok = a == b
                row("kk_export", N, len(files(new)), ok,
                    (f"bins byte-identical; meta.json equal after the pre-registered eig.ckpt exception ({len(nulled)} blocks archived to HDD, "
                     f"all local SHAs found in the HDD manifests)") if ok else "meta.json differs beyond the eig.ckpt exception")
    # ---- fullQ OPE edges
    for N in SIZES:
        tree_equal("fullQ_ope_export", N, os.path.join(reexp, "ope", f"N{N}"), LOCAL["ope"](N),
                   only=lambda k: k == "ope_meta.json" or k.startswith("ope_edges/"))
    # ---- stageB
    full = {("half", 5), ("half", 6), ("11", 5), ("11", 6)}
    for sec, Ns, loc in (("half", range(5, 12), LOCAL["half"]), ("11", range(5, 8), LOCAL["b11"])):
        for N in Ns:
            new, old = os.path.join(reexp, "stageB", sec, f"N{N}"), loc(N)
            if (sec, N) in full:
                tree_equal(f"stageB_{sec}_export_full", N, new, old, only=lambda k: k == "stageB_meta.json" or k.startswith("bin/"))
                continue
            a, b = files(new), {k: v for k, v in files(old).items() if k == "stageB_meta.json" or k.startswith("bin/")}
            ma = json.load(open(a["stageB_meta.json"])); mb = json.load(open(b["stageB_meta.json"])); mb.pop("windows", None)
            binsa = {k for k in a if k.startswith("bin/")}; binsb = {k for k in b if k.startswith("bin/")}
            badb = [k for k in binsa & binsb if sha(a[k]) != sha(b[k])]
            ok = ma == mb and binsa == binsb and not badb and "windows" not in ma
            row(f"stageB_{sec}_export_nowindow", N, len(a), ok,
                "bins byte-identical; meta equal except windows (not read, on HDD)" if ok else
                f"meta_equal={ma == mb} binset_equal={binsa == binsb} differing_bins={badb[:5]}")
    # ---- file-level sha against the cluster listing
    cl = {}
    for line in open(os.path.join(reexp, "cluster_sha256.txt"), encoding="utf-8"):
        h, p = line.rstrip("\n").split("  ", 1)
        cl[p] = h
    R = "/nfs/work/researcher/Tcc_v0.0.1_20261011/results"; X = "/nfs/work/researcher/Tcc_XY_Missing_20261017"
    pairs = []
    for N in SIZES:
        par, o3, cov = (("parity_20261016", "ope3_20261016", "supp_v027_20261016") if N <= 10 else ("parity_20261013", "ope3_20261012", "supp_v0116_20261012"))
        d = "N10_L4" if N == 10 else f"N{N}"          # amendment 1 (2026-11-12, user-approved): N10 directory name
        pairs += [("physics_parity", N, os.path.join(LOCAL["phys"](N), "parity.csv"), f"{R}/{par}/{d}/parity.csv"),
                  ("physics_ope3_toml", N, os.path.join(LOCAL["phys"](N), "ope3.toml"), f"{R}/{o3}/{d}/ope3.toml"),
                  ("physics_coverage_run", N, os.path.join(LOCAL["phys"](N), "coverage_run.toml"), f"{R}/{cov}/N{N}/coverage_run.toml"),
                  ("fullQ_rows", N, LOCAL["fullq"](N), f"{X}/fullQ/N{N}/xy_blocks_raw.csv" if N <= 11 else f"{R}/fullQ_mainchain_20261028/N12/xy_blocks_raw.csv"),
                  ("stageB_half_rows", N, LOCAL["half_rows"](N),
                   f"{X}/stageB/half/N{N}/xy_blocks_raw.csv" if N <= 10 else
                   (f"{X}/resource_changes/N11_L4raw_KK3_256c_20261020/output/xy_blocks_raw.csv" if N == 11 else
                    "/nfs/work/researcher/Tcc_XY_Lean_20261028/stageB/half/N12/xy_blocks_raw.csv"))]
    for N in range(5, 8):
        pairs.append(("stageB_11_rows", N, LOCAL["b11_rows"](N), f"{X}/stageB/11/N{N}/xy_blocks_raw.csv"))
    pairs.append(("imagenorm", 0, LOCAL["imagenorm"], "/nfs/work/researcher/Tcc_v0.0.1_20261011/review/a1_bound_20261022/imgnorm_v2.csv"))
    for item, N, lp, cp in pairs:
        ok = cp in cl and os.path.isfile(lp) and sha(lp) == cl[cp]
        row(item, N, 1, ok, "sha256 equal to the SSD file" if ok else f"local {sha(lp)[:12] if os.path.isfile(lp) else 'missing'} vs SSD {cl.get(cp, 'missing')[:12]}")
    for tag, loc, Ns in (("RAWTARGET", LOCAL["raw"], SIZES), ("V9EXPORT", LOCAL["half"], [12])):
        for N in Ns:
            pre = f"{tag}_N{N}/"
            c = {k[len(pre):]: v for k, v in cl.items() if k.startswith(pre)}
            l = files(loc(N))
            ok = set(c) == set(l) and all(sha(l[k]) == c[k] for k in c)
            row("rawtarget_half" if tag == "RAWTARGET" else "stageB_half_export_N12_v9", N, len(l), ok,
                "all files sha256-equal to the SSD output" if ok else f"file sets equal={set(c) == set(l)}")
    # ---- blind_v9 library self-check
    bad, n = [], 0
    for line in open(os.path.join(V9, "SHA256SUMS"), encoding="utf-8"):
        if not line.strip():
            continue
        h, p = line.rstrip("\n").split("  ", 1); n += 1
        if sha(os.path.join(V9, p)) != h:
            bad.append(p)
    row("v9_library_SHA256SUMS", 0, n, not bad, f"bad={bad[:3]}" if bad else "all listed files match")
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["item", "N", "files", "identical", "note"]); w.writeheader(); w.writerows(ROWS)
    nbad = sum(not r["identical"] for r in ROWS)
    print(f"STEP1 rows {len(ROWS)}, failures {nbad}")
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
