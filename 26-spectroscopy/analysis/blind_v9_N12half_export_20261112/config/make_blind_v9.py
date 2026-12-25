"""Build blind_v9 config from blind_audit_v1.json: only stageB half sizes 5-12 and its input paths change.
Also assembles the combined half input store (N5-11 byte copies of the inputs used by blind_audit_v1, N12 from job
blindv9_N12half_export) and writes a sha256 manifest.  Run: python make_blind_v9.py [--store-only|--config-only]"""
import hashlib, json, pathlib, shutil, sys
A = pathlib.Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs")
STORE = A / "stageB_half_v9_20261112"
V1 = pathlib.Path(r"E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\blind\config\blind_audit_v1.json")
OUT = pathlib.Path(__file__).with_name("blind_v9_N12half.json")
OLD = dict(export=A / "stageB_export_20261021/exportB/half", rawtarget=A / "stageB_rawtarget_20261023/half",
           prod=A / "stageB_production_rows_20261023/half")

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def copytree_checked(src, dst):
    shutil.copytree(src, dst)
    for f in src.rglob("*"):
        if f.is_file() and sha(f) != sha(dst / f.relative_to(src)):
            raise SystemExit(f"copy mismatch {f}")

def store():
    for N in range(5, 12):
        for kind, src, dst in (("export", OLD["export"] / f"N{N}", STORE / f"exportB/half/N{N}"),
                               ("rawtarget", OLD["rawtarget"] / f"N{N}", STORE / f"rawtarget/half/N{N}"),
                               ("prod", OLD["prod"] / f"N{N}", STORE / f"production_rows/half/N{N}")):
            if not dst.exists():
                copytree_checked(src, dst)
    man = sorted(f"{sha(f)}  {f.relative_to(STORE).as_posix()}" for f in STORE.rglob("*") if f.is_file() and f.name != "SHA256SUMS")
    (STORE / "SHA256SUMS").write_text("\n".join(man) + "\n", encoding="utf-8")
    print("store files:", len(man), "N12 present:", (STORE / "exportB/half/N12/stageB_meta.json").exists())

def config():
    d = json.loads(V1.read_text(encoding="utf-8"))
    d["run_id"] = "blind_v9_N12half_20261112"
    d["status"] = ("blind_audit_v1 rules and inputs unchanged except the stageB half sector, which adds N12 from the "
                   "formal low-L Stage B job 7219 (v2.0.0 windows 5821 L0/L1 + 5824 L2 183 states; KK sources L0-1, OPE to L1). "
                   "Half inputs = stageB_half_v9_20261112 (N5-11 byte copies of the blind_audit_v1 half inputs). Code blindpd v0.5.1, frozen venv.")
    h = d["stageB"][0]; assert h["sector"] == "half"
    h["sizes"] = list(range(5, 13)); h["rawtarget_sizes"] = list(range(5, 13))
    h["export"] = str(STORE / "exportB/half")
    h["production_rows"] = str(STORE / "production_rows/half/N{N}/xy_blocks_raw.csv")
    h["rawtarget"] = str(STORE / "rawtarget/half/N{N}/export")
    d["window_policy_N12"] = d["window_policy_N12"].replace(
        "stageB half stays N5-11.",
        "stageB half adds N12 with KK sources L0-1 and raw windows L0-2 (N5-10: sources L0-3, raw L0-4; N11: sources L0-3); "
        "half-sector levels at L>=2 therefore have no N12 point. Same global Delta_max and frontier guard, no N-specific tuning.")
    assert "stageB half adds N12" in d["window_policy_N12"]
    OUT.write_text(json.dumps(d, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    print("config ->", OUT, sha(OUT))

if __name__ == "__main__":
    if "--config-only" not in sys.argv: store()
    if "--store-only" not in sys.argv: config()
