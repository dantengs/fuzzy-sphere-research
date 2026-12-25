"""Reproduce v0.3.4 and compare the isolated 0.85 result branch with 0.90.

Run from the pipeline root. Original code, config and results are read only.
"""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BRANCH = ROOT / "results/weight_gate_085_20261025"
ORIGINAL = ROOT / "results/blind_v0.3.4_20261023"
CFG = ROOT / "config/blind_v5_weight085_20261025.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def dump(p, obj):
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")


def preflight():
    BRANCH.mkdir(exist_ok=False)
    m = json.loads((ORIGINAL / "MANIFEST.json").read_text())
    checks = {}
    for label, hashes, base in (("code", m["code"], ROOT),
                                ("original_outputs", m["outputs"], ORIGINAL),
                                ("inputs", m["input_files_sha256"], ROOT)):
        bad = [name for name, digest in hashes.items() if sha(base / name) != digest]
        checks[label] = {"checked": len(hashes), "mismatches": bad}
    old = json.loads((ROOT / "config/blind_v5.json").read_text())
    assert old == m["config"], "Original config differs from the frozen manifest"
    assert all(not v["mismatches"] for v in checks.values()), checks
    new = json.loads(json.dumps(old))
    new["run_id"] = "blind_v5_weight085_20261025"
    new["raw_class_weight"] = 0.85
    new["raw_class_rule"]["gate"] = 0.85
    assert not CFG.exists()
    dump(CFG, new)
    checks["config_changes"] = {
        "run_id": [old["run_id"], new["run_id"]],
        "raw_class_weight": [0.9, 0.85],
        "raw_class_rule.gate": [0.9, 0.85],
    }
    checks["note"] = "raw_class_weight is executable; raw_class_rule.gate is descriptive metadata. No other rule changes."
    checks["original_manifest_sha256"] = sha(ORIGINAL / "MANIFEST.json")
    # Keep a code snapshot beside the branch, with shared inputs pinned by SHA.
    for name in m["code"]:
        dst = BRANCH / "source_snapshot" / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes((ROOT / name).read_bytes())
    dump(BRANCH / "source_snapshot/config_090.json", old)
    dump(BRANCH / "source_snapshot/config_085.json", new)
    dump(BRANCH / "PREFLIGHT.json", checks)
    print(json.dumps(checks, ensure_ascii=False, indent=2))


def run(name, args):
    logfile = BRANCH / f"{name}.log"
    with logfile.open("w", encoding="utf-8") as log:
        result = subprocess.run([sys.executable, *args], cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    print(logfile.read_text(encoding="utf-8")[-6000:], flush=True)
    if result.returncode:
        raise RuntimeError(f"{name} failed ({result.returncode}); see {logfile}")


if __name__ == "__main__":
    action = sys.argv[1]
    if action == "preflight":
        preflight()
    elif action == "baseline":
        run("regression_kk", ["tests/test_regression_kk.py", "config/blind_v5.json"])
        run("units", ["tests/test_units.py"])
        run("baseline_090", ["-m", "blindpd.run", "config/blind_v5.json", str(BRANCH / "baseline_090")])
    elif action == "variant":
        run("blind_085", ["-m", "blindpd.run", str(CFG), str(BRANCH / "blind_085")])
    elif action == "unblind":
        run("unblind_085", ["-m", "blindpd.unblind", str(BRANCH / "blind_085"),
                            "../Nle10_corrected_release_20261019/inputs/paper/table_vi_paper_inventory.csv",
                            str(BRANCH / "unblind_085")])
    else:
        raise ValueError(action)
