"""Independent byte-level review gate; no production imports or mutations."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FROZEN = ("physical_model.jl", "so5_c2_density_phase.jl", "ZhouGenerator.jl", "KKProjection.jl")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    old = ROOT / "reference/production/code"
    new = ROOT / "production/code"
    names = sorted({p.name for p in old.glob("*.jl")} | {p.name for p in new.glob("*.jl")})
    files = {}
    for name in names:
        before, after = old / name, new / name
        files[name] = dict(reference_sha256=sha(before) if before.exists() else None,
                           optimized_sha256=sha(after) if after.exists() else None)
        files[name]["unchanged"] = files[name]["reference_sha256"] == files[name]["optimized_sha256"]
    passed = all(files[name]["unchanged"] for name in FROZEN)
    return dict(status="pass" if passed else "FAIL", scope="byte identity only; numerical acceptance requires separate actual-run evidence",
                immutable_files=FROZEN, files=files, reviewer_sha256=sha(Path(__file__)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run()
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["status"] == "pass" else 1)
