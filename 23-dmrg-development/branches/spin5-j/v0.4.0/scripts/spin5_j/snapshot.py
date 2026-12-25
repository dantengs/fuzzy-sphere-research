"""Reassemble the J experiment from a frozen source list. Never import a solver."""
import argparse
from hashlib import sha256
from pathlib import Path


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
ARCHIVE = REPO/"v0.4.0/results_cluster/spin5_j"
VERSION = "4dc7ece"
MANIFEST = VERSION+".sha256"
DIGEST = "b4a773866f551e6d3ea495a604d2d29f8ac8d40973d4be6dbbd814f41d625ebe"
LIBRARIES = ("native/_native_gemm.so", VERSION+"/v0.4.0/tools/verify_native/join.so")
BINDINGS = {"native/pin.py":"v0.4.0/scripts/cal14/pin.py",
            "native/native_gemm.py":"v0.3.0/tests/native_gemm.py"}


def sources():
    """Match every Python, shell and plan byte. Binary inputs remain external."""
    manifest = (ARCHIVE/MANIFEST).read_bytes()
    if sha256(manifest).hexdigest()!=DIGEST:
        raise ValueError("wrong J input manifest")
    data = {MANIFEST:manifest}
    for line in manifest.decode("ascii").splitlines():
        digest, key = line.split("  ")
        if key in LIBRARIES:
            continue
        if key in BINDINGS:
            src = REPO/BINDINGS[key]
        else:
            rel = Path(key).relative_to(VERSION)
            src = REPO/rel
            if rel.parent==Path("v0.4.0/spin_dmrg"):
                alternative = HERE/"overlay"/"spin_dmrg"/rel.name
                if alternative.is_file():
                    src = alternative
        raw = src.read_bytes()
        if sha256(raw).hexdigest()!=digest:
            raise ValueError(f"source differs from the frozen J inputs: {src}")
        if src.suffix==".py":
            compile(raw,key,"exec")
        data[key] = raw
    return data


def export(dest):
    """Only write a fresh staging tree. Preserve the original input keys."""
    data = sources()
    dest.mkdir()
    for directory in ("runs", "logs", VERSION+"/v0.4.0/tools/verify_native"):
        (dest/directory).mkdir(parents=True)
    for key, raw in data.items():
        target = dest/key
        target.parent.mkdir(parents=True,exist_ok=True)
        with target.open("xb") as f:
            f.write(raw)
        if target.read_bytes()!=raw:
            raise OSError(f"readback failed: {target}")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export",type=Path,help="export to a new directory, without shared libraries")
    args = parser.parse_args()
    if args.export:
        export(args.export)
    print(f"J {VERSION}: {len(sources())-1} sources checked, {len(LIBRARIES)} external libraries")
