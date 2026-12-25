"""Build a fixed source-only validation bundle, with exact-byte SHA manifest."""
import hashlib
from pathlib import Path
import tarfile

root = Path(__file__).resolve().parents[1]
files = sorted([p for folder in (root / "deploy", root / "production/code", root / "production/tests")
                for p in folder.rglob("*") if p.is_file() and p.suffix in (".py", ".sh", ".jl", ".sbatch")]
               + [root / "production/profile.toml"])
# Normalize copied Windows shell files before hashing the actual deployed bytes.
for p in files:
    data = p.read_bytes()
    if b"\r\n" in data:
        p.write_bytes(data.replace(b"\r\n", b"\n"))
manifest = root / "validation_deployment.sha256"
manifest.write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(root).as_posix()}\n" for p in files), encoding="utf-8", newline="\n")
bundle = root / "receipts/validation_bundle.tar.gz"
with tarfile.open(bundle, "w:gz") as t:
    for p in files + [manifest]:
        t.add(p, arcname=p.relative_to(root).as_posix(), recursive=False)
print(f"bundle={bundle} files={len(files)} sha256={hashlib.sha256(bundle.read_bytes()).hexdigest()}")
