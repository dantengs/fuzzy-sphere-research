"""Record the isolated package-directory ARPACK runtime without altering it."""
import hashlib
import json
import sys
from pathlib import Path

root = Path(sys.argv[1]).resolve()
artifact = root / "depot/artifacts/fe56f62d30a5f4c8effc9aac1f65c55e839242e1"
assert (root / "vendor/Arpack/Project.toml").is_file() and artifact.is_dir()
paths = set()
for folder in (root / "vendor", artifact):
    paths.update(p for p in folder.rglob("*") if p.is_file())
for name in ("env/Project.toml", "env/Manifest.toml"):
    if (root / name).is_file():
        paths.add(root / name)
data = dict(scope="Isolated package-directory runtime; env directory can be empty. Julia 1.11.7 stdlib runtime is external.",
            julia="/cluster/releases/current/software/julia/1.11.7/bin/julia",
            Arpack="0.5.4", Arpack_jll="3.5.2",
            artifact_archive_sha256="dbee12536d767f611747e795fb6cc9c6a4114f5d216efcf0eb61a8bd8b163f39",
            files=[dict(path=p.relative_to(root).as_posix(), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(paths)])
out = root / "ARPACK_RUNTIME_MANIFEST.json"
out.write_text(json.dumps(data, indent=2), encoding="utf-8")
print(str(out), len(paths))
