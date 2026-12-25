"""Inventory the downloaded run and confirm identical native and Python sources."""
from pathlib import Path
from hashlib import sha256
import json
import tarfile

root=Path(__file__).resolve().parent
repo=root.parents[1]
def digest(p):
    data=sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024**2),b""):
            data.update(b)
    return data.hexdigest()

recorded={}
for line in (root/"sources.sha256").read_text().splitlines():
    value,name=line.split(maxsplit=1)
    name=name.removeprefix("./")
    recorded[name]=value
    if (root/name).is_file():
        assert digest(root/name)==value,name
    elif name.startswith(("full/","releasecheck/","current/")):
        raise FileNotFoundError(name)
with tarfile.open(root/"distribution.tar.gz") as files:
    for name in files.getnames():
        assert digest(repo/name)==sha256(files.extractfile(name).read()).hexdigest(),name
    with tarfile.open(root/"release.tar.gz") as release:
        for name in release.getnames():
            if "/tests/" not in name:
                assert files.extractfile(name).read()==release.extractfile(name).read(),name
for lib in ("libdqcp_v2_compute.so","libdqcp_v2_layer.so"):
    assert recorded["distribution/dqcp_v2/native/"+lib]==recorded[
        ("release/" if "compute" in lib else "")+lib]
for case in ("N8_r0","N8_r1","N12_r0","N12_r1"):
    for folder,stages in (("full",("frozen","python","sampler","green","spin","guarded","replay")),
                          ("releasecheck",("guarded","replay"))):
        for stage in stages:
            for name in ("checkpoint.npz","trace.npz","extra.npz","timing.json","execution.json"):
                assert f"{folder}/{case}/{stage}/{name}" in recorded
report={p.relative_to(root).as_posix():dict(bytes=p.stat().st_size,sha256=digest(p))
        for p in sorted(root.rglob("*")) if p.is_file() and p.name!="manifest.json" and "__pycache__" not in p.parts}
(root/"manifest.json").write_text(json.dumps(report,indent=2)+"\n")
print("verified",len(recorded),"remote digests,",len(report),"files,",sum(r["bytes"] for r in report.values()),"bytes")
