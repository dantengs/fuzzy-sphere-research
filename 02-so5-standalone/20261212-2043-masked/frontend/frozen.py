"""Bind a job to the exact configuration bytes listed in a frozen release."""
from hashlib import sha256
import json
from pathlib import Path

from .config import validate


def frozen_config(release, path, snapshot, expected=None):
    release=Path(release).resolve(strict=True)
    folder=release/"src"/"configs"
    path=Path(path)
    if (not path.is_absolute() or path.parent!=folder or path.suffix!=".json"
            or path.resolve(strict=True)!=path or not path.is_file()):
        raise ValueError("expected a regular frozen config directly under src/configs")
    raw=(release/"freeze.sha256").read_bytes()
    if sha256(raw).hexdigest()!=snapshot:
        raise ValueError("frozen manifest changed after submission")
    name=path.relative_to(release).as_posix()
    hashes=[line[:64] for line in raw.decode("utf8").splitlines() if line[64:]=="  "+name]
    if len(hashes)!=1:
        raise ValueError("configuration must occur exactly once in freeze.sha256")
    # Parse the checked bytes. Never reopen the JSON between checking and use.
    data=path.read_bytes()
    actual=sha256(data).hexdigest()
    if actual!=hashes[0] or (expected is not None and actual!=expected):
        raise ValueError("frozen configuration checksum mismatch")
    return validate(json.loads(data)),actual


def worker_tables(release, snapshot, label, chain):
    """Ordinary releases have no plan. Blind workers use the exact registered bytes."""
    from .archive import read, pack
    manifest = (release/"freeze.sha256").read_bytes()
    if sha256(manifest).hexdigest()!=snapshot:
        raise ValueError("release changed")
    lines = manifest.decode("utf8").splitlines()
    if not any(line[64:]=="  plan.json" for line in lines):
        return None
    raw = (release/"plan.json").read_bytes()
    if lines.count(sha256(raw).hexdigest()+"  plan.json")!=1:
        raise ValueError("wrong plan")
    spec = json.loads(raw)
    tables = read(release/"tables.bin")
    h = sha256(pack(tables)).hexdigest()
    if h!=spec["tables"] or lines.count(h+"  tables.bin")!=1:
        raise ValueError("wrong frozen static tables")
    if not 0<=chain<len(spec["inputs"][label]):
        raise ValueError("unregistered chain")
    return tables,spec["inputs"][label][chain]
