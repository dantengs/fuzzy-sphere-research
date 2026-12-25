"""Single-writer block2 checkpoints at completed sweep boundaries."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import warnings


def _json(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False).encode()


def _digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _state(d, ket):
    nr = getattr(ket, "nroots", 1)
    targets = list(ket.info.targets) if nr > 1 else [ket.info.target]
    weights = list(ket.weights) if nr > 1 else [1.0]
    if (ket.info.tag != "KET" or ket.n_sites != d.n_sites or targets != [d.target]
            or len(weights) != nr or ket.dot not in (1, 2)
            or ket.center not in (0, ket.n_sites - ket.dot)):
        raise ValueError("expected KET in the driver sector at a sweep boundary")
    return dict(nroots=nr, weights=weights, target=str(d.target), n_sites=ket.n_sites,
                center=ket.center, dot=ket.dot, canonical_form=ket.canonical_form)


def _shards(ket):
    # Use the backend's filenames, including its prefix and all shared basis files.
    yield Path(ket.get_filename(-1))
    for i, tensor in enumerate(ket.tensors):
        if tensor is not None:
            yield Path(ket.get_filename(i))
    for i in range(ket.n_sites + 1):
        for left in (True, False):
            yield Path(ket.info.get_filename(left, i))
    if getattr(ket, "nroots", 1) > 1:
        for i in range(ket.nroots):
            yield Path(ket.get_wfn_filename(i, ""))


def _generations(root):
    # Only published directories are visible. A crash cannot leave a stale latest pointer.
    return sorted((p for p in root.glob("generation_*") if p.name.removeprefix("generation_").isdigit()),
                  key=lambda p: int(p.name.split("_")[1]), reverse=True)


def save(d, ket, root: Path, identity: dict, progress: dict):
    """Publish all shards and the corresponding progress in one directory rename."""
    state = _state(d, ket)
    root.mkdir(parents=True, exist_ok=True)
    previous = _generations(root)
    number = int(previous[0].name.split("_")[1]) + 1 if previous else 1
    dest = root / f"generation_{number:08d}"
    tmp = Path(tempfile.mkdtemp(dir=root, prefix=".staging-"))
    ket.info.copy_mutable(str(tmp))
    ket.copy_data(str(tmp))
    for src in _shards(ket):
        if (tmp / src.name).stat().st_size != src.stat().st_size:
            raise OSError(f"incomplete block2 shard {src.name}")
    if not (tmp / "KET-mps_info.bin").stat().st_size:
        raise OSError("missing KET metadata")
    files = {p.name: _digest(p) for p in tmp.iterdir()}
    manifest = _json(dict(schema=1, generation=dest.name, identity=identity,
                          progress=progress, state=state, files=files))
    (tmp / "manifest.json").write_bytes(manifest)
    (tmp / "COMPLETE").write_text(hashlib.sha256(manifest).hexdigest(), encoding="ascii")
    tmp.rename(dest)


def restore(d, root: Path, identity: dict, nroots: int):
    """Load the newest valid generation into scratch without mutating the archive."""
    generations = _generations(root)
    if not generations:
        return None, None
    scratch = Path(d.scratch)
    scratch.mkdir(parents=True, exist_ok=True)
    for path in generations:
        try:
            raw = (path / "manifest.json").read_bytes()
            if hashlib.sha256(raw).hexdigest() != (path / "COMPLETE").read_text("ascii"):
                raise ValueError("manifest checksum mismatch")
            meta = json.loads(raw)
            if (meta["generation"] != path.name or not isinstance(meta["progress"], dict)
                    or not isinstance(meta["files"], dict) or "KET-mps_info.bin" not in meta["files"]):
                raise ValueError("invalid checkpoint manifest")
            if (meta["schema"] != 1 or _json(meta["identity"]) != _json(identity)
                    or meta["state"]["nroots"] != nroots):
                raise RuntimeError(f"incompatible checkpoint: {path}")
            # load_mps may rewrite the canonical form. Never use links to archived files.
            with tempfile.TemporaryDirectory(dir=scratch) as work:
                for name, digest in meta["files"].items():
                    if Path(name).name != name or name in ("", ".."):
                        raise ValueError("invalid shard name")
                    dst = Path(work) / name
                    shutil.copyfile(path / name, dst)
                    if _digest(dst) != digest:
                        raise ValueError(f"checksum mismatch: {name}")
                for dst in Path(work).iterdir():
                    os.replace(dst, scratch / dst.name)
            try:
                ket = d.load_mps("KET", nroots=nroots)
            except RuntimeError as exc:
                raise ValueError(f"block2 cannot load KET: {exc}") from exc
            if _state(d, ket) != meta["state"]:
                raise ValueError("reloaded state differs from checkpoint metadata")
            return ket, meta["progress"]
        except (FileNotFoundError, ValueError, KeyError, TypeError, AssertionError) as exc:
            warnings.warn(f"skipping damaged checkpoint {path}: {exc}")
    raise RuntimeError(f"no valid checkpoint generation in {root}")


def final_states(root, identity, records, scratch):
    """Reopen the exact final generation on copies for independent validation."""
    from . import ab
    cfg = identity["config"]
    current = identity["target"] == "current"
    if identity["target"] not in ("current", "pair") or len(records) != len(cfg["dims"])+1:
        raise ValueError("expected a complete solve")
    scratch.mkdir(parents=True, exist_ok=False)
    d = ab.make_driver(cfg["N"], *identity["sector"], scratch=str(scratch),
                       n_threads=cfg["threads"], stack_mem=cfg["stack_gib"] << 30)
    ket, progress = restore(d, root/"checkpoints", identity, 1 if current else 2)
    if ket is None or progress["records"] != records:
        raise ValueError("expected the final complete generation")
    states = ([d.copy_mps(ket, tag="JJ")] if current else
              [d.split_mps(ket, i, tag=f"R{i}") for i in range(2)])
    for state in states:
        d.adjust_mps(state, dot=1)
    return d, states
