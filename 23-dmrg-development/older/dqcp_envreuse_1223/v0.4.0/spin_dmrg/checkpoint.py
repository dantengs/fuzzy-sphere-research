"""Single-writer complete-orbital checkpoints at the end of a full sweep."""
from hashlib import sha256
from operator import index
from pathlib import Path
from tempfile import mkdtemp
from zipfile import BadZipFile
import json
import os
import warnings

import numpy as np

from fsdmrg.checkpoint import _digest, _generations, _json


_SCHEMA = "spin-dmrg-v0.4.0/1"
_DAMAGE = (OSError, ValueError, KeyError, TypeError, EOFError, BadZipFile)


def _arrays(history, state, identity):
    """Frame columns at cuts k>=1. k=0 denotes the two-root center."""
    rev, frames, x = state
    n = len(frames)+2
    expected = range(1,n-1) if rev else range(2,n)
    if (type(rev) is not bool or not isinstance(history,list) or not history
            or not all(isinstance(r,dict) for r in history)
            or not frames or set(frames) != set(expected) or not x):
        raise ValueError("incomplete sweep boundary")
    cfg = identity.get("config", identity)
    nr = cfg.get("native_roots",2) if isinstance(cfg,dict) else 2
    if nr not in (1,2):
        raise ValueError("expected one or two native roots")
    if isinstance(cfg, dict) and cfg.get("N",n) != n:
        raise ValueError("orbital count disagrees with checkpoint identity")
    last = history[-1]
    direction = "right" if rev else "left"
    if last.get("direction", direction) != direction:
        raise ValueError("last sweep direction disagrees with the state")
    if "records" in last and len(last["records"]) != n-1:
        raise ValueError("incomplete sweep records")
    out = {}
    for k, block in [(0,x), *frames.items()]:
        if not block:
            raise ValueError("empty orbital frame")
        for q, a in block.items():
            if (len(q)!=4 or not isinstance(a,np.ndarray) or a.dtype != np.float64
                    or a.ndim != (2 if k else 3) or min(a.shape) < 1
                    or (a.shape[1] > a.shape[0] if k else a.shape[0] != nr)
                    or not np.isfinite(a).all()):
                raise ValueError(f"invalid tensor at {k}, {q}")
            out["_".join(str(index(i)) for i in (k,*q))] = a
    return out


def _manifest(path, identity):
    raw = (path/"manifest.json").read_bytes()
    if sha256(raw).hexdigest() != (path/"COMPLETE").read_text("ascii"):
        raise ValueError("manifest checksum mismatch")
    doc = json.loads(raw)
    if doc["generation"] != path.name:
        raise ValueError("wrong generation")
    if doc["schema"] != _SCHEMA or _json(doc["identity"]) != _json(identity):
        raise RuntimeError(f"incompatible checkpoint: {path}")
    return doc


def _write(path, content):
    with path.open("xb") as f:
        f.write(content)
        f.flush()
        os.fsync(f.fileno())


def save(root, identity, history, state):
    """Atomically publish a new generation. Return its path, never reuse a number."""
    arrays = _arrays(history, state, identity)
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    previous = _generations(root)
    for path in previous:
        try:
            doc = _manifest(path, identity)
            old = doc["history"]
            # Normally no need to read old tensors. A retry after fallback
            # may repeat a step whose original generation has bad data.
            if len(old) >= len(history) or _json(old) != _json(history[:len(old)]):
                if _digest(path/"state.npz") != doc["sha256"]:
                    continue
                raise RuntimeError(f"stale or divergent sweep history: {path}")
            break
        except _DAMAGE:
            continue
    number = int(previous[0].name.split("_")[1])+1 if previous else 1
    dest = root/f"generation_{number:08d}"
    tmp = Path(mkdtemp(dir=root, prefix=".staging-"))
    with (tmp/"state.npz").open("xb") as f:
        np.savez(f, **arrays)
        f.flush()
        os.fsync(f.fileno())
    raw = _json(dict(schema=_SCHEMA, generation=dest.name, identity=identity,
                     history=history, rev=state[0], sha256=_digest(tmp/"state.npz")))
    _write(tmp/"manifest.json", raw)
    _write(tmp/"COMPLETE", sha256(raw).hexdigest().encode("ascii"))
    tmp.rename(dest)
    return dest


def restore(root, identity, generation=None):
    """Read the latest valid state. An explicitly requested generation must match."""
    root = Path(root)
    if generation is None:
        paths = _generations(root)
        if not paths:
            return None, None
    else:
        paths = [root/f"generation_{index(generation):08d}"]
        if not paths[0].is_dir():
            raise FileNotFoundError(paths[0])
    for path in paths:
        try:
            doc = _manifest(path, identity)
            file = path/"state.npz"
            if _digest(file) != doc["sha256"]:
                raise ValueError("tensor checksum mismatch")
            frames = {}
            with np.load(file, allow_pickle=False) as data:
                for key in data.files:
                    k, *q = map(int, key.split("_"))
                    frames.setdefault(k,{})[tuple(q)] = data[key]
                x = frames.pop(0)
                state = doc["rev"], frames, x
                if len(_arrays(doc["history"], state, identity)) != len(data.files):
                    raise ValueError("duplicate tensor")
            return doc["history"], state
        except _DAMAGE as exc:
            if generation is not None:
                raise RuntimeError(f"damaged checkpoint: {path}") from exc
            warnings.warn(f"skipping damaged checkpoint {path}: {exc}")
    raise RuntimeError(f"no valid checkpoint generation in {root}")
