"""Minimal little-endian, shape-tagged C-order arrays. Never deserialize objects."""
from hashlib import sha256
import json
import math
from pathlib import Path
import os
from tempfile import NamedTemporaryFile
import numpy as np


MAGIC = b"DQCP1\n"
TYPES = {"i4", "u8", "u1", "c16", "f8"}


def digest(path):
    h=sha256()
    with Path(path).open("rb") as f:
        for data in iter(lambda:f.read(1<<20), b""):
            h.update(data)
    return h.hexdigest()


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",",":"), allow_nan=False).encode()


def identity(obj):
    return sha256(canon(obj)).hexdigest()


def atomic(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name,path)


def write_json(path, obj):
    atomic(path,json.dumps(obj,sort_keys=True,indent=2,allow_nan=False).encode()+b"\n")


def pack(arrays):
    pieces=[MAGIC]
    for key,a in sorted(arrays.items()):
        a=np.ascontiguousarray(a)
        tag=a.dtype.str[1:]
        if tag not in TYPES or not key.isidentifier() or not a.size or not np.isfinite(a).all():
            raise ValueError(f"invalid array {key}")
        shape=" ".join(map(str,a.shape))
        pieces.extend([f"{key} {tag} {a.ndim} {shape}\n".encode(),a.astype("<"+tag,copy=False).tobytes()])
    return b"".join(pieces+[b"END\n"])


def read(path):
    arrays={}
    with Path(path).open("rb") as f:
        if f.readline(64)!=MAGIC:
            raise ValueError("unknown array schema")
        for line in iter(lambda:f.readline(1024),b"END\n"):
            key,tag,rank,*s=line.decode("ascii").split()
            shape=tuple(map(int,s))
            if (tag not in TYPES or not key.isidentifier() or key in arrays or
                    len(shape)!=int(rank) or not 1<=len(shape)<=8 or min(shape)<=0):
                raise ValueError(f"invalid descriptor {key}")
            if math.prod(shape)>2**31:
                raise ValueError("array too large")
            a=np.fromfile(f,dtype="<"+tag,count=math.prod(shape)).reshape(shape)
            if not np.isfinite(a).all():
                raise ValueError(f"nonfinite data {key}")
            arrays[key]=a
        if f.read(1):
            raise ValueError("trailing data")
    return arrays


def archive_markers(folder):
    return any((Path(folder)/name).exists() for name in ("summary.json","summary.npz","COMPLETE"))


def generation(folder):
    path=Path(folder)/"checkpoints"
    if archive_markers(folder):
        if path.exists():
            raise ValueError("mixed analysis archive and live checkpoint layouts")
        if not all((Path(folder)/n).is_file() for n in ("summary.json","summary.npz","COMPLETE")):
            raise ValueError("incomplete analysis archive")
        manifest=Path(folder)/"summary.json"
        info=json.loads(manifest.read_text())
        data=Path(folder)/"summary.npz"
        if (info["kind"]!="analysis-only/1" or digest(manifest)!=(Path(folder)/"COMPLETE").read_text()
                or digest(data)!=info["summary_sha256"]):
            raise ValueError("damaged analysis archive")
        with np.load(data,allow_pickle=False) as arrays:
            return info["receipt"],dict(arrays)
    current=(path/"latest").read_text().strip()
    if not current.isdigit():
        raise ValueError("invalid checkpoint index")
    g=path/current
    receipt=json.loads((g/"manifest.json").read_text())
    if (digest(g/"manifest.json")!=(g/"COMPLETE").read_text().strip() or
            receipt["sha256"]!=digest(g/"state.bin") or receipt["generation"]!=int(current)):
        raise ValueError("damaged generation")
    return receipt, read(g/"state.bin")
