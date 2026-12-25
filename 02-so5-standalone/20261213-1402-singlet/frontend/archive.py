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


TRACE_NAMES={"layers","greens","singlet_one","singlet_two","spin","spin_one","components","structure"}


def _restore_traces(directory, arrays, end):
    """Walk one authenticated prefix. Ignore orphans from interrupted writers."""
    if "_trace_head" not in arrays:
        return arrays
    marker=arrays.pop("_trace_head")
    chunks=[]
    names=None
    while True:
        if marker.dtype!=np.uint8 or marker.shape!=(64,):
            raise ValueError("invalid segment hash layout")
        key=marker.tobytes().decode("ascii")
        if any(c not in "0123456789abcdef" for c in key):
            raise ValueError("invalid segment hash")
        path=directory/"segments"/(key+".bin")
        if not path.is_file() or digest(path)!=key:
            raise ValueError("damaged generation trace segment")
        segment=read(path)
        pos=segment.pop("_range",None)
        if (pos is None or pos.dtype!=np.dtype("<i4") or pos.shape!=(2,) or
                pos[1]!=end or not 0<=pos[0]<end):
            raise ValueError("invalid segment range")
        marker=segment.pop("_trace_head",None)
        if names is None:
            names=set(segment)
        if (not names or names!=set(segment) or not names<=TRACE_NAMES or names.intersection(arrays)
                or any(v.shape[0]!=end-int(pos[0]) for v in segment.values())):
            raise ValueError("inconsistent segment schema")
        if chunks and any(v.dtype!=chunks[0][k].dtype or v.shape[1:]!=chunks[0][k].shape[1:]
                          for k,v in segment.items()):
            raise ValueError("changed segment layout")
        chunks.append(segment)
        end=int(pos[0])
        if bool(end)!=(marker is not None):
            raise ValueError("broken segment chain")
        if not end:
            break
    for name in sorted(names):
        arrays[name]=np.concatenate([s[name] for s in reversed(chunks)])
    return arrays


def weight_midpoint(data):
    """QR order per sweep. Legacy trajectories have only the acceptance bit."""
    jumps = data["collective_accept"]
    order = data.get("weight_midpoint", jumps)
    if (jumps.ndim!=1 or jumps.dtype!=np.uint8 or order.shape!=jumps.shape
            or order.dtype!=np.uint8 or np.any(jumps>1) or np.any(order>jumps)):
        raise ValueError("inconsistent bridge order")
    return order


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
    return receipt, _restore_traces(path,read(g/"state.bin"),receipt["measurements"])
