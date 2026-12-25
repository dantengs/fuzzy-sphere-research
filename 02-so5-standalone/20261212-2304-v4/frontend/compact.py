"""Produce a verified read-only analysis archive. Never remove live checkpoints."""
import argparse
import errno
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import numpy as np

from .archive import digest,generation,write_json,atomic
from .analysis import analyze


def _reserve_and_rename(stage,destination):
    # Some shared filesystems reject renameat2 flags. POSIX rename may
    # replace an empty directory, so first reserve our own empty target.
    # Other publishers cannot reserve the same name. A crashed reservation
    # has no COMPLETE marker. Never remove a directory populated by a peer.
    destination.mkdir(mode=0o700)
    try:
        stage.rename(destination)
    except BaseException:
        try:
            destination.rmdir()
        except OSError:
            pass
        raise


def _publish(stage,destination):
    """No replacement, including a concurrent writer's empty target directory."""
    if os.name=="nt":
        stage.rename(destination)
        return
    # Linux rename() alone can overwrite an empty directory. Use RENAME_NOREPLACE.
    import ctypes
    rename=getattr(ctypes.CDLL(None,use_errno=True),"renameat2",None)
    if rename is None:
        return _reserve_and_rename(stage,destination)
    if rename(-100,os.fsencode(stage),-100,os.fsencode(destination),1):
        code=ctypes.get_errno()
        if code in (errno.EINVAL,errno.EOPNOTSUPP,errno.ENOSYS):
            return _reserve_and_rename(stage,destination)
        raise OSError(code,os.strerror(code),str(destination))


def compact(source,destination,top_k=10):
    source=Path(source).resolve()
    destination=Path(destination)
    if os.path.lexists(destination):
        raise FileExistsError(destination)
    destination=destination.parent.resolve()/destination.name
    if not (source/"checkpoints").is_dir() or source in destination.parents:
        raise ValueError("use a live checkpoint and a separate new path")
    if Path(__file__).resolve().parents[1] in destination.parents:
        raise ValueError("keep data outside source")
    before=analyze([source],top_k)
    receipt,raw=generation(source)
    if receipt["sha256"]!=before["chains"][0]["checkpoint_sha256"]:
        raise ValueError("checkpoint changed during analysis")
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent,prefix=".compact-") as temp:
        stage=Path(temp)/"archive"
        stage.mkdir()
        summary=_stage(source,stage,receipt,raw,before)
        _publish(stage,destination)
    print(json.dumps(summary))


def _stage(source,destination,receipt,raw,before):
    for name in ("input.bin","input.json"):
        shutil.copyfile(source/name,destination/name)
    if (source/"logs").is_dir():
        shutil.copytree(source/"logs",destination/"logs")
    description={name:dict(dtype=a.dtype.str,shape=list(a.shape),
                     sha256=hashlib.sha256(a.tobytes()).hexdigest()) for name,a in raw.items()}
    recorded={"energy","m2","weight","accept","dd","refined","condition","spread",
              "qr_residual","projector_residual","rng_words","target","reweight",
              "collective_accept","weight_midpoint","slice_steps","collective_step","_state","field_sha256"}
    data={k:a for k,a in raw.items() if k.startswith(("B1_","B2_","B3_")) or k in recorded}
    data["accepted_bits"]=np.packbits(raw["accepted"],axis=-1)
    targets={key:[entry["measurement"] for entry in info["top"]]
             for key,info in before["influence"].items()}
    idx=np.unique(np.r_[0,len(raw["dd"])-1,raw["condition"].argmax(),raw["spread"].argmax(),
                        raw["refined"].argmax(),np.flatnonzero(raw["dd"]),
                        targets["energy"],targets["m2"]]).astype("i4")
    data["sample_indices"]=idx
    for k in ("singlet_one","singlet_two","components","spin","spin_one","structure"):
        if k in raw:
            data["sample_"+k]=raw[k][idx]
    payload=destination/"summary.npz"
    np.savez_compressed(payload,**data)
    manifest=destination/"summary.json"
    write_json(manifest,dict(kind="analysis-only/1",receipt=receipt,original=description,
          summary_sha256=digest(payload),slices=raw["accepted"].shape[1],
          top_k=before["top_k"],influence_indices=targets,
          sampled_rows=("zero-based first, last, extrema of condition/spread/refinements, "
                        "all DD events and per-target largest absolute single-chain influences")))
    atomic(destination/"COMPLETE",digest(manifest).encode())
    _,recovered=generation(destination)
    if (set(recovered)!=set(data) or
            any(recovered[k].dtype!=a.dtype or recovered[k].shape!=a.shape or
                recovered[k].tobytes()!=a.tobytes() for k,a in data.items()) or
            not np.array_equal(np.unpackbits(recovered["accepted_bits"],axis=-1,
                               count=raw["accepted"].shape[1]),raw["accepted"]) or
            before!=analyze([destination],before["top_k"])):
        raise ValueError("archive round trip mismatch")
    return dict(rows=idx.tolist(),dd=int(raw["dd"].sum()),refined=int(raw["refined"].sum()),
          original_bytes=sum(a.nbytes for a in raw.values()),compressed_bytes=payload.stat().st_size,
          retained=len(data),sha256=digest(manifest),
          maxima={k:float(raw[k].max()) for k in ("condition","spread","projector_residual","qr_residual")})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("destination",type=Path)
    p.add_argument("--top-k",type=int,default=10)
    compact(**vars(p.parse_args()))
