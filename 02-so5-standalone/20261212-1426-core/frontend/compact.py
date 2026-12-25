"""Produce a verified read-only analysis archive. Never remove live checkpoints."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import numpy as np

from .archive import digest,generation,write_json,atomic
from .analysis import analyze


def compact(source,destination):
    source,destination=Path(source).resolve(),Path(destination).resolve()
    if not (source/"checkpoints").is_dir() or source in destination.parents:
        raise ValueError("use a live checkpoint and a separate new path")
    if Path(__file__).resolve().parents[1] in destination.parents:
        raise ValueError("keep data outside source")
    before=analyze([source])
    receipt,raw=generation(source)
    destination.mkdir(parents=True,exist_ok=False)
    for name in ("input.bin","input.json"):
        shutil.copyfile(source/name,destination/name)
    if (source/"logs").is_dir():
        shutil.copytree(source/"logs",destination/"logs")
    description={name:dict(dtype=a.dtype.str,shape=list(a.shape),
                     sha256=hashlib.sha256(a.tobytes()).hexdigest()) for name,a in raw.items()}
    recorded={"energy","m2","weight","accept","dd","refined","condition","spread",
              "qr_residual","projector_residual","rng_words","target","reweight",
              "collective_accept","slice_steps","collective_step","_state"}
    data={k:a for k,a in raw.items() if k.startswith(("B1_","B2_","B3_")) or k in recorded}
    data["accepted_bits"]=np.packbits(raw["accepted"],axis=-1)
    idx=np.unique(np.r_[0,len(raw["dd"])-1,raw["condition"].argmax(),raw["spread"].argmax(),
                        raw["refined"].argmax(),np.flatnonzero(raw["dd"])]).astype("i4")
    data["sample_indices"]=idx
    for k in ("singlet_one","singlet_two","components","spin","spin_one","structure"):
        if k in raw:
            data["sample_"+k]=raw[k][idx]
    payload=destination/"summary.npz"
    np.savez_compressed(payload,**data)
    manifest=destination/"summary.json"
    write_json(manifest,dict(kind="analysis-only/1",receipt=receipt,original=description,
          summary_sha256=digest(payload),slices=raw["accepted"].shape[1],
          sampled_rows="zero-based first, last, extrema of condition/spread/refinements and all DD events"))
    atomic(destination/"COMPLETE",digest(manifest).encode())
    _,recovered=generation(destination)
    if (set(recovered)!=set(data) or
            any(recovered[k].tobytes()!=a.tobytes() for k,a in data.items()) or
            not np.array_equal(np.unpackbits(recovered["accepted_bits"],axis=-1,
                               count=raw["accepted"].shape[1]),raw["accepted"]) or
            before!=analyze([destination])):
        raise ValueError("archive round trip mismatch")
    print(json.dumps(dict(rows=idx.tolist(),dd=int(raw["dd"].sum()),refined=int(raw["refined"].sum()),
          original_bytes=sum(a.nbytes for a in raw.values()),compressed_bytes=payload.stat().st_size,
          retained=len(data),sha256=digest(manifest),
          maxima={k:float(raw[k].max()) for k in ("condition","spread","projector_residual","qr_residual")})))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("destination",type=Path)
    compact(**vars(p.parse_args()))
