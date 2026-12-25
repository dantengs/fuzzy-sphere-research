"""Reconstruct selected fields from accepted moves, optionally reassess N=8 or N=12 Green precision."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from frontend import archive, config
from frontend.analysis import analyze
from frontend.compact import _publish


def sha(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def assess(work, exe, blas, arrays, field, jump, expected, *, midpoint=None):
    """Measure a fixed field without feeding any value back to sampling."""
    src=work/"fixed.bin"
    order = jump if midpoint is None else midpoint
    archive.atomic(src,archive.pack(dict(arrays,fields=field,collective_accept=np.array([jump],"u1"),
                                        weight_midpoint=np.array([order],"u1"))))
    outputs=[]
    for label,flags in (("ordinary",[]),("promoted",["--promote"])):
        folder=work/label
        subprocess.run([exe,src,folder,blas,*flags],check=True,
                       env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"))
        receipt,raw=archive.generation(folder)
        if (receipt["input_sha256"]!=archive.digest(src) or receipt["binary_sha256"]!=archive.digest(exe)
                or receipt["blas_sha256"]!=archive.digest(blas)):
            raise ValueError("unbound fixed-field check")
        outputs.append(raw)
    base,wide=outputs
    if not wide["dd"][0]:
        raise ValueError("failed to promote Green computation")
    result=dict(bridge_order="midpoint" if order else "forward",
                condition=float(base["condition"][0]),previously_promoted=bool(base["dd"][0]),
                refined=int(base["refined"][0]),comparisons={})
    for name in ("energy","m2","weight","singlet_one","singlet_two","spin","components"):
        x,y=base[name],wide[name]
        delta=abs(x-y)
        scaled=delta/np.maximum(1.,np.maximum(abs(x),abs(y)))
        row=dict(max_scaled=float(scaled.max()),max_abs=float(delta.max()))
        if name in expected:
            old=complex(expected[name])
            value=complex(x[0])
            row.update(ordinary=[value.real,value.imag],promoted=[float(y[0].real),float(y[0].imag)],
                       archived=[old.real,old.imag],
                       archive_scaled=abs(old-value)/max(1.,abs(old),abs(value)))
        result["comparisons"][name]=row
    return result


def replay(source, fields, destination, top_k=1, spot=None, blas=None, retain=False):
    source=source.resolve()
    if os.path.lexists(destination):
        raise FileExistsError(destination)
    destination=destination.resolve()
    if (source in destination.parents or Path(__file__).resolve().parents[1] in destination.parents
            or (spot is None)!=(blas is None)):
        raise ValueError("use an external directory and specify both --spot and --blas or neither")
    analysis=analyze([source],top_k)
    meta=json.loads((source/"input.json").read_text())
    receipt,data=archive.generation(source)
    if receipt["sha256"]!=analysis["chains"][0]["checkpoint_sha256"]:
        raise ValueError("generation changed during analysis")
    cfg=meta["config"]
    if spot and (cfg["n"] not in (8,12) or cfg["g"]!=1 or cfg["bridge_weight"]<=0):
        raise ValueError("fixed-field remeasurement requires N=8 or N=12 with g=1 and a bridge")
    records={k:[v["measurement"] for v in row["top"]] for k,row in analysis["influence"].items()}
    n=receipt["measurements"]
    idx=sorted(set(records["energy"]+records["m2"]+[n-1,int(data["condition"].argmax())]))
    inputs=archive.read(source/"input.bin")
    # Only a scratch copy for the field decoder. Never restart or relabel an old run.
    inputs["integers"]=np.r_[inputs["integers"][:8],config.IMPLEMENTATION_REVISION].astype("<i4")
    trace={k:data[k] for k in ("collective_accept","slice_steps","collective_step","rng_words")}
    order=archive.weight_midpoint(data)
    trace["indices"]=np.array(idx,"<i4")
    if "accepted_bits" in data:
        original=json.loads((source/"summary.json").read_text())["original"]
        trace["accepted"]=np.unpackbits(data["accepted_bits"],axis=-1,count=cfg["slices"])
        if sha(trace["accepted"])!=original["accepted"]["sha256"]:
            raise ValueError("damaged local acceptance history")
        final=original["fields"]["sha256"]
    else:
        trace["accepted"]=data["accepted"]
        final=sha(data["fields"])
    if "field_sha256" in data:
        trace["field_sha256"]=data["field_sha256"]
    report=dict(implementation=meta["versions"]["implementation"],receipt=receipt,
                bridge_order_source="weight_midpoint" if "weight_midpoint" in data else "collective_accept",
                decoder_sha256=archive.digest(fields),top=records,source_sha256=meta["input_sha256"],
                sweeps=receipt["sweep"],measurements=n,job=os.getenv("SLURM_JOB_ID"),selected=[],
                measurement_digests_verified="field_sha256" in trace,
                provenance="reconstructed from committed acceptance masks and PCG64",
                final_field_sha256=final)
    if spot:
        report.update(spot_sha256=archive.digest(spot),blas_sha256=archive.digest(blas))
    destination.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        work=Path(tmp)
        stage=work/"output"
        stage.mkdir()
        inp,history,result=(work/k for k in ("input","history","fields"))
        archive.atomic(inp,archive.pack(inputs))
        archive.atomic(history,archive.pack(trace))
        subprocess.run([fields,inp,history,result],check=True)
        width=2*cfg["n"]*(2*cfg["n"]-1)*({0:1,4:3}.get(cfg["g"],4))
        if result.stat().st_size!=8*len(idx)*cfg["slices"]*width:
            raise ValueError("incorrect reconstructed fields length")
        with result.open("rb") as stream:
            for i in idx:
                x=np.fromfile(stream,dtype="<f8",count=cfg["slices"]*width).reshape(cfg["slices"],width)
                sweep=cfg["warmup"]+(i+1)*cfg["measure_every"]
                entry=dict(measurement=i,sweep=sweep,sha256=sha(x))
                if (i==n-1 and sha(x)!=final or not np.isfinite(x).all() or
                        ("field_sha256" in data and sha(x)!=data["field_sha256"][i].tobytes().hex())):
                    raise ValueError("replayed field does not match archived digest")
                if retain:
                    np.save(stage/f"field-{i}.npy",x,allow_pickle=False)
                if spot:
                    folder=work/str(i)
                    entry["precision"]=assess(folder,spot,blas,inputs,x,trace["collective_accept"][sweep-1],
                        {key:data[key][i] for key in ("energy","m2","weight")},midpoint=order[sweep-1])
                report["selected"].append(entry)
        archive.write_json(stage/"replay.json",report)
        _publish(stage,destination)
    print(destination,idx,"measurement hashes",report["measurement_digests_verified"])
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("source","fields","destination"):
        parser.add_argument(key,type=Path)
    parser.add_argument("--top-k",type=int,default=1)
    parser.add_argument("--spot",type=Path)
    parser.add_argument("--blas",type=Path)
    parser.add_argument("--retain",action="store_true")
    replay(**vars(parser.parse_args()))
