"""Compare expanded output columns, without projecting away any K component."""
from pathlib import Path
import json
from os import environ
import sys
import numpy as np

from fsdmrg import checkpoint
from fsdmrg.run import atomic_json


def read(tag):
    return json.loads(Path(f"action-{tag}.json").read_text())


def compare(role,job):
    records = {}
    code = checkpoint._digest(Path("inputs.sha256"))
    for mode in ("G","K","tasked","Gtasked"):
        tag = f"{job}-{mode}"
        row = read(tag)
        if (row["role"]!=role or row["code"]!=code or row["job"]!=tag or row["mode"]!=mode
                or max(row["basis"]["selected_ab"])>6000 or len(row["seconds"])!=30
                or row["stats"].get("actual_threads",row["stats"]["threads"])!=16):
            raise ValueError("wrong action or resources")
        data = Path(f"vector-{tag}.npz")
        row["vector_sha256"] = checkpoint._digest(data)
        with np.load(data) as d:
            x,y = d["x"],d["y"]
        if mode=="G":
            u,v = x,y
        elif (row["inputs"]!=records["G"]["inputs"] or row["host"]!=records["G"]["host"]
              or row["basis"]!=records["G"]["basis"]):
            raise ValueError("mismatched checkpoint or support")
        rel = np.linalg.norm(y-v,axis=1)/np.linalg.norm(v,axis=1)
        diff = np.linalg.norm(x-u,axis=1)
        if not np.all(diff<=1e-12) or not np.all(rel<=1e-10):
            raise ArithmeticError(f"{mode} input {diff} output {rel}")
        row.update(input_diff=diff.tolist(),relative=rel.tolist())
        records[mode] = row
    estimates = {}
    for base,opt in (("tasked","Gtasked"),("K","G"),("tasked","G")):
        a,b = records[base],records[opt]
        t,h = [d["q25_median_q75"][1] for d in (a,b)]
        estimates[base+"_"+opt] = dict(median_ratio=t/h,setup_ratio=a["setup"]/b["setup"],
            peak_ratio=a["rss_kib"]["VmHWM"]/b["rss_kib"]["VmHWM"],
            flop_ratio=a["stats"]["flops"]/b["stats"]["flops"],
            cold_ratio=a["time_to_first"]/b["time_to_first"])
    print("checked",role,estimates,flush=True)
    atomic_json(f"native-{job}.json",dict(role=role,code=code,records=records,ratios=estimates))


if __name__=="__main__":
    compare(sys.argv[1],environ["SLURM_JOB_ID"])
