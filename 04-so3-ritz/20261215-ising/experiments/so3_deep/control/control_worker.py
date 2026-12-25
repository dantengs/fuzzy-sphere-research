"""Separate analytic-seed and neutral reference jobs. Neither sees the other."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def run(label,out):
    job = json.loads(Path(__file__).with_name("cases.json").read_bytes())
    n,mode = job["n"],job["kind"]
    if mode=="trial":
        from neutral import Shell
        from ladder import diagnostic
        shell = Shell(n)
        result,psi = diagnostic(shell)
        states = dict(basis=shell.states,**psi)
    elif mode=="reference":
        from independent import resolve_neutral
        result,states = resolve_neutral(n,job["seed"])
    else:
        raise ValueError("control worker")
    np.savez_compressed(out/"states.npz",**states)
    doc = dict(schema="so3-control/1",label=label,case=job,result=result,
               vector_hash=sha256((out/"states.npz").read_bytes()).hexdigest())
    with (out/"result.json").open("x",encoding="ascii") as stream:
        stream.write(json.dumps(doc,sort_keys=True,allow_nan=False)+"\n")
