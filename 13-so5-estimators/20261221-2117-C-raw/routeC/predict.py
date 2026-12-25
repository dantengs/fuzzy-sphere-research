"""Sealed extraction from the two whitelisted real-valued arrays only."""

import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy

from extract import RULES, extract, extract_mc


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, contents):
    with path.open("x") as stream:
        json.dump(contents, stream, allow_nan=False, sort_keys=True, separators=(",", ":"))
    path.chmod(0o400)


def run(stage, task):
    root = task / "inputs"
    receipt = root / "receipt.json"
    inputs = json.loads(receipt.read_text())
    keys = ("a", "b", "c") if stage == "exact" else ("mc",)
    if set(keys) != set(inputs):
        raise RuntimeError("invalid handoff keys")
    pred = task / "predictions"
    pred.mkdir()
    for key in keys:
        path = root / (key + ".npz")
        if digest(path) != inputs[key]["sha256"]:
            raise RuntimeError("handoff integrity failed")
        with np.load(path, allow_pickle=False) as data:
            if set(data.files) != {"two", "j"}:
                raise RuntimeError("unexpected handoff fields")
            c, j = data["two"], data["j"]
        if stage == "exact":
            result = extract(c, j)
        else:
            result = extract_mc(c[0], j[0], c[1:], j[1:])
        save(pred / (key + ".json"), result)
    save(task / "record.json",
         dict(stage=stage, utc=datetime.now(timezone.utc).isoformat(),
              handoff_sha256=digest(receipt), rules=RULES,
              code_manifest_sha256=digest(Path(stage + "-v2.sha256")),
              numpy=np.__version__, scipy=scipy.__version__, python=sys.version,
              channels=["V2,V4 real symmetric two", "M-averaged real J"],
              mc_label="previously used chains, diagnostic only" if stage == "mc" else None))
    lock = task / "sealed.sha256"
    with lock.open("x") as f:
        for path in (receipt, task/"record.json", *(pred/(k+".json") for k in keys)):
            print(digest(path), str(path), sep="  ", file=f)
    lock.chmod(0o400)


if __name__ == "__main__":
    run(sys.argv[1], Path(sys.argv[2]))
