"""Create sealed predictions using only a restricted handoff."""
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy

from moments import RULES, extract, extract_mc, review


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, allow_nan=False, sort_keys=True, separators=(",", ":"))
    path.chmod(0o400)


def run(stage, task):
    root = task / "inputs"
    receipt = root / "receipt.json"
    inputs = json.loads(receipt.read_text())
    keys = ("a", "b", "c") if stage == "exact" else ("mc",)
    if set(inputs) != set(keys):
        raise ValueError("handoff labels")
    pred = task / "predictions"
    pred.mkdir()
    products = [receipt, task / "record.json"]
    for key in keys:
        path = root / (key + ".npz")
        if digest(path) != inputs[key]["sha256"]:
            raise ValueError("handoff SHA")
        with np.load(path, allow_pickle=False) as data:
            if set(data.files) != {"conn", "j"}:
                raise ValueError("handoff fields")
            c, j = data["conn"], data["j"]
        if stage == "exact":
            result = extract(c, j)
        else:
            result = extract_mc(c[0], j[0], c[1:], j[1:])
            save(task / "review.json", review(result))
            products.append(task / "review.json")
        products.append(pred / (key + ".json"))
        save(products[-1], result)
    save(task / "record.json", dict(stage=stage, utc=datetime.now(timezone.utc).isoformat(),
         job_id=os.environ["SLURM_JOB_ID"], host=os.uname().nodename,
         code_sha256=digest(Path("protocol.sha256")), receipt_sha256=digest(receipt),
         release_sha256=digest(Path("release.json")) if stage == "mc" else None,
         numpy=np.__version__, scipy=scipy.__version__, python=sys.version, rules=RULES))
    lock = task / "sealed.sha256"
    with lock.open("x") as f:
        for path in products:
            print(digest(path), str(path), sep="  ", file=f)
    lock.chmod(0o400)


if __name__ == "__main__":
    run(sys.argv[1], Path(sys.argv[2]))
