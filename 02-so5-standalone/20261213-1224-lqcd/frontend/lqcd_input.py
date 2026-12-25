"""Frozen PP1 inputs for exploratory T fits. No spectral reference or fit tables."""
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import numpy as np

from . import physical_study as pp


# docs/physical_lock.md. This receipt pins the plan, seal, row order and blocks.
REPORT = "fb514674995e07224fe67e39ce7a99a73b149140e488b7e3023594e5775cfc0b"


def _checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"PP1 digest mismatch: {path.name}")
    return data


def _check_rows(plan, seal, checks, n):
    if (plan["schema"] != pp.PLAN or set(plan["points"]) != {"8", "12"}
            or plan["operators"]["tensor_T"] != ["global", "dipoles", "contact"]):
        raise ValueError("wrong PP1 study or T operators")
    pp._unique(plan)
    point = plan["points"][str(n)]
    streams = point["streams"]
    records = seal["chains"][str(n)]
    if point["config"] != pp.settings(n) or len(streams) != 384 or len(records) != 384:
        raise ValueError("wrong PP1 settings or chain count")
    for i, (entry, record) in enumerate(zip(streams, records)):
        chain = record["chain"]
        if (chain["chain_id"] != i or chain["run_id"] != entry["run"]
                or chain["input_sha256"] != entry["input"]):
            raise ValueError("PP1 chain identity mismatch")
    order = sorted(range(384), key=lambda i:
                   sha256(("pp1-split/" + streams[i]["stream"]).encode()).digest())
    if (point["train"] != order[:128] or point["hold"] != order[128:]
            or checks["role_order"] != order or [r["chain"] for r in checks["per_chain"]] != order):
        raise ValueError("wrong PP1 split or block row order")


def load_pp1(root, n):
    """Return real symmetric chain numerators [384,17,3,3] and weights [384].

    Rows are already in train (128) then holdout (256) order in the archive.
    Each block numerator already includes the bridge weight exactly once.
    """
    if n not in pp.SIZES:
        raise ValueError("PP1 requires N=8 or 12")
    root = Path(root)
    results = root / "results"
    report = json.loads(_checked(results / "report.json", REPORT))
    if (results / "COMPLETE").read_bytes() != REPORT.encode() or report["status"] != pp.STATUS:
        raise ValueError("incomplete PP1 results")
    plan = json.loads(_checked(root / "plan.json", report["plan"]))
    seal = json.loads(_checked(root / "seal.json", report["seal"]))
    if seal["plan"] != report["plan"]:
        raise ValueError("PP1 seal does not match plan")
    checks = f"n{n}_checks.json"
    _check_rows(plan, seal, json.loads(_checked(results / checks, report["files"][checks])), n)
    name = f"n{n}_blocks.npz"
    with np.load(BytesIO(_checked(results / name, report["files"][name])), allow_pickle=False) as data:
        x, w = data["tensor_T"], data["weight"]
    if (x.shape != (384, 3, 17, 3, 3) or x.dtype != np.dtype("<c16")
            or w.shape != (384, 3) or w.dtype != np.dtype("<f8")
            or not np.isfinite(x).all() or not np.isfinite(w).all() or np.any(w < 0)):
        raise ValueError("invalid PP1 matrix or weights")
    x, w = x.sum(1).real, w.sum(1)
    if np.any(w <= 0):
        raise ValueError("zero PP1 chain weight")
    return .5*(x + x.swapaxes(-1, -2)), w
