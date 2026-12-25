"""Audit raw Stage-1 replicas without importing either native library.

Example: python dqcp_v2/verify_compute.py --out "$run/full"
Add --repeat "$run/releasecheck" to include the final guarded and replay runs.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


TOL = 1e-9
STAGES = ("frozen", "python", "sampler", "green", "spin", "guarded", "replay")
CONFIG = ("n", "replica", "chain_ids", "seed", "task_id", "slices", "pair_count",
          "warmup", "block_length", "measure_every", "total_sweeps", "measurements",
          "host", "python", "numpy", "library_sha256", "backend", "bridge", "green")
EXACT = {"final_fields", "final_step", "collective_step", "slice_steps", "series_accept"}


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(1024**2), b""):
            h.update(part)
    return h.hexdigest()


def read(folder):
    meta = json.loads((folder/"timing.json").read_text())
    execution = json.loads((folder/"execution.json").read_text())
    stage = folder.name
    if meta["stage"] != stage or len(meta["cpu"]) != 1 or any(
            b["num_threads"] != 1 for b in meta["blas"] if b["user_api"] == "blas"):
        raise ValueError(f"unexpected stage or thread plan in {folder}")
    for name in ("trace", "checkpoint", "extra"):
        doc = execution if name == "extra" else meta
        if digest(folder/(name+".npz")) != doc[name+"_sha256"]:
            raise ValueError(f"damaged {name} in {folder}")
    expected = ("python" if stage in ("frozen", "python") else "cpp",
                "python" if stage in ("frozen", "python", "sampler") else "cpp",
                "python" if stage in ("frozen", "python", "sampler", "green") else "cpp",
                "plain" if stage == "spin" else "guarded")
    if (execution["sampling"], execution["measurement"], execution.get("spin","python"),
            execution["tensor"]) != expected:
        raise ValueError(f"backend mismatch in {folder}")
    if stage != "frozen":
        info = execution["compute"]
        if (info["sampler_backend"], info["measurement_backend"]) != expected[:2]:
            raise ValueError(f"worker mismatch in {folder}")
        if "cpp" in expected[:2] and not info.get("compute_library_sha256"):
            raise ValueError(f"missing compute provenance in {folder}")
    c, length, m = len(meta["chain_ids"]), meta["total_sweeps"], meta["measurements"]
    if m != 3*meta["block_length"] or length != meta["warmup"] + m*meta["measure_every"]:
        raise ValueError(f"inconsistent length in {folder}")
    with np.load(folder/"extra.npz") as e, np.load(folder/"trace.npz") as t:
        shapes = [e[k].shape for k in e.files if k.startswith("M_")]
        if (len(shapes) != 8 or sum(s[3] for s in shapes) != 22 or
                any(s[:3] != (m,c,meta["pair_count"]) for s in shapes) or
                e["rng_sha256"].shape != (length,32) or e["collective_accept"].shape != (length,c)
                or t["accepted_bits"].shape != (length,c,(meta["slices"]+7)//8)
                or t["dd_flags"].shape != (m,c) or int(t["dd_flags"].sum()) != meta["dd_chain_measurements"]):
            raise ValueError(f"incomplete trace in {folder}")
    counts = execution["events"]
    if counts["reference_replays"] < counts["near_replays"] or (
            stage == "replay" and counts["near_replays"] < (3 if meta["warmup"] == 1 else 4)):
        raise ValueError(f"missing replay in {folder}")
    if stage not in ("guarded","replay") and counts["tensor_refinements"]:
        raise ValueError(f"unexpected tensor refinement in {folder}")
    return {**meta, "execution": execution}


def compare(first, second, *, strict=False):
    """Check discrete paths exactly. Scale floating discrepancies element by element."""
    detail = {}
    for file in ("checkpoint", "trace", "extra"):
        with np.load(first/(file+".npz")) as x, np.load(second/(file+".npz")) as y:
            if set(x.files) != set(y.files):
                raise ValueError(f"{file} array keys differ")
            for key in x.files:
                a, b = x[key], y[key]
                if (a.dtype != b.dtype or a.shape != b.shape or
                        not np.isfinite(a).all() or not np.isfinite(b).all()):
                    raise ValueError(f"invalid array {file}/{key}")
                same = bool(np.array_equal(a,b))
                required = strict or key in EXACT or a.dtype.kind in "iub"
                diagnostic = key.startswith("worst_") and not strict
                diff = scale = 0.
                if not same:
                    if a.dtype.kind in "iub":
                        a,b = a.astype(float), b.astype(float)
                    delta = abs(a-b)
                    diff = float(delta.max())
                    scale = float((delta/np.maximum(1.,np.maximum(abs(a),abs(b)))).max())
                row = dict(exact=same, max_abs=diff, max_scaled=scale,
                           diagnostic=diagnostic, required_exact=required,
                           passed=diagnostic or same or (not required and scale <= TOL))
                if key == "accepted_bits":
                    row["flips"] = int(np.unpackbits(x[key] ^ y[key]).sum())
                elif key == "collective_accept":
                    row["flips"] = int(np.count_nonzero(x[key] != y[key]))
                detail[file+"/"+key] = row
    measured = {k:v for k,v in detail.items() if not v["diagnostic"]}
    return dict(arrays=len(measured), exact=sum(v["exact"] for v in measured.values()),
                passed=all(v["passed"] for v in measured.values()),
                max_scaled=max((v["max_scaled"],k) for k,v in measured.items()),
                max_abs=max((v["max_abs"],k) for k,v in measured.items()), values=detail)


def verify(root, case, repeat=None):
    locations = {stage:root/case/stage for stage in STAGES}
    if repeat:
        locations.update({s+"_repeat":repeat/case/s for s in ("guarded", "replay")})
    records = {k:read(p) for k,p in locations.items()}
    ref = records["frozen"]
    for k,meta in records.items():
        if any(meta[p] != ref[p] for p in CONFIG):
            raise ValueError(f"configuration mismatch in {case} / {k}")
    if f"N{ref['n']}_r{ref['replica']}" != case:
        raise ValueError(f"mislabelled case {case}")
    pairs = list(zip(STAGES,STAGES[1:])) + [("frozen",s) for s in STAGES[2:]]
    if repeat:
        pairs += [("guarded","guarded_repeat"), ("replay","replay_repeat"),
                  ("frozen","guarded_repeat"), ("guarded_repeat","replay_repeat")]
    checks = {}
    for a,b in pairs:
        strict = (a,b) == ("frozen","python") or b == a+"_repeat"
        row = compare(locations[a],locations[b],strict=strict)
        checks[a+"_to_"+b] = row
        print(case, a, b, row["passed"], row["exact"], "/", row["arrays"], row["max_scaled"])
    sweeps = ref["total_sweeps"]*len(ref["chain_ids"])
    report = dict(records=records, checks=checks, tolerance=TOL, local=sweeps*ref["slices"],
                  collective=sweeps, components=ref["measurements"]*len(ref["chain_ids"])*ref["pair_count"]*22,
                  passed=all(r["passed"] for r in checks.values()))
    (root/case/"comparison.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")
    return report["passed"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--repeat", type=Path)
    parser.add_argument("--case", nargs="+", default=["N8_r0","N12_r0","N8_r1","N12_r1"])
    args = parser.parse_args()
    if not all([verify(args.out, c, args.repeat) for c in args.case]):
        raise SystemExit("raw mismatch, see comparison.json")
