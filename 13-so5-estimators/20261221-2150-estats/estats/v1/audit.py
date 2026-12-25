"""Run inside estats/v1 under Slurm. The only sample inputs are four MC archives."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import numpy as np
import scipy
from diagnostics import (CHAINS, THIRDS, ARRAYS, MEANS, SHIFTS, extract_group,
                         paired, influences, concentration)


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCES = {"mc01": "mc01", "fresh01": "score/fresh01/aggregate"}
FILES = ("trace", "blocks", "combined", "thirds")


def load_route():
    spec = importlib.util.spec_from_file_location("route_e", ROOT / "routeE/moments.py")
    route = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(route)
    rules = route.RULES
    if (rules["weights"] != [12, 6, 4, 3] or rules["first"] != 0
            or rules["shifts"] != SHIFTS or rules["dt_pair"] != .08
            or rules["chains"] != CHAINS or route.raw.RULES["J"]["main"] != [3, 11]
            or route.raw.RULES["box_width"] != 5):
        raise ValueError("unrecognized_protocol")
    return route


def check(actual, expected, name):
    # Input identity check only. This is not an acceptance criterion on the estimator.
    if (actual.shape != expected.shape or not np.isfinite(actual).all()
            or not np.allclose(actual, expected, rtol=5e-11, atol=5e-11)):
        raise ValueError("inconsistent_" + name)


def check_rows(trace, sl, rows, blocks=None):
    """Independently reweight every segment and deletion from signed complex traces."""
    w = trace["weight"][:, sl]
    by_chain = w.sum(1)
    if blocks is not None:
        check(by_chain, blocks["weight"], "block_weight")
    keep = np.vstack([np.ones(CHAINS), 1 - np.eye(CHAINS)])
    den = keep @ by_chain
    if not np.isfinite(den).all() or np.any(den <= 0):
        raise ValueError("unusable_weight_totals")
    for key in MEANS:
        x = trace[key][:, sl]
        numer = np.einsum("rt,rt...->r...", w, x)
        if blocks is not None and key == "two":
            check(numer, blocks["singlet_two"], "block_two")
        ref = np.einsum("ir,r...->i...", keep / den[:, None], numer)
        check(rows[key], ref, key)
    disc = rows["late"][..., :, None] * rows["one"][..., None, :]
    check(rows["disc"], disc, "disc")
    check(rows["conn"], rows["two"] - disc, "conn")


def analyze(route, trace, blocks, groups, width):
    if trace["weight"].shape != (CHAINS, 3 * width):
        raise ValueError("wrong_sample_count")
    summary = {"groups": {}, "influence": {}}
    sealed = {"groups": {}, "influence": {}}
    for index, name in enumerate(("all",) + THIRDS):
        sl = slice((index-1)*width, index*width) if index else slice(None)
        block = {k: a[:, index-1] for k, a in blocks.items()} if index else None
        check_rows(trace, sl, groups[name], block)
        brief, detail = extract_group(route, groups[name], trace["weight"][:, sl])
        summary["groups"][name], sealed["groups"][name] = brief, detail

    b1, b3 = (sealed["groups"][b]["theta"] for b in ("B1", "B3"))
    summary["paired_B3_B1"], sealed["paired_B3_B1"] = paired(b1, b3)
    full_s = sealed["groups"]["all"]["extraction"]["S"]
    series = influences(trace, groups["all"], full_s)
    for key, h in series.items():
        summary["influence"][key], sealed["influence"][key] = concentration(h)
    return summary, sealed, {k: h for k, h in series.items() if h is not None}


def read(path, keys):
    with np.load(path, allow_pickle=False) as data:
        return {k: data[k] for k in keys}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write(path, data):
    with path.open("x") as out:
        json.dump(data, out, allow_nan=False, indent=2, default=lambda obj: obj.tolist())
        out.write("\n")


def main(stream):
    src = ROOT / SOURCES[stream]
    inputs = {name: src / (name + ".npz") for name in FILES}
    if any(p.resolve() != p for p in inputs.values()):
        raise ValueError("unexpected_input_path")
    output = HERE.parent / (stream + "-" + os.environ["SLURM_JOB_ID"])
    output.mkdir(mode=0o700)
    sealed = output / "sealed"
    sealed.mkdir(mode=0o700)
    hashes = {name: digest(p) for name, p in inputs.items()}
    # Avoid reading energy and unrelated archived fields, including from blocks.
    trace = read(inputs["trace"], MEANS + ("weight",))
    blocks = read(inputs["blocks"], ("weight", "singlet_two"))
    groups = {"all": read(inputs["combined"], ARRAYS)}
    with np.load(inputs["thirds"], allow_pickle=False) as data:
        for b in THIRDS:
            groups[b] = {k: data[b + "_" + k] for k in ARRAYS}
    route = load_route()
    summary, detail, series = analyze(route, trace, blocks, groups, 96)
    if hashes != {name: digest(p) for name, p in inputs.items()}:
        raise ValueError("input_change")
    detail["rules"] = route.RULES
    write(sealed / "evidence.json", detail)
    np.savez(sealed / "influences.npz", **series)
    write(output / "blind.json", summary)
    products = ["sealed/evidence.json", "sealed/influences.npz", "blind.json"]
    receipt = dict(stream=stream, inputs=hashes, lock=digest(HERE / "LOCK.sha256"),
                   python=sys.version, numpy=np.__version__, scipy=scipy.__version__,
                   host=os.environ["SLURMD_NODENAME"], job=os.environ["SLURM_JOB_ID"],
                   groups=["all", *THIRDS], chains=CHAINS, measurements_per_third_per_chain=96,
                   all_trace_rows_checked=True, products={k: digest(output / k) for k in products})
    write(output / "receipt.json", receipt)


if __name__ == "__main__":
    main(sys.argv[1])
