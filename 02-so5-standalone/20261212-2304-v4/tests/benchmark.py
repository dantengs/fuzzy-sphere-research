"""Short deterministic checks against archived v2 raw data and C++ restarts.

Usage: python -m tests.benchmark GOLDEN OUT BINARY BLAS [--openblas-coretype CORE]
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
from tempfile import mkdtemp
from time import perf_counter
import traceback

import numpy as np

from frontend.archive import digest, generation, identity, write_json
from frontend.config import validate
from frontend.run import launch
from .fixtures import verified
from .legacy import discrepancy, EPS


LIMIT = 64 * EPS
ROOT = Path(__file__).resolve().parents[1]
SAMPLER = {"fields", "accepted", "target", "slice_steps", "collective_step",
           "collective_accept", "reweight", "rng_words"}
MEASURE = {"energy", "m2", "structure", "spin", "spin_one", "singlet_one", "singlet_two"}


def keys(cfg, stage, backend):
    names = set(SAMPLER)
    if cfg["trace"] == 2:
        names.update(("initial_fields", "initial_layers", "layers"))
    if stage in ("green", "full"):
        names.add("dd")
        if cfg["trace"] == 2:
            names.add("greens")
    if stage == "full":
        names.update(MEASURE, ("components", "accept", "weight"))
        if backend == "cpp":
            names.add("refined")
        names.update(f"B{i}_{k}" for i in (1, 2, 3) for k in MEASURE | {"count", "weight"})
    return names


def _oracle(snapshot, name, cfg, backend):
    path = f"{name}-{backend}.npz"
    meta = json.loads(snapshot[f"{name}-{backend}.json"])
    impl = meta["backend"]
    if (meta["config"] != cfg or meta["config_hash"] != identity(cfg)
            or impl["sampler_backend"] != backend or impl["measurement_backend"] != backend
            or (backend == "cpp" and impl["tensor_mode"] != "guarded")):
        raise ValueError(f"invalid reference digest, stream, configuration or backend for {path}")
    with np.load(BytesIO(snapshot[path]), allow_pickle=False) as data:
        expected = keys(cfg, "full", backend)
        if set(data.files) != expected:
            raise ValueError(f"reference keys differ for {path}: {set(data.files)^expected}")
        return {k: data[k] for k in data.files}, meta["file"]


def compare(actual, expected, names, *, bitwise=False):
    """Report every field even if one fails. Locations are zero-based."""
    values = {}
    for name in sorted(names):
        try:
            x, y = actual[name], expected[name]
            if x.dtype != y.dtype:
                raise ValueError(f"dtype {x.dtype} vs {y.dtype}")
            row = discrepancy(name, x, y)
            row["required_exact"] = bitwise or name == "accept" or y.dtype.kind in "iub"
            if bitwise:
                row["exact"] = x.tobytes() == y.tobytes()
                if not row["exact"] and "first_difference" not in row:
                    byte = np.frombuffer(x.tobytes(), "u1") != np.frombuffer(y.tobytes(), "u1")
                    row["first_difference"] = [int(i) for i in np.unravel_index(byte.argmax()//x.itemsize, x.shape)]
            row["passed"] = row["exact"] or (not row["required_exact"] and row["max_scaled"] <= LIMIT)
            if name in ("accepted", "collective_accept"):
                row["flips"] = row["mismatches"]
        except (ValueError, KeyError, ArithmeticError) as err:
            row = dict(passed=False, exact=False, error=repr(err))
        values[name] = row
    failures = [k for k, v in values.items() if not v["passed"]]
    maxima = {k: max(((v[k], name) for name, v in values.items() if k in v), default=None)
              for k in ("max_abs", "max_scaled", "scaled_in_eps")}
    return dict(arrays=len(values), exact=sum(v["exact"] for v in values.values()),
                passed=bool(values) and not failures, failures=failures, values=values, **maxima)


def corrupt_latest(folder, receipt):
    # Only called for a freshly created, isolated short trajectory. Keep the
    # metadata and previous generation intact and change one byte of payload.
    checkpoints = folder/"checkpoints"
    number = receipt["generation"]
    previous = checkpoints/str(number-1)
    previous_id = digest(previous/"manifest.json")
    if previous_id != receipt["parent"] or previous_id != (previous/"COMPLETE").read_text().strip():
        raise ValueError("missing previous generation before damage test")
    path = checkpoints/str(number)/"state.bin"
    with path.open("r+b") as f:
        # Four trailer bytes follow the last f8. Flip its low bit so the
        # file remains parseable and rejection actually tests the digest.
        f.seek(-12, os.SEEK_END)
        last = f.read(1)[0]
        f.seek(-12, os.SEEK_END)
        f.write(bytes([last ^ 1]))
    try:
        generation(folder)
    except ValueError as err:
        if "damaged generation" in str(err):
            return previous_id
        raise
    raise ValueError("frontend accepted damaged checkpoint")


def trial(folder, cfg, stage, mode, binary, blas, entry, coretype=None):
    sweeps = cfg["warmup"] + 3*cfg["block_length"]*cfg["measure_every"]
    extra = ["--stage", stage]
    if mode == "forced":
        extra += ["--force-local", "1", "--force-collective", "2"]
    # Sweep 5 splits the first trace segment after its first measurement.
    # The corruption test at sweep 12 must recover from sweep 8.
    stops = {"restart": 4, "split": 5, "rollback": 12}
    if mode in stops:
        stop = stops[mode]
        launch(cfg, folder, binary, blas, extra=extra + ["--stop-after", str(stop)],
               benchmark_coretype=coretype)
        partial, _ = generation(folder)
        entry["interrupted"] = partial
        if partial["sweep"] != stop:
            raise ValueError("stop-after did not publish the requested sweep")
        if mode == "rollback":
            previous_id = corrupt_latest(folder, partial)
    launch(cfg, folder, binary, blas, extra=extra, benchmark_coretype=coretype)
    receipt, arrays = generation(folder)
    entry["receipt"] = receipt
    log = json.loads((folder/"logs"/(receipt["attempt"]+".json")).read_text())
    if log.get("benchmark_coretype")!=coretype:
        raise ValueError("benchmark OpenBLAS request changed")
    entry["solver"] = log["solver"]
    expected_start = 8 if mode == "rollback" else stops.get(mode, 0)
    if (log["status"] != "COMPLETE" or log["solver"]["stage"] != stage or
            log["solver"]["resumed"] != expected_start):
        raise ValueError(f"expected completed {stage} run resumed at {expected_start}")
    if mode == "rollback":
        rebuilt = folder/"checkpoints"/str(partial["generation"]+1)
        manifest = json.loads((rebuilt/"manifest.json").read_text())
        entry["recovered"] = manifest
        if (receipt["parent"] != digest(rebuilt/"manifest.json") or manifest["parent"] != previous_id
                or manifest["sweep"] != stop or digest(rebuilt/"state.bin") != partial["sha256"]
                or manifest["sha256"] != partial["sha256"]):
            raise ValueError("rollback did not exactly regenerate the damaged state from its parent")
    state = arrays["_state"]
    digests=arrays["field_sha256"]
    if (digests.shape!=(receipt["measurements"],32) or digests.dtype!=np.uint8
            or digests[-1].tobytes()!=sha256(arrays["fields"].tobytes()).digest()):
        raise ValueError("measurement field fingerprint mismatch")
    entry["state"] = state.tolist()
    if (receipt["sweep"] != sweeps or state.shape != (4,) or state.dtype != np.dtype("i4")
            or state[0] != sweeps or state[3] != receipt["measurements"]
            or state[3] != 3*cfg["block_length"]):
        raise ValueError("invalid sweep or measurement counters")
    if mode == "forced" and (state[1] != 2 or state[2] != 2):
        raise ValueError("expected two forced near-decision replays")
    return arrays


def benchmark(golden, out, binary, blas, openblas_coretype=None):
    out.mkdir(parents=True, exist_ok=True)
    report = dict(passed=False, job=os.getenv("SLURM_JOB_ID"), eps=EPS, tolerance=LIMIT,
                  scale="abs(new-old)/max(1,abs(new),abs(old))", secondary="python",
                  oracles={}, cases={},preexisting={},requested_openblas_coretype=openblas_coretype,
                  python_openblas_coretype=os.getenv("OPENBLAS_CORETYPE"))
    path = out/"benchmark.json"
    try:
        snapshot = verified(golden)
        root = Path(mkdtemp(prefix="trials-", dir=out))
        report.update(folder=str(root), binary=digest(binary), blas=digest(blas))
        for name in ("tiny", "n8_probe"):
            cfg = validate(json.loads((ROOT/"configs"/(name+".json")).read_text()))
            references = {}
            for backend in ("cpp", "python"):
                references[backend], fingerprint = _oracle(snapshot, name, cfg, backend)
                report["oracles"][name+"-"+backend] = fingerprint
            report["preexisting"][name] = compare(references["cpp"], references["python"],
                                                    keys(cfg,"full","python"))
            clean = None
            runs = [("full", "regular")]
            if name == "tiny":
                runs = [("sampler", "regular"), ("green", "regular")] + runs + [
                    ("full", mode) for mode in ("forced", "restart", "split", "rollback")]
            for stage, mode in runs:
                key = f"{name}-{stage}-{mode}"
                entry = report["cases"][key] = dict(passed=False)
                start = perf_counter()
                try:
                    arrays = trial(root/key, cfg, stage, mode, binary, blas, entry, openblas_coretype)
                    for backend, reference in references.items():
                        entry[backend] = compare(arrays, reference, keys(cfg, stage, backend))
                    if stage == "full" and mode == "regular":
                        clean = arrays
                    if mode in ("restart", "split", "rollback"):
                        if clean is None:
                            raise ValueError("uninterrupted output unavailable")
                        if mode == "split":
                            regular = report["cases"][f"{name}-full-regular"]["receipt"]
                            if entry["interrupted"]["measurements"] != 1 or entry["receipt"]["sha256"] == regular["sha256"]:
                                raise ValueError("off-cycle interruption did not split the trace")
                        entry["restart_exact"] = compare(arrays, clean, set(arrays) | set(clean), bitwise=True)
                    # Keep the Python comparison independent. Only allow its
                    # measured pre-existing discrepancy plus round-off.
                    previous = report["preexisting"][name]["values"]
                    entry["secondary_regressions"] = [
                        k for k,v in entry["python"]["values"].items()
                        if not v["passed"] and (v.get("required_exact",True) or
                            v["max_scaled"] > previous[k]["max_scaled"] + LIMIT)]
                    if mode=="restart":
                        # Crash after publishing the last generation but before
                        # replacing the optional convenience pointer.
                        where=root/key
                        (where/"checkpoints"/"latest").write_text("0\n")
                        launch(cfg,where,binary,blas,extra=["--stage",stage],benchmark_coretype=openblas_coretype)
                        entry["index_repaired"] = generation(where)[0]==entry["receipt"]
                    entry["passed"] = (entry["cpp"]["passed"] and not entry["secondary_regressions"]
                            and entry.get("restart_exact", {"passed":True})["passed"]
                            and entry.get("index_repaired",True))
                except Exception:
                    entry["error"] = traceback.format_exc()
                entry["elapsed_s"] = perf_counter()-start
                print(key, entry["passed"], entry.get("cpp", {}).get("scaled_in_eps"),
                      entry.get("cpp", {}).get("failures"), entry.get("error", ""), flush=True)
                write_json(path, report)
        report["passed"] = all(e["passed"] for e in report["cases"].values())
    except Exception:
        report["error"] = traceback.format_exc()
        print(report["error"], flush=True)
    write_json(path, report)
    return report["passed"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("golden", "out", "binary", "blas"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--openblas-coretype",help="request a compatible native OpenBLAS kernel in fresh trials only")
    args = parser.parse_args()
    raise SystemExit(0 if benchmark(**vars(args)) else 1)
