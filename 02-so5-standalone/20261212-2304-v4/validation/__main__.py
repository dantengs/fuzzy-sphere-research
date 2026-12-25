"""python -B -m validation TINY_RUN REPORT.json"""
import argparse
import json
import os
from pathlib import Path
import traceback

import numpy as np
import scipy

from frontend import archive, config
from frontend.operators import _harmonic
from . import ed
from .fock import projected
from .path import measure, trajectory


TINY = Path(__file__).resolve().parents[1]/"configs"/"tiny.json"
TOL = 1e-11


def harmonics(n):
    errors = {f"{l},{m}": float(abs(y-_harmonic(n, l, m)).max())
              for l, m, y in projected(n)}
    return dict(n=n, errors=errors, passed=len(errors) == 9 and max(errors.values()) <= 1e-12)


def compare(actual, expected):
    x, y = np.asarray(actual), np.asarray(expected)
    if x.shape != y.shape or not x.size or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("invalid trace shape or values")
    delta = abs(x.astype(complex)-y)
    scaled = delta/np.maximum(1, np.maximum(abs(x), abs(y)))
    tol = 0. if y.dtype.kind == "b" else TOL
    return dict(shape=list(x.shape), max_abs=float(delta.max()), max_scaled=float(scaled.max()),
                worst_index=list(map(int, np.unravel_index(scaled.argmax(), x.shape))),
                tolerance=tol, passed=bool(scaled.max() <= tol))


def check_trace(cfg, data):
    expected = trajectory(cfg)
    observations = [measure(cfg, path) for path in expected["layers"]]
    expected.update({k: [o[k] for o in observations] for k in observations[0]})
    return {k: compare(data[k], value) for k, value in expected.items()}


def validate(run, report):
    meta = json.loads((run/"input.json").read_text())
    cfg = config.validate(meta["config"])
    receipt, data = archive.generation(run)
    config.check_implementation(meta["versions"], receipt, archive.read(run/"input.bin"))
    if (cfg != json.loads(TINY.read_text()) or meta["versions"] != config.VERSIONS
            or archive.digest(run/"input.bin") != meta["input_sha256"]
            or archive.identity([meta["problem_id"], meta["versions"], cfg, meta["arrays"]]) != meta["run_id"]
            or any(receipt[k] != meta[k] for k in ("problem_id", "run_id", "input_sha256"))
            or receipt["mode"] != "full/-1/-1" or receipt["sweep"] != 15 or receipt["measurements"] != 6):
        raise ValueError("expected a complete, unforced configs/tiny.json full run")
    report.update(receipt=receipt, config=cfg, versions=meta["versions"])
    report["harmonics"] = [harmonics(n) for n in (3, 8, 12)]
    report["ed"] = [ed.check(n) for n in (2, 3)]
    report["trace"] = check_trace(cfg, data)
    report["passed"] = all(t["passed"] for t in
                           report["harmonics"] + report["ed"] + list(report["trace"].values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    dest = args.report.resolve()
    if dest.exists() or args.run.resolve() in dest.parents:
        parser.error("choose a new report outside the run directory")
    report = dict(passed=False, job=os.getenv("SLURM_JOB_ID"), numpy=np.__version__,
                  scipy=scipy.__version__, scale="abs(x-y)/max(1,abs(x),abs(y))")
    try:
        validate(args.run, report)
    except Exception:
        report["error"] = traceback.format_exc()
        print(report["error"])
    archive.write_json(dest, report)
    print(dest, report["passed"])
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
