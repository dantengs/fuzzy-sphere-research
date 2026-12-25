"""Private Julia subprocess transport. No Python eigensolver."""
from hashlib import sha256
import json
import os
from math import isfinite
from pathlib import Path
import subprocess
from types import SimpleNamespace

from sector_contract import sector_failures

CONTRACT = "62585602a637daeec346c02c49b21888b6c85c6760a08b30a76eec0e18afbf0d"
ROOT = Path(__file__).resolve().parent
READY = b"ED-v3-FuzzifiED-2.0.1\n"
LIMIT = 1 << 20


def command():
    if sha256((ROOT / "CONTRACT.md").read_bytes()).hexdigest() != CONTRACT:
        raise ValueError("contract")
    for name, expected in (("JULIA_LOAD_PATH", "@:@stdlib"), ("JULIA_PKG_OFFLINE", "true"),
                           ("JULIA_NUM_THREADS", "1"), ("OPENBLAS_NUM_THREADS", "1"),
                           ("OMP_NUM_THREADS", "1"), ("MKL_NUM_THREADS", "1")):
        if os.environ[name] != expected:
            raise ValueError("environment")
    julia, project, depot = (Path(os.environ[k]) for k in
                             ("ED_JULIA", "ED_PROJECT", "JULIA_DEPOT_PATH"))
    if not all(p.is_absolute() for p in (julia, project, depot)) or os.pathsep in str(depot):
        raise ValueError("paths")
    if not depot.is_dir() or not all(p.is_file() for p in (
            julia, project / "Project.toml", project / "Manifest.toml", ROOT / "formal.jl")):
        raise ValueError("assets")
    return [str(julia), "--startup-file=no", "--history-file=no", "--compiled-modules=no", "--threads=1",
            "--project=" + str(project), str(ROOT / "formal.jl")]


def unique(items):
    obj = dict(items)
    if len(obj) != len(items):
        raise ValueError("duplicate key")
    return obj


RESIDUALS = set(("hermiticity commutators orthonormality projection completeness "
                 "eigenpairs imaginary exponential spectral").split())


def check_frame(stage, data, checks):
    def number(x):
        return type(x) in (int, float) and isfinite(x)

    def matrix(rows):
        if type(rows) is not list or len(rows) != 4 or any(
                type(row) is not list or len(row) != 4 or not all(map(number, row))
                for row in rows):
            raise ValueError("matrix")

    if (type(checks.maxima) is not dict or set(checks.maxima) != RESIDUALS
            or any(not number(v) or v < 0 for v in checks.maxima.values())
            or type(checks.failures) is not list
            or any(type(msg) is not str for msg in checks.failures)):
        raise ValueError("checks")
    if stage == "H0":
        matrix(data)
        return
    if type(data) is not dict:
        raise ValueError("section")
    if stage in ("unsplit", "diagnostics"):
        keys = {"residuals", "failures"}
        if stage == "diagnostics":
            keys.update(("dimension", "multiplicities"))
        if set(data) != keys or data["residuals"] != checks.maxima or data["failures"] != checks.failures:
            raise ValueError("checks snapshot")
    if stage == "spectra" and set(data) != {"spectra", "dimension", "multiplicities"}:
        raise ValueError("spectra")
    if stage.startswith("finite_"):
        matrix(data["G"])
        matrix(data["K"])


def receive(proc, done, sections):
    stream = proc.stdout
    if stream.readline(LIMIT) != READY:
        raise RuntimeError("Julia startup")
    done("reference_import")
    saved = {}
    for stage in sections:
        raw = stream.readline(LIMIT)
        if not raw.endswith(b"\n"):
            raise RuntimeError("truncated frame")
        frame = json.loads(raw.decode("utf-8"), object_pairs_hook=unique)
        json.dumps(frame, allow_nan=False)
        if (set(frame) != {"stage", "data", "residuals", "failures"}
                or frame["stage"] != stage or frame["data"] is None):
            raise ValueError("frame")
        data = frame["data"]
        checks = SimpleNamespace(maxima=frame["residuals"], failures=frame["failures"])
        check_frame(stage, data, checks)
        if stage in ("finite_0_matrices", "finite_1_matrices"):
            if set(data) != {"beta", "G", "K"} or data["beta"] != (0.02, 0.04)[int(stage[7])]:
                raise ValueError("time")
        if stage in ("finite_0", "finite_1"):
            prev = saved[stage + "_matrices"]
            if set(data) != set(prev) | {"metric", "roots"} or any(
                    data[k] != prev[k] for k in prev):
                raise ValueError("matrix checkpoint")
        if stage == "diagnostics":
            first = saved["spectra"]
            if (any(data[k] != first[k] for k in ("dimension", "multiplicities"))
                    or data["residuals"] != checks.maxima or data["failures"] != checks.failures):
                raise ValueError("diagnostic checkpoint")
            finite = [saved["finite_0"], saved["finite_1"]]
            checks.failures.extend(sector_failures(
                data["dimension"], data["multiplicities"], first["spectra"],
                saved["projected"], finite))
            if any(v > 1e-10 for v in checks.maxima.values()) and not checks.failures:
                checks.failures.append("residual threshold")
            data["failures"] = checks.failures
        done(stage, data, checks)
        saved[stage] = data
    if stream.read(1) or proc.wait() != 0:
        raise RuntimeError("Julia termination")
    return dict(spectra=first["spectra"], diagnostics=data,
                matrices=dict(H0=saved["H0"], projected=saved["projected"], finite=finite))


def calculate(private, done, sections):
    with subprocess.Popen(command(), stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                          stderr=private, close_fds=True) as proc:
        try:
            return receive(proc, done, sections)
        except BaseException:
            if proc.poll() is None:
                proc.kill()
            raise
