"""Private Julia subprocess transport. No Python eigensolver."""
from base64 import b64encode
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


TOL = 1e-10


def check_history(previous, checks):
    maxima, failures = checks.maxima, checks.failures
    if failures[:len(previous.failures)] != previous.failures:
        raise ValueError("failure history")
    raised = set()
    for key, value in maxima.items():
        old = previous.maxima[key]
        if value < old:
            raise ValueError("residual regression")
        if value > TOL and value > old:
            raised.add(key)

    # The driver names threshold failures category/check. Preserve opaque
    # labels too, but never reuse a prior failure to cover a new violation.
    unnamed = 0
    for label in failures[len(previous.failures):]:
        category, sep, _ = label.partition("/")
        if sep and category in RESIDUALS:
            if maxima[category] <= TOL:
                raise ValueError("spurious threshold failure")
            raised.discard(category)
        elif not sep and label.strip():
            unnamed += 1
    if len(raised) > unnamed:
        raise ValueError("unreported threshold violation")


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
    if stage in ("spectra", "diagnostics"):
        counts = data.get("multiplicities")
        if (type(data.get("dimension")) is not int or data["dimension"] < 0
                or type(counts) is not dict
                or any(type(n) is not int or n < 0 for n in counts.values())):
            raise ValueError("integer counts")
    if stage in ("unsplit", "diagnostics"):
        keys = {"residuals", "failures"}
        if stage == "diagnostics":
            keys.update(("dimension", "multiplicities"))
        if (set(data) != keys or data["residuals"] != checks.maxima
                or not all(map(number, data["residuals"].values()))
                or data["failures"] != checks.failures):
            raise ValueError("checks snapshot")
    if stage == "spectra" and set(data) != {"spectra", "dimension", "multiplicities"}:
        raise ValueError("spectra")
    if stage.startswith("finite_"):
        matrix(data["G"])
        matrix(data["K"])


def _retain(private, raw):
    # Bounded private stderr records. No frame bytes in public exceptions.
    digest = sha256(raw).hexdigest()
    for offset in range(0, len(raw), 2048):
        record = dict(rejected_sha256=digest, length=len(raw), offset=offset,
                      base64=b64encode(raw[offset:offset+2048]).decode("ascii"))
        chunk = json.dumps(record).encode("ascii") + b"\n"
        try:
            while chunk:
                sent = os.write(private, chunk)
                if not sent:
                    return
                chunk = chunk[sent:]
        except OSError:
            return


def receive(proc, done, sections, private=None):
    raw = b""

    def read_record():
        nonlocal raw
        raw = proc.stdout.readline(LIMIT)
        return raw

    try:
        return _receive(proc, done, sections, read_record)
    except BaseException:
        if private is not None and raw:
            _retain(private, raw)
        raise


def _receive(proc, done, sections, read_record):
    if read_record() != READY:
        raise RuntimeError("Julia startup")
    done("reference_import")
    previous = SimpleNamespace(maxima=dict.fromkeys(RESIDUALS, 0), failures=[])
    saved = {}
    for stage in sections:
        raw = read_record()
        if not raw.endswith(b"\n"):
            raise RuntimeError("truncated frame")
        frame = json.loads(raw.decode("utf-8"), object_pairs_hook=unique)
        json.dumps(frame, allow_nan=False)
        if (type(frame) is not dict or set(frame) != {"stage", "data", "residuals", "failures"}
                or frame["stage"] != stage or frame["data"] is None):
            raise ValueError("frame")
        data = frame["data"]
        checks = SimpleNamespace(maxima=frame["residuals"], failures=frame["failures"])
        check_frame(stage, data, checks)
        check_history(previous, checks)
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
            data["failures"] = checks.failures
        previous = checks
        done(stage, data, checks)
        saved[stage] = data
    if read_record() or proc.wait() != 0:
        raise RuntimeError("Julia termination")
    return dict(spectra=first["spectra"], diagnostics=data,
                matrices=dict(H0=saved["H0"], projected=saved["projected"], finite=finite))


def calculate(private, done, sections):
    with subprocess.Popen(command(), stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                          stderr=private, close_fds=True) as proc:
        try:
            return receive(proc, done, sections, private)
        except BaseException:
            if proc.poll() is None:
                proc.kill()
            raise
