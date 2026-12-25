"""Sealed, single-sector Python profile. Only the read command writes stdout."""
import hashlib
import importlib
import json
import os
import socket
import sys
import time
import traceback
from pathlib import Path

BASE = "b4512513e3816ed1af1f253fc01e4a49e5cc3602"
FROZEN = {
    "boundary.py": "f4ff5644c2df7717ed13e051022d164eb6b76ce6e208adade776e48e9576e08c",
    "vector.py": "eb24d9f499bbec29d383659c463aa79c11837a48aeb7b12bf1d298890b4d0785",
    "series.py": "dd731bb0ea3fca6f490811b7c28d9df283a59ac00641979d87b2c3e8475d54da",
}
TRIALS = {"boundary": ("even", "odd"), "vector": ("vector",)}
THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
PROFILE = {"main", "interaction", "sample", "model", "moments", "propagate", "encode"}
FAILURES = {"environment", "snapshot", "execution", "evidence", "timing"}


def require(test):
    if not test:
        raise ValueError("sealed check failed")


def digest(path):
    require(path.is_file() and not path.is_symlink())
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"


def write(path, value):
    with path.open("x", encoding="utf-8") as out:
        out.write(encode(value))


def load(path):
    # All control files have a unique canonical encoding. Reject duplicates,
    # nonfinite numbers and trailing data rather than forwarding input text.
    raw = path.read_bytes()
    value = json.loads(raw)
    require(raw == encode(value).encode())
    return value


def isolate(attempt):
    os.umask(0o077)
    require(attempt.is_absolute() and attempt.resolve() == attempt)
    attempt.mkdir(mode=0o700)
    with (attempt / "private.log").open("xb") as log:
        for fd in (1, 2):
            os.dup2(log.fileno(), fd)


def environment():
    host = socket.gethostname()
    threads = {name: os.environ[name] for name in THREADS}
    require(host.startswith("epyc9755") and os.environ["SLURM_JOB_ID"].isdigit())
    require(set(threads.values()) == {"1"})
    require(sys.flags.isolated and sys.dont_write_bytecode and not sys.flags.optimize)
    require(sys.version_info[:3] == (3, 9, 25))
    import numpy as np
    require(np.__version__ == "2.0.2")
    require(len(list(Path("/proc/self/task").iterdir())) == 1)
    return dict(host=host, job=os.environ["SLURM_JOB_ID"], python=sys.version,
                interpreter=sys.executable, numpy=np.__version__, threads=threads,
                affinity=sorted(os.sched_getaffinity(0)))


def reference(source):
    require(source.is_absolute() and source.resolve(strict=True) == source)
    require({f.name: digest(f) for f in source.iterdir()} == FROZEN)


def outputs(root, sector):
    expected = {"summary.json"} | {t + ".jsonl" for t in TRIALS[sector]}
    require(not root.is_symlink() and {p.name for p in root.iterdir()} == expected)
    return {name: digest(root / name) for name in expected}


def timed(module, name, elapsed, counts):
    target = getattr(module, name)

    def measure(*args, **kwargs):
        start = time.perf_counter_ns()
        result = target(*args, **kwargs)
        elapsed[name] += time.perf_counter_ns() - start
        counts[name] += 1
        return result

    setattr(module, name, measure)


def check_profile(times):
    require(set(times) == PROFILE)
    require(all(type(t) is int and 0 < t < 2**63 for t in times.values()))
    require(times["main"] >= times["sample"] + times["interaction"])
    require(times["main"] >= times["encode"])
    require(times["sample"] >= times["model"] + times["moments"])
    require(times["moments"] >= times["propagate"])


def profile(sector, source, attempt):
    isolate(attempt)
    receipt = dict(mode="profile", sector=sector, stage="pilot")
    try:
        reason = "snapshot"
        reference(source)
        require(source not in attempt.parents)
        reason = "environment"
        config = environment()
        write(attempt / "config.json", dict(**config, **receipt, commit=BASE,
              driver=digest(Path(__file__)), sources=FROZEN))
        sys.path.insert(0, str(source))
        mc = importlib.import_module(sector)
        for name in ("series", "boundary", sector):
            require(Path(sys.modules[name].__file__) == source / (name + ".py"))
        times = dict.fromkeys(PROFILE, 0)
        counts = dict.fromkeys(PROFILE, 0)
        for name in PROFILE:
            timed(mc, name, times, counts)
        reason = "execution"
        mc.main("pilot", attempt / "output")
        reason = "timing"
        n = len(TRIALS[sector])
        draws = n * (64 + 512)
        require(counts == dict(main=1, interaction=1, model=n, sample=n,
                               moments=draws, propagate=draws, encode=draws + 1))
        check_profile(times)
        reason = "evidence"
        reference(source)
        require(environment() == config)
        require((attempt / "private.log").stat().st_size == 0)
        locked = outputs(attempt / "output", sector)
        write(attempt / "lock.json", dict(files=locked, times=times,
              config=digest(attempt / "config.json")))
        write(attempt / "receipt.json", dict(**receipt, status="ok", timings_ns=times))
        return 0
    except BaseException:
        traceback.print_exc()
        write(attempt / "receipt.json", dict(**receipt, status="failed", reason=reason))
        return 1


def read_profile(sector, attempt):
    data = load(attempt / "receipt.json")
    fixed = dict(mode="profile", sector=sector, stage="pilot")
    if data["status"] == "failed":
        require(data["reason"] in FAILURES)
        require(data == dict(**fixed, status="failed", reason=data["reason"]))
        return data
    times = data["timings_ns"]
    check_profile(times)
    require(data == dict(**fixed, status="ok", timings_ns=times))
    config = load(attempt / "config.json")
    require(all(config[k] == v for k, v in fixed.items()))
    require(config["commit"] == BASE and config["sources"] == FROZEN)
    require(config["driver"] == digest(Path(__file__)))
    require((attempt / "private.log").stat().st_size == 0)
    require(load(attempt / "lock.json") == dict(files=outputs(attempt / "output", sector),
            times=times, config=digest(attempt / "config.json")))
    return data


def main(args):
    if args[0] == "read":
        _, mode, sector, stage, attempt = args
        require(mode == "profile" and sector in TRIALS and stage == "pilot")
        data = read_profile(sector, Path(attempt))
        sys.stdout.write(encode(data))
        return int(data["status"] != "ok")
    mode, sector, stage, source, attempt = args
    require(mode == "profile" and sector in TRIALS and stage == "pilot")
    return profile(sector, Path(source), Path(attempt))


if __name__ == "__main__":
    try:
        status = main(sys.argv[1:])
    except BaseException:
        # Missing or malformed control files do not authorize a report.
        status = 2
    sys.exit(status)
