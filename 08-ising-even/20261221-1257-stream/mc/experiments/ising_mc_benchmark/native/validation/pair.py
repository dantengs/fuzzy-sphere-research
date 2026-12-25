"""Single gate per invocation. Only the read command emits public fields."""
import os
import subprocess
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parent / "review"
sys.path.insert(0, str(HERE))
from driver import (BASE, FROZEN, TRIALS, digest, encode, environment, isolate,
                    load, outputs, reference, require, write)

TESTS = {
    "test_series.py": "47769dac828576d378edc3296619feb5781889fd68c4c21d3b1d1612cb7629f0",
    "test_boundary.py": "dbb9e8b77b848ac4c0ff3e8e0fd95771b623b57907bf489bf6df6979d0f32565",
    "test_vector.py": "958159dfcdfc3d8306f7c110706098fb2c33aa897173337585668bfe0928c6e6",
}
BACKENDS = ("python", "native")
GATE = {"precheck": None, "replay": "precheck", "timing": "replay"}
REASONS = {"environment", "snapshot", "prerequisite", "python_worker",
           "native_worker", "comparison", "reconstruction", "timing", "evidence"}


def schedule(mode):
    return [BACKENDS, BACKENDS[::-1]] * 2 if mode == "timing" else [BACKENDS]


def snapshot(paths):
    ref, candidate, tests = map(Path, paths)
    for root in (ref, candidate, tests):
        require(root.is_absolute() and root.resolve(strict=True) == root)
    require(len({ref, candidate, tests}) == 3)
    reference(ref)
    require({p.name: digest(p) for p in tests.iterdir()} == TESTS)
    require({p.name for p in candidate.iterdir()} == set(FROZEN) | {"native"})
    code = candidate / "native"
    require(code.is_dir() and not code.is_symlink())
    compiled, = code.glob("_ising_mc*.so")
    required = {"__init__.py", "Makefile", "module.cpp", "kernel.hpp", compiled.name}
    names = {p.name for p in code.iterdir()}
    require(required <= names <= required | {".gitignore", "PLAN.md"})
    files = [candidate / name for name in FROZEN] + list(code.iterdir())
    hashes = {str(p.relative_to(candidate)): digest(p) for p in files}
    require(hashes["series.py"] == FROZEN["series.py"])
    harness = {name: digest(HERE / name) for name in
               ("driver.py", "worker.py", "pair.py", "audit.py", "PROTOCOL.md")}
    return dict(paths=paths, base=BASE, reference=FROZEN, candidate=hashes,
                tests=TESTS, harness=harness, edges=digest(REVIEW / "test_native_edges.py"))


def worker(mode, backend, sector, paths, root):
    root.mkdir(mode=0o700)
    ref, candidate, tests = paths
    source = ref if backend == "python" else candidate
    args = [sys.executable, "-I", "-B", "-W", "error", str(HERE / "worker.py"),
            mode, backend, sector, source]
    if mode == "precheck":
        args.extend((tests, str(REVIEW)))
    env = dict(os.environ, PWD=str(root), TMPDIR=str(root))
    env.pop("ISING_MC_BACKEND", None)
    with (root / "stdout").open("xb") as out, (root / "stderr").open("xb") as err:
        start = time.perf_counter_ns()
        result = subprocess.run(args, cwd=root, env=env, stdin=subprocess.DEVNULL,
                                stdout=out, stderr=err)
        duration = time.perf_counter_ns() - start
    write(root / "exit.json", dict(process=duration, status=result.returncode))
    require(result.returncode == 0)


def collect(root, mode, sector, runtime, times):
    require(not root.is_symlink())
    expected = {"exit.json", "runtime.json", "stdout", "stderr"}
    expected |= ({"models.json", "failure.jsonl"} if mode == "precheck"
                 else {"timing.json", "output"})
    require({p.name for p in root.iterdir()} == expected)
    require(not (root / "stdout").read_bytes() and not (root / "stderr").read_bytes())
    require(load(root / "runtime.json") == runtime)
    result = load(root / "exit.json")
    require(result["status"] == 0)
    evidence = {name: digest(root / name) for name in expected - {"output"}}
    if mode != "precheck":
        sample = dict(load(root / "timing.json"), process=result["process"])
        require(sample.keys() == times.keys())
        for name, value in sample.items():
            times[name].append(value)
        evidence["output"] = outputs(root / "output", sector)
    return evidence


def compare(root, mode, sector, config, previous=None, *, launch=False):
    times = {key: dict(process=[], main=[], sample=[], draw=[]) for key in BACKENDS}
    times["native"]["measure"] = []
    files = {}
    for i, order in enumerate(schedule(mode)):
        for backend in order:
            key = str(i) + "-" + backend
            branch = root / key
            if launch:
                try:
                    worker(mode, backend, sector, config["inputs"]["paths"], branch)
                except BaseException as error:
                    raise WorkerError(backend) from error
            files[key] = collect(branch, mode, sector, config["runtime"], times[backend])
            lock = root / (key + ".lock")
            if launch:
                write(lock, files[key])
            require(load(lock) == files[key])
        left, right = (str(i) + "-" + key for key in BACKENDS)
        if mode == "precheck":
            require(files[left]["models.json"] == files[right]["models.json"])
            require(files[left]["failure.jsonl"] == files[right]["failure.jsonl"])
            require(set(load(root / left / "models.json")) == set(TRIALS[sector]))
        else:
            require(files[left]["output"] == files[right]["output"])
            for name in files[left]["output"]:
                a, b = (root / key / "output" / name for key in (left, right))
                require(a.read_bytes() == b.read_bytes())
            if mode == "timing":
                require(files[left]["output"] == previous["0-python"]["output"])
    require(all(load(root / (key + ".lock")) == value for key, value in files.items()))
    return files, times


class WorkerError(Exception):
    pass


def check_times(times, mode):
    require(set(times) == set(BACKENDS))
    for key, scopes in times.items():
        names = ["process", "main", "sample", "draw"]
        if key == "native":
            names.append("measure")
        require(set(scopes) == set(names))
        for values in scopes.values():
            require(type(values) is list and len(values) == len(schedule(mode)))
            require(all(type(t) is int and 0 < t < 2**63 for t in values))
        for row in zip(*(scopes[name] for name in names)):
            require(list(row) == sorted(row, reverse=True))


def fixed(mode, sector):
    require(mode in GATE and sector in TRIALS)
    return dict(mode=mode, sector=sector, stage="pilot")


def success(mode, sector, times):
    receipt = dict(**fixed(mode, sector), status="ok")
    if mode != "precheck":
        check_times(times, mode)
    if mode == "timing":
        receipt["timings_ns"] = times
    return receipt


def prerequisite(mode, sector, inputs, prev):
    if not GATE[mode]:
        require(prev is None)
        return None
    path = Path(prev)
    require(path.is_absolute() and path.resolve(strict=True) == path)
    data, files = validate(GATE[mode], sector, path)
    require(data["status"] == "ok" and load(path / "config.json")["inputs"] == inputs)
    return files


def seal(root, config, files, receipt):
    require((root / "private.log").stat().st_size == 0)
    require(load(root / "config.json") == config)
    return dict(config=digest(root / "config.json"), files=files, receipt=receipt)


def validate(mode, sector, root):
    receipt = load(root / "receipt.json")
    if receipt["status"] == "failed":
        require(receipt["reason"] in REASONS)
        safe = dict(**fixed(mode, sector), status="failed", reason=receipt["reason"])
        require(receipt == safe)
        return safe, None
    config = load(root / "config.json")
    require(config["job"] == fixed(mode, sector))
    inputs = snapshot(config["inputs"]["paths"])
    require(inputs == config["inputs"])
    previous = prerequisite(mode, sector, inputs, config["previous"])
    files, times = compare(root, mode, sector, config, previous)
    safe = success(mode, sector, times)
    require(encode(receipt) == encode(safe))
    require(load(root / "lock.json") == seal(root, config, files, safe))
    return safe, files


def launch(mode, sector, paths, prev, root):
    isolate(root)
    try:
        reason = "snapshot"
        inputs = snapshot(paths)
        reason = "environment"
        runtime = environment()
        config = dict(job=fixed(mode, sector), inputs=inputs, previous=prev, runtime=runtime)
        write(root / "config.json", config)
        reason = "prerequisite"
        previous = prerequisite(mode, sector, inputs, prev)
        reason = "comparison"
        if mode == "precheck":
            from audit import test_rejections
            test_rejections(check_times)
        files, times = compare(root, mode, sector, config, previous, launch=True)
        if mode == "replay":
            reason = "reconstruction"
            from audit import audit
            audit(root / "0-python" / "output", sector,
                  load(Path(prev) / "0-python" / "models.json"))
        reason = "timing"
        receipt = success(mode, sector, times)
        reason = "evidence"
        require(snapshot(paths) == inputs and environment() == runtime)
        write(root / "lock.json", seal(root, config, files, receipt))
        write(root / "receipt.json", receipt)
        return 0
    except BaseException as error:
        traceback.print_exc()
        if isinstance(error, WorkerError):
            reason = error.args[0] + "_worker"
        write(root / "receipt.json", dict(**fixed(mode, sector),
                                         status="failed", reason=reason))
        return 1


def main(args):
    if args[0] == "read":
        _, mode, sector, stage, root = args
        require(stage == "pilot")
        receipt, _ = validate(mode, sector, Path(root))
        sys.stdout.write(encode(receipt))
        return int(receipt["status"] != "ok")
    mode, sector, stage, ref, candidate, tests, *rest = args
    require(stage == "pilot")
    fixed(mode, sector)
    require(len(rest) == (2 if GATE[mode] else 1))
    prev = rest[0] if GATE[mode] else None
    return launch(mode, sector, [ref, candidate, tests], prev, Path(rest[-1]))


if __name__ == "__main__":
    try:
        status = main(sys.argv[1:])
    except BaseException:
        status = 2
    sys.exit(status)
