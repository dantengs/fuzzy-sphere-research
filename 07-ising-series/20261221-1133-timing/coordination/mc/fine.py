"""MC-only engineering replay. Separate ROOT-approved verify and timing jobs.

Only read emits a receipt. Every invocation uses exactly one named sector.
Fine at beta 2, dt .0125, 160 layers, 128 discarded and 512 retained per
trial. No new streams or pooled inference. The single fresh observation is
the verified compiled CLI. Ready times cover four full main calls after one
predeclared untimed identical call. No filesystem cache control or JIT claim.
"""
import hashlib
import importlib
import os
import resource
import subprocess
import sys
import time
import traceback
from pathlib import Path

PIN = "2412a1cd17ed84cb76094f388f54d72f49ab0125"
SCRIPT = Path(__file__).resolve()
SUITE_SHA = "df4276a8f4b0cba7e71d3dcd0cf4ea8e406160d459ed3be9705dd70a16913d81"
EXT_SHA = "af486bdacf9b5621924fa9e42719bf2356453cfd0d153299654c703a81a87899"
PINS = {
    "build-1/candidate/series.py": "dd731bb0ea3fca6f490811b7c28d9df283a59ac00641979d87b2c3e8475d54da",
    "build-1/candidate/boundary.py": "f687e838068f8a13d17d4e095aeb25e9de8ee9cadfb29d6ee805879135c88e42",
    "build-1/candidate/vector.py": "81d1c9c3a4eb6e938cfa126d1463b3498542540781e368b0a9500eb26266ce4b",
    "build-1/candidate/native/__init__.py": "881a2d244e436950b46996c55938166f42bbbd2ea453303674e5e51e240c2254",
    "build-1/candidate/native/kernel.hpp": "2878af29c8079074af3fbb16a7fa05da3e1c2bbd66fa83c86b7fd050ae8893e1",
    "build-1/candidate/native/module.cpp": "db3616d0ee2f76afb8dc7f3f1d095a41559ab2e286180115d6574f4800ddceee",
    "tests/test_series.py": "47769dac828576d378edc3296619feb5781889fd68c4c21d3b1d1612cb7629f0",
    "tests/test_boundary.py": "dbb9e8b77b848ac4c0ff3e8e0fd95771b623b57907bf489bf6df6979d0f32565",
    "tests/test_vector.py": "958159dfcdfc3d8306f7c110706098fb2c33aa897173337585668bfe0928c6e6",
}
REASONS = {"snapshot", "environment", "scripted", "python", "native", "identity",
           "prerequisite", "warm", "evidence"}


def sha(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def inputs():
    d.reference(ref)
    for name, expected in PINS.items():
        path = snap / name
        d.require(path.resolve(strict=True) == path and sha(path) == expected)
    d.require(d.digest(extension) == EXT_SHA and sha(suite / "driver.py") == SUITE_SHA)
    return dict(base=d.BASE, candidate=PIN, root=str(snap), script=d.digest(SCRIPT),
                sources={name: d.digest(snap / name) for name in PINS},
                binary=EXT_SHA, harness=d.digest(suite / "driver.py"))


def compiled():
    sys.path.insert(0, str(app))
    mc = importlib.import_module(sector)
    cpp = importlib.import_module("native._ising_mc")
    for name in ("boundary", "series", sector):
        d.require(Path(sys.modules[name].__file__) == app / (name + ".py"))
    selector = sys.modules["boundary"].measurement_backend
    d.require(Path(cpp.__file__) == extension and selector(mc._python_measure) is cpp.measure)
    stream = 305 if sector == "boundary" else 405
    d.require(mc.STAGES["fine"] == (stream, 2., .0125, 128, 512))
    return mc


def identical(a, b):
    names = d.outputs(a, sector)
    d.require(names == d.outputs(b, sector))
    d.require(all((a / name).read_bytes() == (b / name).read_bytes() for name in names))


def scripted(root):
    import unittest
    from unittest.mock import patch
    import numpy as np

    mc = compiled()
    sys.path.insert(0, str(snap / "tests"))
    fixtures = importlib.import_module("test_" + sector)
    d.require(fixtures.mc is mc)
    cfg, coeff, case = mc.STAGES["fine"], mc.interaction(), unittest.TestCase()
    for backend in ("python", "native"):
        records = []

        def fake(seed):
            slot = len(records) if sector == "boundary" else 2
            d.require(seed == [20261221, cfg[0], slot])
            if sector == "boundary":
                rate = mc.model(1 - 2 * slot, coeff, cfg[1])[2]
                rng = fixtures.Scripted(case, slot, cfg, rate)
            else:
                rng = fixtures.Scripted(case, cfg, mc.model(coeff, cfg[1])[2])
            records.append(rng)
            return rng

        with patch.dict(os.environ, ISING_MC_BACKEND=backend), \
                patch.object(np.random, "PCG64", fake), \
                patch.object(np.random, "Generator", lambda x: x):
            mc.main("fine", root / ("scripted-" + backend))
        d.require(len(records) == len(d.TRIALS[sector]))
        d.require(all(x.index == 512 and x.pending is None for x in records))
    identical(root / "scripted-python", root / "scripted-native")


def children_cpu():
    use = resource.getrusage(resource.RUSAGE_CHILDREN)
    return round((use.ru_utime + use.ru_stime) * 1e9)


def direct(root, key, src):
    cmd = [sys.executable, "-B", "-E", "-s", str(src / (sector + ".py")),
           "fine", str(root / key)]
    work = root / (key + "-work")
    work.mkdir(mode=0o700)
    with (work / "stdout").open("xb") as out, (work / "stderr").open("xb") as err:
        env = dict(os.environ, PWD=str(work), TMPDIR=str(work))
        cpu, start = children_cpu(), time.perf_counter_ns()
        code = subprocess.run(cmd, cwd=work, env=env, stdin=subprocess.DEVNULL,
                              stdout=out, stderr=err).returncode
        wall, cpu = time.perf_counter_ns() - start, children_cpu() - cpu
    d.write(work / "exit.json", dict(argv=cmd, status=code, wall=wall, cpu=cpu))
    d.require(code == 0 and not (work / "stdout").stat().st_size
              and not (work / "stderr").stat().st_size)
    d.write(work / "files.json", d.outputs(root / key, sector))


def warm_worker(root):
    runtime = d.environment()
    mc = compiled()
    for i in range(5):
        d.require(sys.stdin.buffer.readline() == b"go\n")
        path = root / str(i)
        cpu, start = time.process_time_ns(), time.perf_counter_ns()
        mc.main("fine", path)
        wall, cpu = time.perf_counter_ns() - start, time.process_time_ns() - cpu
        if i:
            d.write(root / f"{i}.json", dict(wall=wall, cpu=cpu))
        print("closed", flush=True)
    d.require(runtime == d.environment())
    d.write(root / "worker.json", runtime)


def ready(root, original):
    # The worker receives only its own fresh directory. Each completed output
    # must match the locked baseline before the next identical call is allowed.
    cmd = [sys.executable, "-I", "-B", "-W", "error", str(SCRIPT),
           "_worker", sector, str(snap), str(root)]
    with (root / "stdout").open("xb") as out, (root / "stderr").open("xb") as err, \
            subprocess.Popen(cmd, cwd=root, env=dict(os.environ, PWD=str(root)),
                             stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=err) as child:
        for i in range(5):
            child.stdin.write(b"go\n")
            child.stdin.flush()
            line = child.stdout.readline()
            out.write(line)
            d.require(line == b"closed\n")
            identical(original, root / str(i))
        extra = child.stdout.read()
        out.write(extra)
        code = child.wait()
        d.write(root / "worker-exit.json", dict(argv=cmd, status=code))
        d.require(code == 0 and not extra and not (root / "stderr").stat().st_size)
    d.require(d.load(root / "worker.json") == d.environment())


def artifacts(root):
    files = {}
    for path in root.rglob("*"):
        d.require(not path.is_symlink())
        if path.is_file() and path not in (root / "lock.json", root / "receipt.json"):
            files[str(path.relative_to(root))] = d.digest(path)
    d.require(not (root / "private.log").stat().st_size)
    return files


def success(mode, root, previous):
    data = dict(mode=mode, sector=sector, stage="fine", status="ok")
    if mode == "timing":
        cold = d.load(previous / "native-work" / "exit.json")
        warm = [d.load(root / f"{i}.json") for i in range(1, 5)]
        times = {}
        for metric in ("wall", "cpu"):
            times["fresh_" + metric] = [cold[metric]]
            times["warm_" + metric] = [row[metric] for row in warm]
        d.require(all(type(t) is int and 0 < t < 2**63 for row in times.values() for t in row))
        data["timings_ns"] = times
    return data


def validate(mode, root):
    d.require(root.is_absolute() and root.resolve(strict=True) == root)
    data = d.load(root / "receipt.json")
    if data["status"] == "failed":
        d.require(data["reason"] in REASONS)
        safe = dict(mode=mode, sector=sector, stage="fine", status="failed", reason=data["reason"])
    else:
        cfg = d.load(root / "config.json")
        d.require(cfg["inputs"] == inputs() and cfg["sector"] == sector and cfg["mode"] == mode)
        previous = Path(cfg["previous"]) if mode == "timing" else None
        if previous:
            d.require(validate("verify", previous)["status"] == "ok")
            d.require(cfg["prior_lock"] == d.digest(previous / "lock.json"))
        safe = success(mode, root, previous)
        d.require(d.load(root / "lock.json") == dict(files=artifacts(root), receipt=safe))
    d.require(d.encode(data) == d.encode(safe))
    return safe


def launch(mode, root, previous):
    d.isolate(root)
    try:
        reason = "snapshot"
        source = inputs()
        reason = "environment"
        runtime = d.environment()
        reason = "prerequisite"
        if previous:
            d.require(validate("verify", previous)["status"] == "ok")
        d.write(root / "config.json", dict(mode=mode, sector=sector, runtime=runtime,
                inputs=source, previous=str(previous) if previous else None,
                prior_lock=d.digest(previous / "lock.json") if previous else None))
        if mode == "verify":
            reason = "scripted"
            scripted(root)
            for reason, src in (("python", ref), ("native", app)):
                direct(root, reason, src)
            reason = "identity"
            identical(root / "python", root / "native")
            for name in ("python", "native"):
                d.require(d.load(root / (name + "-work") / "files.json")
                          == d.outputs(root / name, sector))
        else:
            reason = "warm"
            ready(root, previous / "python")
            d.require(validate("verify", previous)["status"] == "ok")
        reason = "evidence"
        d.require(source == inputs() and runtime == d.environment())
        receipt = success(mode, root, previous)
        d.write(root / "lock.json", dict(files=artifacts(root), receipt=receipt))
        d.write(root / "receipt.json", receipt)
        return 0
    except BaseException:
        traceback.print_exc()
        d.write(root / "receipt.json", dict(mode=mode, sector=sector, stage="fine",
                                           status="failed", reason=reason))
        return 1


def main(args):
    global sector, snap, ref, app, suite, extension, d
    read = args[0] == "read"
    mode, sector, base, *paths = args[int(read):]
    snap = Path(base)
    suite = snap / "suite1" / "native" / "validation"
    if snap.resolve(strict=True) != snap or sha(suite / "driver.py") != SUITE_SHA:
        return 2
    sys.path.insert(0, str(suite))
    import driver as d
    ref, app = snap / "ref-lf", snap / "build-1" / "candidate"
    extension, = (app / "native").glob("_ising_mc*.so")
    os.environ.pop("ISING_MC_BACKEND", None)
    d.require(sector in d.TRIALS)
    if not read and mode == "_worker":
        try:
            d.require(len(paths) == 1 and Path.cwd() == Path(paths[0]))
            warm_worker(Path(paths[0]))
            return 0
        except BaseException:
            traceback.print_exc()
            return 1
    d.require(mode in ("verify", "timing"))
    d.require(len(paths) == (2 if mode == "timing" and not read else 1))
    root = Path(paths[-1])
    if read:
        safe = validate(mode, root)
        sys.stdout.write(d.encode(safe))
        return int(safe["status"] != "ok")
    return launch(mode, root, Path(paths[0]) if mode == "timing" else None)


if __name__ == "__main__":
    try:
        status = main(sys.argv[1:])
    except BaseException:
        status = 2
    sys.exit(status)
