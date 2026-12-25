"""One independently authorized pilot gate. Only read may emit a public receipt."""
import hashlib
import os
import re
import subprocess
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
APP = HERE.parents[2]
SNAP = APP.parents[1]
BASE = SNAP / "ref-lf"
TESTS = SNAP / "tests"
V1 = SNAP / "build-1" / "candidate"
SUITE = SNAP / "suite1" / "native" / "validation"
BINARY = HERE.parent / "ising-standalone"
PREVIOUS = {"precheck": None, "replay": "precheck", "timing": "replay"}
P, V, S = "python", "v1", "standalone"
ROUNDS = ((P, V, S), (S, V, P), (V, S, P), (P, S, V))
FAILURES = {
    "snapshot", "environment", "prerequisite", "linkage", "signed_checks",
    "prepare", "pack_header", "pack_state", "pack_model", "pack_checksum",
    "parser", "probe", "word", "uniform", "poisson", "label", "format",
    "sum", "partial", "python", "v1", "standalone", "identity",
    "reconstruction", "evidence",
}
HARNESS = {
    "driver.py": "df4276a8f4b0cba7e71d3dcd0cf4ea8e406160d459ed3be9705dd70a16913d81",
    "worker.py": "05f1ba4445e21ce0f1862c8e9ded05364c46df8deeebfc44f98f63f5b1ac7dc2",
    "audit.py": "f3d2df91cd8300a3f2c2763194a4955efcbbd5912586712f581dc9f6c4fe2765",
}
MODULES = {
    "series.py": "dd731bb0ea3fca6f490811b7c28d9df283a59ac00641979d87b2c3e8475d54da",
    "boundary.py": "f687e838068f8a13d17d4e095aeb25e9de8ee9cadfb29d6ee805879135c88e42",
    "vector.py": "81d1c9c3a4eb6e938cfa126d1463b3498542540781e368b0a9500eb26266ce4b",
    "native/kernel.hpp": "2878af29c8079074af3fbb16a7fa05da3e1c2bbd66fa83c86b7fd050ae8893e1",
    "native/__init__.py": "881a2d244e436950b46996c55938166f42bbbd2ea453303674e5e51e240c2254",
}
FIXTURES = {
    "test_series.py": "47769dac828576d378edc3296619feb5781889fd68c4c21d3b1d1612cb7629f0",
    "test_boundary.py": "dbb9e8b77b848ac4c0ff3e8e0fd95771b623b57907bf489bf6df6979d0f32565",
    "test_vector.py": "958159dfcdfc3d8306f7c110706098fb2c33aa897173337585668bfe0928c6e6",
}


def pins(root, known):
    for name, sha in known.items():
        path = root / name
        if path.resolve(strict=True) != path or hashlib.sha256(
                path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != sha:
            raise ValueError("source mismatch")


pins(SUITE, HARNESS)
sys.path[:0] = [str(SUITE), str(HERE)]
from driver import (TRIALS, digest, encode, environment, isolate, load, outputs,
                    reference, require, write)


def inventory(root, exclude=()):
    files = {}
    for path in root.rglob("*"):
        require(not path.is_symlink())
        name = str(path.relative_to(root))
        if not path.is_dir() and name not in exclude:
            files[name] = digest(path)
    return files


def snapshot():
    reference(BASE)
    pins(SUITE, HARNESS)
    pins(TESTS, FIXTURES)
    require({p.name for p in TESTS.iterdir()} == set(FIXTURES))
    pins(APP, MODULES)
    pins(V1, MODULES)
    ext, = (V1 / "native").glob("_ising_mc*.so")
    require(digest(ext) == "af486bdacf9b5621924fa9e42719bf2356453cfd0d153299654c703a81a87899")
    require(not list(APP.rglob("*.so")))
    for tool in (BINARY, HERE / "probe", HERE.parent / "check-pack"):
        require(tool.is_file() and os.access(tool, os.X_OK))
    return dict(app=str(APP), candidate=inventory(APP), original=inventory(BASE),
                extension=inventory(V1), tests=inventory(TESTS),
                suite={name: digest(SUITE / name) for name in HARNESS})


class Reject(Exception):
    pass


def execute(root, argv, category, *, data=None, capture=False):
    root.mkdir(mode=0o700)
    env = dict(os.environ, PWD=str(root), TMPDIR=str(root))
    env.pop("ISING_MC_BACKEND", None)
    if Path(argv[0]).name == BINARY.name:
        env["PATH"] = "/nonexistent"
    argv = list(map(str, argv))
    write(root / "argv.json", argv)
    if data is not None:
        with (root / "stdin").open("xb") as f:
            f.write(data.encode())
    stdin = root / "stdin" if data is not None else Path(os.devnull)
    with stdin.open("rb") as src, (root / "stdout").open("xb") as out, \
            (root / "stderr").open("xb") as err:
        start = time.perf_counter_ns()
        result = subprocess.run(argv, cwd=root, env=env, stdin=src, stdout=out, stderr=err)
        elapsed = time.perf_counter_ns() - start
    write(root / "exit.json", dict(code=result.returncode, ns=elapsed))
    raw = (root / "stdout").read_bytes()
    if result.returncode or (root / "stderr").stat().st_size or (raw and not capture):
        raise Reject(category)
    return raw


def linkage(root):
    elf = execute(root / "elf", ["readelf", "-d", BINARY], "linkage", capture=True)
    needed = set(re.findall(rb"NEEDED.*?\[([^\]]+)\]", elf))
    allowed = {b"libgcc_s.so.1", b"libstdc++.so.6", b"libm.so.6", b"libc.so.6",
               b"libcrypto.so.3", b"ld-linux-x86-64.so.2", b"libpthread.so.0", b"libdl.so.2"}
    require({b"libc.so.6", b"libcrypto.so.3"} <= needed <= allowed)
    deps = execute(root / "ldd", ["ldd", BINARY], "linkage", capture=True)
    require(deps and b"not found" not in deps and b"libpython" not in deps.lower())
    symbols = execute(root / "symbols", ["nm", "-D", "-u", BINARY], "linkage", capture=True)
    require(symbols and not re.search(
        rb"\s(?:_?Py[A-Za-z_]|exec[lv]|popen|system@|fork|vfork|posix_spawn|dlopen|dlsym)", symbols))


def precheck(root, sector):
    from conformance import mismatch, pack_lines, synthetic
    sys.path.insert(0, str(HERE.parent / "review"))
    from check_cli import check

    try:
        linkage(root)
    except Exception as exc:
        raise Reject("linkage") from exc
    # The Python-only signed precheck uses mocked draws, independent of the pack.
    execute(root / "signed", [sys.executable, "-I", "-B", "-W", "error",
            SUITE / "worker.py", "precheck", P, sector, BASE, TESTS, TESTS], "signed_checks")
    models = load(root / "signed" / "models.json")
    target = root / "target"
    target.mkdir(mode=0o700)
    binary = target / BINARY.name
    with binary.open("xb") as out:
        out.write(BINARY.read_bytes())
    binary.chmod(0o500)
    require(digest(binary) == digest(BINARY) and os.access(binary, os.X_OK))
    pack = target / "input.pack"
    execute(root / "prepare", [sys.executable, "-B", "-E", "-s",
            HERE.parent / "prepare.py", sector, "pilot", pack], "prepare")
    start = time.perf_counter_ns()
    reason = mismatch(pack.read_bytes(), pack_lines(sector, models))
    elapsed = time.perf_counter_ns() - start
    if reason:
        raise Reject(reason)
    write(root / "verify.json", dict(ns=elapsed))
    pack.chmod(0o400)
    target.chmod(0o500)
    fixture = root / "parser"
    fixture.mkdir(mode=0o700)
    try:
        check(BINARY, sector, pack, fixture)
    except Exception as exc:
        raise Reject("parser") from exc
    data, expected = synthetic()
    actual = execute(root / "probe", [HERE / "probe"], "probe", data=data, capture=True)
    reason = mismatch(actual, expected)
    if reason:
        raise Reject(reason)


def compare(root, mode, sector, check, prior):
    binary, pack = check / "target" / BINARY.name, check / "target" / "input.pack"
    require(digest(binary) == digest(BINARY) and os.access(binary, os.X_OK))
    reference_output = prior / "0-python" / "output" if mode == "timing" else None
    trials = []
    for i, order in enumerate(ROUNDS if mode == "timing" else [(P, S)]):
        for backend in order:
            trial = root / f"{i}-{backend}"
            trials.append(trial)
            dest = trial / "output"
            if backend == S:
                argv = [binary, sector, "pilot", pack, dest]
            else:
                src = BASE if backend == P else V1
                argv = [sys.executable, "-B", "-E", "-s", src / (sector + ".py"),
                        "pilot", dest]
            execute(trial, argv, backend)
            locked = outputs(dest, sector)
            write(trial / "outputs.lock", locked)
            if reference_output is None:
                reference_output = dest
            elif not all((dest / name).read_bytes() == (reference_output / name).read_bytes()
                         for name in locked):
                raise Reject("identity")
    expected = outputs(reference_output, sector)
    for trial in trials:
        require(load(trial / "outputs.lock") == outputs(trial / "output", sector) == expected)
    if mode == "replay":
        from audit import audit
        try:
            audit(reference_output, sector, load(check / "signed" / "models.json"))
        except Exception as exc:
            raise Reject("reconstruction") from exc


def public(job, root, check):
    result = dict(job, status="ok")
    if job["mode"] == "timing":
        def duration(folder):
            data = load(folder / "exit.json")
            ns = data["ns"]
            require(data["code"] == 0 and type(ns) is int and 0 < ns < 2**63)
            return ns
        values = {backend: [duration(root / f"{i}-{backend}") for i in range(len(ROUNDS))]
                  for backend in (P, V, S)}
        values["prepare"] = duration(check / "prepare")
        verify = load(check / "verify.json")["ns"]
        require(type(verify) is int and 0 < verify < 2**63)
        values["verify_pack"] = verify
        result["timings_ns"] = values
    return result


def prior_gate(job, prior, inputs):
    expected = PREVIOUS[job["mode"]]
    if expected is None:
        require(prior is None)
        return None, None
    status, check = validate(dict(job, mode=expected), prior, inputs)
    require(status["status"] == "ok")
    return check, digest(prior / "lock.json")


def evidence(root):
    require(not (root / "private.log").stat().st_size)
    return inventory(root, ("lock.json", "receipt.json"))


def validate(job, root, inputs):
    require(root.is_absolute() and root.resolve(strict=True) == root)
    data = load(root / "receipt.json")
    if data["status"] == "failed":
        require(data["reason"] in FAILURES)
        safe = dict(job, status="failed", reason=data["reason"])
        require(data == safe)
        return safe, None
    config = load(root / "config.json")
    require(config["job"] == job and config["inputs"] == inputs)
    prior = Path(config["prior"]) if config["prior"] else None
    check, previous_digest = prior_gate(job, prior, inputs)
    require(config["previous_digest"] == previous_digest)
    check = check or root
    safe = public(job, root, check)
    require(load(root / "lock.json") == dict(files=evidence(root), receipt=safe))
    require(encode(data) == encode(safe))
    return safe, check


def launch(job, root, prior):
    isolate(root)
    try:
        reason = "snapshot"
        inputs = snapshot()
        reason = "environment"
        runtime = environment()
        require(not os.environ.get("LD_PRELOAD"))
        reason = "prerequisite"
        check, previous_digest = prior_gate(job, prior, inputs)
        write(root / "config.json", dict(job=job, inputs=inputs, runtime=runtime,
              prior=str(prior) if prior else None, previous_digest=previous_digest))
        reason = "evidence"
        if job["mode"] == "precheck":
            precheck(root, job["sector"])
        else:
            compare(root, job["mode"], job["sector"], check, prior)
            require(prior_gate(job, prior, inputs) == (check, previous_digest))
        require(snapshot() == inputs and environment() == runtime)
        safe = public(job, root, check)
        write(root / "lock.json", dict(files=evidence(root), receipt=safe))
        write(root / "receipt.json", safe)
        return 0
    except BaseException as exc:
        traceback.print_exc()
        if isinstance(exc, Reject) and exc.args[0] in FAILURES:
            reason = exc.args[0]
        write(root / "receipt.json", dict(job, status="failed", reason=reason))
        return 1


def main(args):
    read = args[0] == "read"
    mode, sector, stage, base, *paths = args[int(read):]
    require(mode in PREVIOUS and sector in TRIALS and stage == "pilot" and Path(base) == SNAP)
    job = dict(mode=mode, sector=sector, stage=stage)
    if read:
        require(len(paths) == 1)
        root = Path(paths[0])
        inputs = None if load(root / "receipt.json")["status"] == "failed" else snapshot()
        safe, _ = validate(job, root, inputs)
        sys.stdout.write(encode(safe))
        return int(safe["status"] != "ok")
    require(len(paths) == (2 if PREVIOUS[mode] else 1))
    return launch(job, Path(paths[-1]), Path(paths[0]) if len(paths) == 2 else None)


if __name__ == "__main__":
    try:
        status = main(sys.argv[1:])
    except BaseException:
        status = 2
    sys.exit(status)
