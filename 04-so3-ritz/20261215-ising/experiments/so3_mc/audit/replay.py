"""Result-blind, bitwise replay of the three MC experiments. Run with python -I -B."""
import hashlib
import io
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import traceback
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[3]
SRC = Path("experiments/so3_mc")
OLD = SRC / "round1"
RECEIPT = Path(__file__).resolve().with_name("replay_receipt.json")
BASE, MAIN, SAVED, REPEAT, WALK, END = HISTORY = (
    "2205b790923c5dba01f59dcdf6e4ba6c1463b952",
    "85c22d3dfedb9feac71929ca22d53ca0ed9eef5f",
    "bb60be3b1b1b1c0dea06a8cd7a7cb04f37a9a413",
    "bc7a453c2fa8d16eeed3c383e163966ca7adf7c4",
    "13318d9adf1d60fda5e4ae53ad192b5fc05491ea",
    "cd5e4b86f66c4237dd7ec211f984aff3bdf8811f",
)
COMMON = [SRC / x for x in ("sample.py", "analyse.py", "states.py", "fields.py",
                             "plan.json", "plan.md")]
COMMON += [Path("reference/dqcp_v2") / x for x in
           ("model.py", "propagator.py", "__init__.py", "native/__init__.py")]
JOBS = {"main": ("sample.py", "analyse.py"), "repetitions": ("repeat.py",),
        "importance": ("walk.py",)}

# -I -S excludes the checkout, user site, PYTHONPATH and .pth startup hooks.
# Guard Python opens against other worktree files, even another replay job.
LAUNCH = """
from pathlib import Path
import runpy, sys, sysconfig
here = Path.cwd().resolve()
repo = here.parents[2]
def guard(event, args):
    if event == "open" and isinstance(args[0], (str, bytes)):
        path = Path(__import__('os').fsdecode(args[0])).resolve()
        if path.is_relative_to(repo) and not path.is_relative_to(here):
            raise PermissionError("outside replay directory")
sys.addaudithook(guard)
sys.argv = sys.argv[1:]
sys.path += [sysconfig.get_path('purelib'), sysconfig.get_path('platlib')]
sys.path.insert(0, str(Path(sys.argv[0]).resolve().parent))
runpy.run_path(sys.argv[0], run_name="__main__")
"""


def sha(b):
    return hashlib.sha256(b).hexdigest()


def git(*args):
    return subprocess.check_output(["git", "--no-replace-objects", *args],
                                   cwd=ROOT, stderr=subprocess.DEVNULL)


def blob(commit, path):
    return git("cat-file", "blob", f"{commit}:{path.as_posix()}")


def check(ok):
    if not ok:
        raise ValueError("audit check failed")


def snapshot():
    for parent, child in zip(HISTORY, HISTORY[1:]):
        check(git("show", "-s", "--format=%P", child).decode().strip() == parent)
    versions = dict.fromkeys(COMMON, MAIN)
    versions.update({SRC / "repeat.py": REPEAT, SRC / "walk.py": WALK})
    files = {p: blob(v, p) for p, v in versions.items()}
    for p, data in files.items():
        check(blob(END, p) == data)
    return files


def run(folder, files):
    folder.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith(
           ("DQCP_", "PYTHON", "NUMBA_", "OPENBLAS_", "MKL_", "OMP_"))}
    env.update(TEMP=str(folder), TMP=str(folder), TMPDIR=str(folder),
               NUMBA_CACHE_DIR=str(folder / "cache"), NUMBA_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    scripts = JOBS[folder.name]
    paths = set(COMMON) | {SRC / s for s in scripts}
    for p in paths:
        (folder / p).parent.mkdir(parents=True, exist_ok=True)
        (folder / p).write_bytes(files[p])
    for script in scripts:
        with (folder / (script + ".log")).open("xb") as log:
            subprocess.run([sys.executable, "-I", "-B", "-S", "-c", LAUNCH,
                            str(SRC / script), "out"], cwd=folder, env=env, check=True,
                           stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT)
    check(all((folder / p).read_bytes() == files[p] for p in paths))


def compare(tmp, files, report):
    import numpy as np
    plan = json.loads(files[SRC / "plan.json"])
    v, f = plan["vmc"], plan["fields"]
    check(plan["n"] == [3, 4] and v["seed"] == 2026121371 and f["seed"] == 2026121372)
    check((v["groups"], f["groups"], v["depth"], len(f["theta"])) == (64, 128, 4, 8))
    groups, hashes = {}, {}
    expected = set()

    def read(job, name):
        rel = (OLD if job == "main" else OLD / job) / name
        expected.add(rel)
        disk = (ROOT / rel).read_bytes()
        new = (tmp / job / "out" / name).read_bytes()
        if name.endswith(".json"):
            disk = disk.replace(b"\r\n", b"\n")
            new = new.replace(b"\r\n", b"\n")
            saved = blob(SAVED if job == "main" else END, rel)
            check(disk == saved == blob(END, rel))
        hashes[rel.as_posix()] = sha(disk)
        return disk, new

    def arrays(job, entry, name, shape, diag=None):
        check(entry["file"] == name)
        old, fresh = read(job, name)
        check(sha(old) == entry["sha256"] == sha(fresh))
        shapes = {"data": shape}
        if diag is not None:
            shapes["diag"] = diag
        with np.load(io.BytesIO(old), allow_pickle=False) as a, \
             np.load(io.BytesIO(fresh), allow_pickle=False) as b:
            check(sorted(a.files) == sorted(shapes) == sorted(b.files))
            for key, size in shapes.items():
                x, y = a[key], b[key]
                check(x.dtype == y.dtype == np.float64 and x.shape == y.shape == size)
                check(np.isfinite(x).all() and x.tobytes() == y.tobytes())
        groups[name] = shape[0] if diag is not None else shape[0] * shape[1]

    def same(job, name):
        old, fresh = read(job, name)
        check(old == fresh)
        return json.loads(old)

    meta = same("main", "inputs.json")
    check(meta["plan"] == plan and meta["runs"] == [])
    check(meta["sources"] == {p.name: sha(files[p]) for p in COMMON if p.name != "__init__.py"})
    old, new = map(json.loads, read("main", "complete.json"))
    for record in (old, new):
        check(len(record["runs"]) == 6)
        check(dict(record, runs=[]) == meta)
        for entry in record["runs"]:
            seconds = entry.pop("seconds")
            check(math.isfinite(seconds) and seconds >= 0)
    check(old == new)
    configs = [("vmc", 0)] + [("fields", h) for h in f["steps"]]
    keys = [(m, n, h) for m, h in configs for n in plan["n"]]
    for entry, (method, n, dt) in zip(old["runs"], keys, strict=True):
        check((entry["method"], entry["n"], entry["dt"]) == (method, n, dt))
        check(entry["replay"] is True)
        name = f"{method}_n{n}_{round(dt * 10000)}.npz"
        if method == "vmc":
            check(entry["channels"] == ["vac", "J", "phi", "T"])
            arrays("main", entry, name, (64, 4, 5, 5), (64, 0))
        else:
            check(entry["channels"] == ["vac", "J", "phi"])
            arrays("main", entry, name, (128, 8, 3, 5), (128, 8, 3))
    same("main", "estimates.json")
    for job, method, runs, seed, count, rows in (
        ("repetitions", "repeat", 128, 2026121373, "repeats", "results"),
        ("importance", "walk", 16, 2026121374, "runs", "trials"),
    ):
        record = same(job, method + ".json")
        check(record["plan"] == plan and record["seed"] == seed and record[count] == runs)
        check(record["script"] == sha(files[SRC / (method + ".py")]))
        for n in plan["n"]:
            entry = record[str(n)]
            check(len(entry[rows]) == runs)
            arrays(job, entry, f"{method}_n{n}.npz", (runs, 64, 4, 5, 5))
    check({p.relative_to(ROOT) for p in (ROOT / OLD).rglob("*.npz")} ==
          {p for p in expected if p.suffix == ".npz"})
    for job in JOBS:
        folder = OLD if job == "main" else OLD / job
        check({folder / p.name for p in (tmp / job / "out").iterdir()} ==
              {p for p in expected if p.parent == folder})
    report.update(groups=groups, total_groups=sum(groups.values()), archive_sha256=hashes)


def publish(tmp, report):
    """Install once without overwriting or touching an existing receipt."""
    candidate = tmp / RECEIPT.name
    candidate.write_bytes((json.dumps(report, indent=2, sort_keys=True) + "\n").encode())
    try:
        os.link(candidate, RECEIPT)
    except FileExistsError:
        check(RECEIPT.is_file() and not RECEIPT.is_symlink())
        check(candidate.read_bytes() == RECEIPT.read_bytes())


def main():
    scratch = ROOT / "scratch"
    scratch.mkdir(exist_ok=True)
    check(scratch.resolve() == scratch)
    tmp = Path(tempfile.mkdtemp(dir=scratch, prefix="so3_blind_"))
    report = dict(status="FAIL", history=HISTORY, replay_sha256=sha(Path(__file__).read_bytes()))
    try:
        files = snapshot()
        report["source_sha256"] = {p.as_posix(): sha(b) for p, b in files.items()}
        with ThreadPoolExecutor(max_workers=len(JOBS)) as pool:
            list(pool.map(lambda job: run(tmp / job, files), JOBS))
        # No archived data or statistical reports are opened until all jobs exit.
        compare(tmp, files, report)
        report["status"] = "PASS"
        publish(tmp, report)
        check(tmp.resolve() == tmp and tmp.parent == scratch and tmp.name.startswith("so3_blind_"))
        shutil.rmtree(tmp)
        return True
    except BaseException:
        report["status"] = "FAIL"
        (tmp / "failure.json").write_text(json.dumps(report, indent=2) + "\n")
        with (tmp / "error.log").open("w", encoding="utf-8") as log:
            traceback.print_exc(file=log)
        return False


if __name__ == "__main__":
    try:
        passed = main()
    except BaseException:
        passed = False
    print("PASS" if passed else "FAIL")
    sys.exit(0 if passed else 1)
