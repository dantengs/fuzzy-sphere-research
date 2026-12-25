"""Build isolated pair or split-root sources without touching any solver installation."""
import argparse
import ast
from hashlib import sha256
from pathlib import Path, PurePosixPath
import re

HERE = Path(__file__).resolve().parent
V4 = HERE.parents[1]
ROOT = V4.parent
RESULTS = V4 / "results_cluster"
PAIR = RESULTS / "env_profile/package-01"
SPLIT = RESULTS / "split_roots"
BUNDLE = "e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac"
SHARED = {"environment.py", "env_share.py", "fastenv.py", "seed.py"}
ARCHIVAL = {"stage.sh", "trial.sbatch", "identity.py"}
FIRST_ONLY = {"exclusion.py", "sweep.py", "trial.py"}


def require(condition, message):
    if not condition:
        raise ValueError(str(message))


def checksum(data):
    return sha256(data).hexdigest()


def manifest(path):
    rows = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        key = PurePosixPath(name)
        require(re.fullmatch("[a-f0-9]{64}", digest) and name and not key.is_absolute()
                and "\\" not in name and ":" not in name and ".." not in key.parts
                and str(key) not in rows, f"invalid entry in {path}: {line}")
        rows[str(key)] = digest
    return rows


def checked(file, digest):
    data = file.read_bytes()
    require(checksum(data) == digest, f"checksum mismatch: {file}")
    if file.name.endswith((".py", ".py.txt")):
        tree = ast.parse(data, filename=str(file))
        for node in ast.walk(tree):
            if isinstance(node, (ast.ImportFrom, ast.Import)):
                names = [alias.name for alias in node.names] + [getattr(node, "module", "")]
                require(not {"ed", "fsdmrg.ed"}.intersection(names), f"unexpected import: {file}")
        compile(tree, str(file), "exec")
    return data


def pair_package():
    """The original extension contains no package root or channels provider."""
    spec = PAIR / "bundle.sha256"
    package = {"bundle.sha256": checked(spec, BUNDLE)}
    for name, digest in manifest(spec).items():
        base = PAIR if name == "source.commit" else HERE / "pair"
        package[name] = checked(base / name, digest)
    return package


def split_source(stage, name):
    file = PurePosixPath(name)
    first = ((stage == "s1" and file.name in FIRST_ONLY)
             or (stage in ("s1", "s2") and file.name == "trial.sbatch"))
    if file.name in ARCHIVAL or first:
        return HERE / "history" / ("s1" if first else "s3") / (file.name + ".txt")
    if file.name in SHARED:
        return HERE / "pair/overlay" / file.name
    if file.name == "views.py":
        return HERE / "pair/env_reuse/views.py"
    if name.startswith("v0.4.0/"):
        overlay = HERE / "split" / file.relative_to("v0.4.0")
        if overlay.is_file():
            return overlay
    return ROOT / name


def split_package(stage, native=None):
    """Verify every input. Keep old site launchers and the job-specific overlap reader inert."""
    folder = SPLIT / stage
    package = {name: (folder / name).read_bytes() for name in ("commit", "pin.commit")}
    spec = manifest(folder / "inputs.sha256")
    cache = ROOT / "qa/n6/cache.sha256"
    pinned = manifest(cache)
    require(pinned.items() <= spec.items(), "incompatible native build or source")
    if native is not None:
        require((native / "cache.sha256").read_bytes() == cache.read_bytes(), "cache inventory differs")
        for name, digest in pinned.items():
            checked(native / name, digest)
    for name, digest in spec.items():
        if name.endswith(".so"):
            require(name in pinned, "unexpected native dependency")
            if native is not None:
                package[name] = checked(native / name, digest)
            continue
        data = checked(split_source(stage, name), digest)
        if PurePosixPath(name).name not in ARCHIVAL:
            package[name] = data
    package["inputs.sha256"] = "".join(
        f"{checksum(data)}  {name}\n" for name, data in sorted(package.items())
    ).encode()
    if native is None:
        package["missing-native.sha256"] = "".join(
            f"{digest}  {name}\n" for name, digest in pinned.items() if name.endswith(".so")
        ).encode()
    return package


def export(package, tag):
    require(re.fullmatch("[A-Za-z0-9_-]{1,60}", tag), "use a short, new local directory name")
    parent = HERE / ".local"
    require(parent.resolve() == parent, "unexpected local directory")
    dest = parent / tag
    dest.mkdir(mode=0o700, parents=True, exist_ok=False)
    for name, data in package.items():
        output = dest / name
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("xb") as stream:
            stream.write(data)
        require(output.read_bytes() == data, f"copy mismatch: {output}")
    return dest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=("pair", "s1", "s2"))
    parser.add_argument("tag", help="new directory under this experiment's .local/")
    parser.add_argument("--native", type=Path, help="root of the verified N6 cache (s1, s2 only)")
    args = parser.parse_args()
    if args.kind == "pair" and args.native is not None:
        parser.error("pair uses the caller's original native providers")
    files = pair_package() if args.kind == "pair" else split_package(args.kind, args.native)
    print(export(files, args.tag))
    if "missing-native.sha256" in files:
        print("Source only. Native libraries are omitted and cannot be loaded from this export.")
