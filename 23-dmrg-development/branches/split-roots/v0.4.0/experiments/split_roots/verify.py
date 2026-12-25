"""Offline audit. No numerical imports, job submission, Git history or state files."""
import csv
from pathlib import Path
import subprocess
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from package import (HERE, RESULTS, SPLIT, V4, checked, checksum, manifest, pair_package,
                     require, split_package)


def receipts():
    groups = manifest(HERE / "receipts.sha256")
    require(len(groups) == 20, "expected 18 main and two supplementary receipt manifests")
    covered = set()
    for name, digest in groups.items():
        spec = RESULTS / name
        checked(spec, digest)
        covered.add(spec)
        for item, value in manifest(spec).items():
            file = spec.parent / item
            require(file not in covered and not file.is_symlink(), file)
            checked(file, value)
            covered.add(file)
    actual = {f for name in groups if name.endswith("/receipts.sha256")
              for f in (RESULTS / name).parent.rglob("*") if f.is_file()}
    require(actual == covered, f"unexpected or missing receipt: {actual ^ covered}")
    print(f"Checked {len(covered)-len(groups)} records across {len(groups)} manifests")


def sources():
    pair_package()
    for stage in ("s1", "s2", "s3"):
        split_package(stage)
    print("Verified pair bundle and s1/s2/s3 sources. Native digests only, no libraries loaded.")

    # Inert source witnesses, including deltas from discarded or interrupted trials.
    directories = [HERE / name for name in ("audit", "pair", "split", "history")]
    files = {checksum(f.read_bytes()) for d in directories for f in d.rglob("*")
             if f.is_file() and f.suffix in (".py", ".txt")}
    files.update(checksum(p.read_bytes()) for p in (V4 / "spin_dmrg").glob("*.py"))
    with tarfile.open(HERE / "history/variants.tar.gz", "r:gz") as archive:
        variants = set()
        for item in archive:
            require(item.isfile() and item.name.endswith(".txt"), item.name)
            variants.add(checksum(archive.extractfile(item).read()))
        require(len(variants) == 30, "missing historical variant")
    files.update(variants)
    prefixes = tuple("v0.4.0/" + part + "/" for part in
                     ("spin_dmrg", "tools/env_reuse", "tools/env_profile", "tools/split_roots"))
    stages, needed = set(), []
    with (HERE / "history/stages.tsv").open(encoding="ascii") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            folder = RESULTS / row["stage"]
            require(folder not in stages and (folder / "commit").read_text().strip()
                    == row["original_commit"], folder)
            stages.add(folder)
            ranks = [h for k, h in manifest(folder / "inputs.sha256").items() if k.startswith(prefixes)]
            require(len(ranks) == int(row["matching_source_files"]) and set(ranks) <= files, folder)
            needed.extend(ranks)
    require(len(stages) == 17 and len(needed) == 399 and variants <= set(needed), "source coverage")
    print(f"Matched {len(needed)} experimental source entries in {len(stages)} historical inputs")


def render(script, *args):
    data = subprocess.check_output([sys.executable, "-I", "-S", "-B", HERE / "audit" / script, *args])
    return data.replace(b"\r\n", b"\n")


def compare(file, data):
    require(file.read_bytes() == data, f"CSV differs from archived bytes: {file}")
    print(f"{file.name}: {len(data.splitlines())-1} rows")


def tables():
    for name, extra in (("summary", []), ("resources", ["--resources"])):
        compare(SPLIT / f"{name}.csv", render("split_roots/audit.py", SPLIT, *extra))
    folder = RESULTS / "env_reuse"
    for name, ref, runs in (("timings", "batch", (5, 6)), ("sweeps", "batch", (5, 6)),
                            ("cold_controls", "linked", (7,)), ("local_controls", "linked", (8, 9)),
                            ("local_sweeps", "linked", (8, 9))):
        options = ["--sweeps"] if name.endswith("sweeps") else []
        data = render("env_reuse/table.py", "--reference", ref, *options,
                      *(folder / f"a{n}" for n in runs))
        compare(folder / f"{name}.csv", data)
    profile = render("env_profile/audit.py", *(RESULTS / f"env_profile/a{n}" for n in range(1, 6)))
    # This table had no historical CSV. Pin the first offline replay separately.
    require(checksum(profile) == "71b85d8fe0a68d09eab03feb33fd5a964e83e38aeb40a740b21cf5097881140e",
            "profile differs from standalone replay")
    print(f"env_profile: {len(profile.splitlines())-1} regenerated rows")


if __name__ == "__main__":
    receipts()
    sources()
    tables()
