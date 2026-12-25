"""Recreate selected files for a DMRG snapshot in a fresh directory. Python 3.10+."""
import argparse
import csv
from pathlib import Path, PurePosixPath, PureWindowsPath

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def validate(name):
    parts = PurePosixPath(name).parts
    if (not parts or PurePosixPath(name).is_absolute() or PureWindowsPath(name).anchor
            or ".." in parts or "\\" in name or ":" in name or ".git" in parts
            or any(p.endswith((".", " ")) for p in parts)):
        raise ValueError(name)


def manifest():
    snaps = {}
    keys = {}
    for row in rows("snapshots.tsv"):
        key = row["snapshot"]
        base = row["baseline"]
        snaps[key] = dict(snaps[base]) if base != "-" else {}
        keys[key] = int(row["file_count"])
        if key == "main":
            for delta in rows("changes.tsv"):
                if delta["snapshot"] == key:
                    snaps[key][delta["restore_path"]] = delta["archive_path"]
    for delta in rows("changes.tsv"):
        if delta["snapshot"] == "main":
            continue
        tree = snaps[delta["snapshot"]]
        path, src = delta["restore_path"], delta["archive_path"]
        if src == "-":
            del tree[path]
        else:
            tree[path] = src
    checked = set()
    for key, tree in snaps.items():
        if len(tree) != keys[key] or len({p.casefold() for p in tree}) != len(tree):
            raise ValueError(key)
        for path, src in tree.items():
            validate(path)
            if src not in checked:
                validate(src)
                origin = ROOT / src
                if not origin.is_file() or not origin.resolve().is_relative_to(ROOT):
                    raise ValueError(src)
                checked.add(src)
    return snaps


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", nargs="?")
    parser.add_argument("dest", nargs="?", type=Path)
    args = parser.parse_args()
    snaps = manifest()
    if args.snapshot is None:
        for name, records in snaps.items():
            print(name, len(records))
    elif args.snapshot not in snaps or args.dest is None:
        parser.error("supply a known snapshot and a new output directory")
    else:
        args.dest.mkdir()
        for name, src in snaps[args.snapshot].items():
            dst = args.dest / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            with dst.open("xb") as f:
                f.write((ROOT / src).read_bytes())
            if dst.read_bytes() != (ROOT / src).read_bytes():
                raise OSError(name)
        print("Restored", len(snaps[args.snapshot]), "files")

