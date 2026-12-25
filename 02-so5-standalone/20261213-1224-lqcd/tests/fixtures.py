"""Verify immutable test inputs against the repository's tests/fixtures.sha256.

python -B -m tests.fixtures FOLDER [--stage NEW_PRIVATE_DIR]
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re


MANIFEST = Path(__file__).resolve().with_name("fixtures.sha256")
REQUIRED = {f"{case}-{backend}": (f"{case}-{backend}.npz", f"{case}-{backend}.json")
            for case in ("tiny", "n8_probe") for backend in ("cpp", "python")}
OPTIONAL = {"spot": ("spot.npz", "spot_meta.json"), "bridge": ("bridge.bin", "bridge.json")}


def pins():
    """Never take expected hashes or filenames from a supplied data directory."""
    expected = {name for pair in (*REQUIRED.values(), *OPTIONAL.values()) for name in pair}
    hashes = {}
    for line in MANIFEST.read_text(encoding="ascii").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  fixtures/([a-z0-9_.-]+)", line)
        if not match or match[2] not in expected or match[2] in hashes:
            raise ValueError(f"invalid fixture manifest entry {line!r}")
        hashes[match[2]] = match[1]
    if expected != set(hashes):
        raise ValueError(f"incomplete repository manifest: {sorted(expected-set(hashes))}")
    return hashes


def _present(path):
    # A broken symlink or an unreadable member must never disable an optional test.
    try:
        path.lstat()
    except FileNotFoundError:
        return False
    return True


def checked_bytes(path, expected):
    if not path.is_file():
        raise ValueError(f"missing fixture file {path}")
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return raw


def verified(folder, *, spot_only=False):
    """Return the very bytes hashed here. No caller needs to reopen any input."""
    folder = Path(folder)
    hashes = pins()
    if spot_only:
        groups = {"spot": OPTIONAL["spot"]}
    else:
        groups = dict(REQUIRED)
        for key, pair in OPTIONAL.items():
            if any(_present(folder/name) for name in pair):
                groups[key] = pair
    data = {}
    for key, (payload, metadata) in groups.items():
        for name in (payload, metadata):
            data[name] = checked_bytes(folder/name, hashes[name])
        field = "file" if key in REQUIRED else "sha256"
        meta = json.loads(data[metadata])
        if not isinstance(meta, dict) or meta.get(field) != hashes[payload]:
            raise ValueError(f"inconsistent fixture pair {metadata} and {payload}")
    return data


def verify(folder, stage=None):
    """Verify the full suite before publishing any private copy."""
    data = verified(folder)
    if stage is not None:
        stage = Path(stage)
        if stage.resolve().is_relative_to(Path(folder).resolve()):
            raise ValueError("the staging directory must be outside the fixture source")
        stage.mkdir(mode=0o700, parents=True, exist_ok=False)
        if os.name=="posix" and stage.stat().st_mode & 0o077:
            raise PermissionError("fixture staging needs a private POSIX directory")
        for name, raw in data.items():
            with (stage/name).open("xb") as f:
                f.write(raw)
    return {name: sha256(raw).hexdigest() for name, raw in data.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--stage", type=Path, help="new directory for the verified snapshot")
    print(json.dumps(verify(**vars(parser.parse_args())), sort_keys=True))
