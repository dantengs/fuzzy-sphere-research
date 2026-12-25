"""Write one complete result document without echoing any measurements."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

from . import __version__
from .solver import solve


def document(sizes, *, scalar_only=False):
    sizes = tuple(sizes)
    if not sizes or any(type(n) is not int or n < 2 for n in sizes):
        raise ValueError("expected integer orbital counts N >= 2")
    if len(set(sizes)) != len(sizes):
        raise ValueError("duplicate orbital count")
    if type(scalar_only) is not bool:
        raise TypeError("expected boolean scalar_only")
    return {
        "schema": "so3-ritz/1",
        "version": __version__,
        "model": {"g": 1, "V0": 1, "filling": "half", "orbitals": list(sizes)},
        "scalar_only": scalar_only,
        "rank_cut": "1/1000000000",
        "points": [solve(n, scalar_only=scalar_only) for n in sizes],
    }


def encode(data):
    return (json.dumps(data, allow_nan=False, sort_keys=True, indent=2) + "\n").encode("ascii")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("--n", type=int, nargs="+", required=True, help="orbital counts (N >= 2)")
    parser.add_argument("--scalar-only", action="store_true", help="only scalar vacuum and S separation")
    parser.add_argument("--out", type=Path, required=True, help="new JSON file in an existing directory")
    opts = parser.parse_args(argv)
    if any(n < 2 for n in opts.n) or len(set(opts.n)) != len(opts.n):
        parser.error("use distinct integers N >= 2")
    if not opts.out.parent.is_dir() or os.path.lexists(opts.out):
        parser.error("--out must be a new file in an existing directory")
    try:
        raw = encode(document(opts.n, scalar_only=opts.scalar_only))
        # A same-filesystem hard link publishes the entire file at once. An
        # existing destination is never replaced, even by a racing writer.
        with tempfile.TemporaryDirectory(dir=opts.out.parent) as tmp:
            pending = Path(tmp) / "pending"
            pending.write_bytes(raw)
            os.link(pending, opts.out)
    except Exception as exc:
        print("No confirmed output (" + type(exc).__name__ + ")", file=sys.stderr)
        return 1
    print("WROTE", len(opts.n), "SHA256", hashlib.sha256(raw).hexdigest())
    return 0
