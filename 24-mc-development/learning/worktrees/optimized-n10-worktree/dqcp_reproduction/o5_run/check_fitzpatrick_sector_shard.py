#!/usr/bin/env python3
"""Fail-closed validation for one completed N10 Fitzpatrick eigencache shard.

The completion marker is tied to the full cache bytes and the identity digest.
The embedded identity is also checked against the immutable snapshot and exact
sector/state-count contract.  This is an operational integrity gate only; it
never grants physical acceptance.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import struct
import sys
import tempfile


MAGIC = b"O5FITZEC1\n"
HEADER_LIMIT = 1024 * 1024
SECTORS = {
    "00p": ({"q1": 0, "q2": 0, "parity": 0, "ry": 1, "z1": 0, "z2": 0, "x": 0}, 48),
    "00m": ({"q1": 0, "q2": 0, "parity": 0, "ry": -1, "z1": 0, "z2": 0, "x": 0}, 96),
    "10p": ({"q1": 1, "q2": 0, "parity": 1, "ry": 1, "z1": 0, "z2": 0, "x": 0}, 48),
    "10m": ({"q1": 1, "q2": 0, "parity": 1, "ry": -1, "z1": 0, "z2": 0, "x": 0}, 48),
    "20p": ({"q1": 2, "q2": 0, "parity": 0, "ry": 1, "z1": 0, "z2": 0, "x": 0}, 48),
    "20m": ({"q1": 2, "q2": 0, "parity": 0, "ry": -1, "z1": 0, "z2": 0, "x": 0}, 48),
    "11m": ({"q1": 1, "q2": 1, "parity": 0, "ry": -1, "z1": 0, "z2": 0, "x": 0}, 24),
}
SOURCE_NAMES = (
    "o5_vector_scan.jl", "o5_fitzpatrick_hotstart.jl",
    "o5_fitzpatrick_eigencache.jl", "o5_fitzpatrick_generator.jl",
)
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def float_bits(value):
    return f"{struct.unpack('=Q', struct.pack('=d', value))[0]:016x}"


def parse_value(text):
    text = text.strip()
    if text.startswith('"'):
        return json.loads(text)
    if text in ("true", "false"):
        return text == "true"
    if re.fullmatch(r"[-+]?\d+", text):
        return int(text)
    try:
        return float(text)
    except ValueError as exc:
        raise ValueError(f"unsupported cache-header value: {text}") from exc


def read_identity(path):
    with path.open("rb") as stream:
        if stream.read(len(MAGIC)) != MAGIC:
            raise ValueError("invalid cache magic")
        raw_length = stream.read(8)
        if len(raw_length) != 8:
            raise ValueError("truncated cache header length")
        length = struct.unpack("<Q", raw_length)[0]
        if not 0 < length <= HEADER_LIMIT or length > path.stat().st_size:
            raise ValueError("invalid cache header length")
        try:
            header = stream.read(length).decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("cache header is not UTF-8") from exc
    tables = {}
    table = ""
    for raw in header.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[") and line.endswith("]"):
            table = line[1:-1]
            tables.setdefault(table, {})
            continue
        if "=" in line:
            key, value = line.split("=", 1)
            key = key.strip()
            if key.startswith('"'):
                key = json.loads(key)
            tables.setdefault(table, {})[key] = parse_value(value)
    if "identity" not in tables:
        raise ValueError("missing embedded cache identity")
    return tables


def read_single_receipt(path):
    marker = path.with_name(path.name + ".complete.sha256")
    if path.is_symlink() or marker.is_symlink() or not path.is_file() or not marker.is_file():
        raise ValueError("missing or linked sector receipt/completion marker")
    marker_text = marker.read_text(encoding="ascii").strip()
    if not HEX64.fullmatch(marker_text) or marker_text != digest(path):
        raise ValueError("sector receipt hash mismatch")
    with path.open("r", encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1:
        raise ValueError("sector receipt must contain exactly one row")
    return rows[0]


def require_equal(mapping, expected, label):
    for key, value in expected.items():
        if mapping.get(key) != value:
            raise ValueError(f"{label} mismatch: {key}")


def cache_sector_tag(sector):
    names = ("q1", "q2", "p", "ry", "z1", "z2", "x")
    keys = ("q1", "q2", "parity", "ry", "z1", "z2", "x")
    signed = lambda value: f"m{abs(value)}" if value < 0 else f"p{value}"
    return "_".join(name + signed(sector[key]) for name, key in zip(names, keys))


def check(root, tag, snapshot, receipt_relative="sector/sector_receipts.csv",
          log_relative="sector.log", require_cold=True, states=None,
          julia_version="1.10.12"):
    if tag not in SECTORS:
        raise ValueError(f"unsupported N10 sector: {tag}")
    root, snapshot = Path(root), Path(snapshot)
    receipt = read_single_receipt(root / receipt_relative)
    expected_sector, default_states = SECTORS[tag]
    states = default_states if states is None else states
    try:
        nm = int(receipt["nm"])
        receipt_states = int(receipt["states"])
        dimension = int(receipt["dimension"])
        residual = float(receipt["max_h_residual"])
        eig_seconds = float(receipt["eigensolve_seconds"])
    except (KeyError, ValueError) as exc:
        raise ValueError("malformed sector receipt") from exc
    if nm != 10 or receipt.get("sector") != tag or receipt_states != states or dimension <= states + 1:
        raise ValueError("wrong N10 sector receipt identity/count")
    if not math.isfinite(residual) or residual < 0 or residual > 1e-6:
        raise ValueError("sector Hamiltonian residual rejected")
    cache_hit = receipt.get("cache_hit", "").lower()
    if cache_hit not in ("true", "false") or (require_cold and cache_hit != "false"):
        raise ValueError("sector receipt is not a cold unique-writer solve")
    if require_cold and (not math.isfinite(eig_seconds) or eig_seconds <= 0):
        raise ValueError("cold sector receipt lacks positive eigensolve time")

    log = root / log_relative
    if log.is_symlink() or not log.is_file():
        raise ValueError("missing or linked resource log")
    log_text = log.read_text(encoding="utf-8", errors="replace")
    rss_match = re.findall(r"Maximum resident set size \(kbytes\):\s*(\d+)", log_text)
    exit_match = re.findall(r"Exit status:\s*(\d+)", log_text)
    if not rss_match or int(rss_match[-1]) <= 0 or not exit_match or int(exit_match[-1]) != 0:
        raise ValueError("resource monitor evidence is missing or unsuccessful")

    cache = root / "cache"
    data_files = list(cache.glob("*.fitzec")) if cache.is_dir() and not cache.is_symlink() else []
    marker_files = list(cache.glob("*.fitzec.complete.sha256")) if cache.is_dir() else []
    if len(data_files) != 1 or len(marker_files) != 1:
        raise ValueError("shard cache must contain exactly one data/marker pair")
    data = data_files[0]
    marker = Path(str(data) + ".complete.sha256")
    if data.is_symlink() or marker.is_symlink() or not marker.is_file() or marker not in marker_files:
        raise ValueError("invalid cache data/marker type or pairing")
    descriptor = cache_sector_tag(expected_sector)
    name_match = re.fullmatch(rf"nm10_{descriptor}_([0-9a-f]{{64}})\.fitzec", data.name)
    if not name_match:
        raise ValueError("cache filename identity mismatch")
    parts = marker.read_text(encoding="ascii").strip().split()
    if len(parts) != 3 or not HEX64.fullmatch(parts[0]) or not parts[1].isdigit() or not HEX64.fullmatch(parts[2]):
        raise ValueError("malformed cache completion marker")
    if int(parts[1]) <= 0 or int(parts[1]) != data.stat().st_size:
        raise ValueError("cache byte count mismatch")
    if parts[2] != name_match.group(1):
        raise ValueError("cache marker/filename identity mismatch")
    file_digest = digest(data)
    if file_digest != parts[0]:
        raise ValueError("cache data SHA256 mismatch")

    tables = read_identity(data)
    identity = tables["identity"]
    require_equal(identity, {
        "schema": 1, "kind": "complete-o5-fitzpatrick-eigensystem",
        "model": "o5-vector-highest-weight-v1", "nm": 10, "nf": 6,
        "no": 60, "ne": 10, "sector_mode": "highest", "lz2": 0,
        "requested_nstates": states, "state_count": states,
        "requested_ncv": 0, "effective_ncv": 2 * states,
        "u1_bits": float_bits(.197), "h1_bits": float_bits(-.0985),
        "eig_tol_bits": float_bits(1e-8), "julia_version": julia_version,
        "fuzzified_version": "1.3.0", "kernel": "Linux",
    }, "embedded identity")
    if identity.get("basis_dimension") != dimension:
        raise ValueError("receipt/cache basis dimension mismatch")
    require_equal(tables.get("identity.sector", {}), expected_sector, "sector identity")
    project = snapshot / "dqcp_reproduction"
    expected_sources = {name: digest(project / "o5_run" / name) for name in SOURCE_NAMES}
    require_equal(tables.get("identity.sources", {}), expected_sources, "source identity")
    require_equal(identity, {
        "project_sha256": digest(project / "Project.toml"),
        "manifest_sha256": digest(project / "Manifest.toml"),
    }, "project identity")
    return {
        "sector_gate_passed": True, "nm": 10, "sector": tag,
        "states": states, "dimension": dimension,
        "max_h_residual": residual, "eigensolve_seconds": eig_seconds,
        "max_rss_kib": int(rss_match[-1]), "cache_bytes": int(parts[1]),
        "cache_sha256": file_digest, "identity_digest": parts[2],
        "cache_data": str(data.resolve()), "cache_marker": str(marker.resolve()),
        "snapshot": str(snapshot.resolve()), "physical_accepted": False,
        "scope": "fixed-coupling N10 coarse-sector integrity gate only",
    }


def publish_json(path, result):
    path = Path(path)
    if path.exists() or path.is_symlink() or Path(str(path) + ".complete.sha256").exists():
        raise ValueError("refusing to overwrite shard gate")
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = (json.dumps(result, sort_keys=True, indent=2) + "\n").encode("utf-8")
    fd, temporary = tempfile.mkstemp(prefix=path.name + ".tmp.", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path)
        marker = Path(str(path) + ".complete.sha256")
        marker.write_text(hashlib.sha256(payload).hexdigest() + "\n", encoding="ascii")
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("tag", choices=sorted(SECTORS))
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--receipt-relative", default="sector/sector_receipts.csv")
    parser.add_argument("--log-relative", default="sector.log")
    parser.add_argument("--states", type=int)
    parser.add_argument("--julia-version", default="1.10.12")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    try:
        result = check(args.root, args.tag, args.snapshot, args.receipt_relative,
                       args.log_relative, states=args.states,
                       julia_version=args.julia_version)
        if args.output:
            publish_json(args.output, result)
        print(json.dumps(result, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"sector_gate_passed": False, "physical_accepted": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    sys.exit(main())
