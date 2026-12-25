#!/usr/bin/env python3
"""Fail-closed validation for one cold N=6 or N=7 Fitzpatrick sector shard."""

import argparse
import json
import math
from pathlib import Path
import re
import sys

import check_fitzpatrick_sector_shard as base


def check(root, nm, tag, snapshot, receipt_relative="sector/sector_receipts.csv",
          log_relative="sector.log", require_cold=True):
    if nm not in (6, 7):
        raise ValueError("only N=6 or N=7 benchmark shards are accepted")
    if tag not in base.SECTORS:
        raise ValueError(f"unsupported sector: {tag}")

    root, snapshot = Path(root), Path(snapshot)
    receipt = base.read_single_receipt(root / receipt_relative)
    expected_sector, states = base.SECTORS[tag]
    try:
        receipt_nm = int(receipt["nm"])
        receipt_states = int(receipt["states"])
        dimension = int(receipt["dimension"])
        residual = float(receipt["max_h_residual"])
        eig_seconds = float(receipt["eigensolve_seconds"])
    except (KeyError, ValueError) as exc:
        raise ValueError("malformed sector receipt") from exc
    if (receipt_nm != nm or receipt.get("sector") != tag or
            receipt_states != states or dimension <= states + 1):
        raise ValueError("wrong N=6/7 sector receipt identity/count")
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
    rss = re.findall(r"Maximum resident set size \(kbytes\):\s*(\d+)", log_text)
    status = re.findall(r"Exit status:\s*(\d+)", log_text)
    if not rss or int(rss[-1]) <= 0 or not status or int(status[-1]) != 0:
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

    descriptor = base.cache_sector_tag(expected_sector)
    name_match = re.fullmatch(rf"nm{nm}_{descriptor}_([0-9a-f]{{64}})\.fitzec", data.name)
    if not name_match:
        raise ValueError("cache filename identity mismatch")
    parts = marker.read_text(encoding="ascii").strip().split()
    if (len(parts) != 3 or not base.HEX64.fullmatch(parts[0]) or
            not parts[1].isdigit() or not base.HEX64.fullmatch(parts[2])):
        raise ValueError("malformed cache completion marker")
    if int(parts[1]) <= 0 or int(parts[1]) != data.stat().st_size:
        raise ValueError("cache byte count mismatch")
    if parts[2] != name_match.group(1):
        raise ValueError("cache marker/filename identity mismatch")
    file_digest = base.digest(data)
    if file_digest != parts[0]:
        raise ValueError("cache data SHA256 mismatch")

    tables = base.read_identity(data)
    identity = tables["identity"]
    base.require_equal(identity, {
        "schema": 1,
        "kind": "complete-o5-fitzpatrick-eigensystem",
        "model": "o5-vector-highest-weight-v1",
        "nm": nm,
        "nf": 6,
        "no": 6 * nm,
        "ne": nm,
        "sector_mode": "highest",
        "lz2": 0,
        "requested_nstates": states,
        "state_count": states,
        "requested_ncv": 0,
        "effective_ncv": 2 * states,
        "u1_bits": base.float_bits(.197),
        "h1_bits": base.float_bits(-.0985),
        "eig_tol_bits": base.float_bits(1e-8),
        "julia_version": "1.10.12",
        "fuzzified_version": "1.3.0",
        "kernel": "Linux",
    }, "embedded identity")
    if identity.get("basis_dimension") != dimension:
        raise ValueError("receipt/cache basis dimension mismatch")
    base.require_equal(tables.get("identity.sector", {}), expected_sector, "sector identity")
    project = snapshot / "dqcp_reproduction"
    expected_sources = {
        name: base.digest(project / "o5_run" / name) for name in base.SOURCE_NAMES
    }
    base.require_equal(tables.get("identity.sources", {}), expected_sources, "source identity")
    base.require_equal(identity, {
        "project_sha256": base.digest(project / "Project.toml"),
        "manifest_sha256": base.digest(project / "Manifest.toml"),
    }, "project identity")
    return {
        "sector_gate_passed": True,
        "nm": nm,
        "sector": tag,
        "states": states,
        "dimension": dimension,
        "max_h_residual": residual,
        "eigensolve_seconds": eig_seconds,
        "max_rss_kib": int(rss[-1]),
        "cache_bytes": int(parts[1]),
        "cache_sha256": file_digest,
        "identity_digest": parts[2],
        "cache_data": str(data.resolve()),
        "cache_marker": str(marker.resolve()),
        "snapshot": str(snapshot.resolve()),
        "physical_accepted": False,
        "scope": "fixed-coupling N=6/7 cold-sector benchmark gate only",
    }


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("nm", type=int, choices=(6, 7))
    parser.add_argument("tag", choices=sorted(base.SECTORS))
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--receipt-relative", default="sector/sector_receipts.csv")
    parser.add_argument("--log-relative", default="sector.log")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    try:
        result = check(args.root, args.nm, args.tag, args.snapshot,
                       args.receipt_relative, args.log_relative)
        if args.output:
            base.publish_json(args.output, result)
        print(json.dumps(result, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"sector_gate_passed": False, "physical_accepted": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    sys.exit(main())
