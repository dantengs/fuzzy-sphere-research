#!/usr/bin/env python3
"""Create a single hashable N6--N10 external-OPE fit input from exact shard roots."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
import tempfile
import math
from pathlib import Path

PRIMARY_NS = (6, 7, 8, 9, 10)
REQUIRED = {"lambda_VVT", "lambda_SSS", "lambda_STT", "lambda_TTT_trace", "lambda_TTT_isometric"}
PRODUCER_FILES = {"finite_n_ope.csv", "finite_n_proxy_estimators.csv", "singlet_isolation.csv", "component_matrix_elements.csv", "external_state_ledger.csv", "cache_audit.csv", "channel_checks.csv", "forbidden_controls.csv", "resource_telemetry.json", "time-v.txt", "pilot_admission.json", "SHARD_READY", "SHA256SUMS", "provenance.json"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_shard(root: Path, validation: Path, n: int) -> tuple[dict[str, str], dict]:
    ready = root / "SHARD_READY"
    data = root / "finite_n_ope.csv"
    provenance = root / "provenance.json"
    if not ready.is_file() or ready.read_text(encoding="utf-8") != "PASS\n":
        raise ValueError(f"N={n} lacks SHARD_READY")
    if {p.name for p in root.iterdir() if p.is_file()} != PRODUCER_FILES:
        raise ValueError(f"N={n} producer file-set mismatch")
    if not data.is_file() or not provenance.is_file():
        raise ValueError(f"N={n} shard is incomplete")
    receipt_path = root / "SHA256SUMS"
    if not receipt_path.is_file():
        raise ValueError(f"N={n} lacks producer receipt")
    listed = dict(line.strip().split(",", 1) for line in receipt_path.read_text(encoding="utf-8").splitlines() if line.strip())
    if set(listed) != PRODUCER_FILES - {"SHA256SUMS", "SHARD_READY"} or any(sha256(root / name) != digest for name, digest in listed.items()):
        raise ValueError(f"N={n} producer receipt mismatch")
    success, validation_json = validation / "SUCCESS", validation / "validation.json"
    if {p.name for p in validation.iterdir() if p.is_file()} != {"SUCCESS", "validation.json"}:
        raise ValueError(f"N={n} validation file-set mismatch")
    if not success.is_file() or success.read_text(encoding="utf-8") != "PASS\n" or not validation_json.is_file():
        raise ValueError(f"N={n} lacks independent validation SUCCESS")
    validated = json.loads(validation_json.read_text(encoding="utf-8"))
    if validated.get("shard_receipt_sha256") != sha256(receipt_path) or validated.get("validated_files") != sorted(PRODUCER_FILES):
        raise ValueError(f"N={n} independent validation receipt mismatch")
    with data.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != len(REQUIRED) or len({row.get("observable_id") for row in rows}) != len(REQUIRED):
        raise ValueError(f"N={n} OPE schema/duplicate mismatch")
    selected = {row["observable_id"]: row for row in rows if row.get("status") == "PASS"}
    absent = REQUIRED - set(selected)
    if absent:
        raise ValueError(f"N={n} missing PASS OPE rows: {sorted(absent)}")
    if any(int(selected[key]["nm"]) != n for key in REQUIRED):
        raise ValueError(f"N={n} row identity mismatch")
    if len({selected[key]["protocol_id"] for key in REQUIRED}) != 1 or selected["lambda_VVT"]["protocol_id"] != "dqcp-vst-blind-comparison/v1":
        raise ValueError(f"N={n} protocol mismatch")
    for key, row in selected.items():
        value, ratio = float(row["value"]), float(row["ratio_to_lambda_VVT"])
        if not math.isfinite(value) or not math.isfinite(ratio):
            raise ValueError(f"N={n} nonfinite {key}")
        if key == "lambda_VVT":
            if ratio != 1.0: raise ValueError(f"N={n} VVT ratio mismatch")
        elif abs(ratio-value/float(selected["lambda_VVT"]["value"])) > 1e-10*max(1.0,abs(ratio)):
            raise ValueError(f"N={n} ratio mismatch {key}")
    if abs(float(selected["lambda_TTT_isometric"]["value"])/float(selected["lambda_TTT_trace"]["value"])-math.sqrt(27/20)) > 1e-8:
        raise ValueError(f"N={n} TTT convention mismatch")
    record = {"nm": str(n), "status": "PASS"}
    for key in REQUIRED:
        record[key] = selected[key]["value"]
    with (root / "finite_n_proxy_estimators.csv").open(encoding="utf-8", newline="") as handle:
        proxies = list(csv.DictReader(handle))
    proxy = {(row["observable_id"], row["estimator_id"]): row for row in proxies}
    wanted = {
        "lambda_STT_cross_proxy": ("lambda_STT", "OT_cross_permutation"),
        "lambda_SSS_density_proxy": ("lambda_SSS", "density_squared_normalized"),
        "lambda_SSS_pairing_proxy": ("lambda_SSS", "symplectic_pair_squared_normalized"),
    }
    if len(proxies) != 4 or len(proxy) != 4:
        raise ValueError(f"N={n} proxy estimator schema mismatch")
    for column, key in wanted.items():
        value=float(proxy[key]["value"])
        if not math.isfinite(value): raise ValueError(f"N={n} nonfinite {column}")
        record[column]=proxy[key]["value"]
    receipt = {"nm": n, "root": str(root.resolve()), "validation_root": str(validation.resolve()), "finite_n_ope_sha256": sha256(data), "provenance_sha256": sha256(provenance), "producer_receipt_sha256": sha256(receipt_path), "validation_receipt_sha256": sha256(validation_json)}
    return record, receipt


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shard-root", action="append", required=True, metavar="N=PATH")
    parser.add_argument("--validation-root", action="append", required=True, metavar="N=PATH")
    parser.add_argument("--output-csv", type=Path, required=True)
    parser.add_argument("--receipt-json", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.output_csv.exists() or args.receipt_json.exists():
            raise ValueError("outputs are create-only")
        roots: dict[int, Path] = {}
        for item in args.shard_root:
            raw_n, raw_path = item.split("=", 1)
            n = int(raw_n)
            if n in roots:
                raise ValueError(f"duplicate shard N={n}")
            roots[n] = Path(raw_path)
        if tuple(sorted(roots)) != PRIMARY_NS:
            raise ValueError("merge requires exactly the registered N6--N10 set")
        validations: dict[int, Path] = {}
        for item in args.validation_root:
            raw_n, raw_path = item.split("=", 1); n = int(raw_n)
            if n in validations: raise ValueError(f"duplicate validation N={n}")
            validations[n] = Path(raw_path)
        if tuple(sorted(validations)) != PRIMARY_NS:
            raise ValueError("merge requires independent validation for exactly N6--N10")
        records, receipts = zip(*(read_shard(roots[n], validations[n], n) for n in PRIMARY_NS))
        args.output_csv.parent.mkdir(parents=True, exist_ok=True)
        with args.output_csv.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["nm", "status", "lambda_VVT", "lambda_SSS", "lambda_STT", "lambda_TTT_trace", "lambda_TTT_isometric", "lambda_STT_cross_proxy", "lambda_SSS_density_proxy", "lambda_SSS_pairing_proxy"], lineterminator="\n")
            writer.writeheader(); writer.writerows(records)
        receipt = {"schema": "dqcp-external-ope-exact-set/v1", "N_values": list(PRIMARY_NS), "shards": list(receipts), "output_sha256": sha256(args.output_csv)}
        with args.receipt_json.open("x", encoding="utf-8") as handle:
            json.dump(receipt, handle, sort_keys=True, separators=(",", ":")); handle.write("\n")
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
