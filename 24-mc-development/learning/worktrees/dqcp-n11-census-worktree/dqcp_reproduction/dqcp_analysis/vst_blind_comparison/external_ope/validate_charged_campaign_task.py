#!/usr/bin/env python3
"""Authorize one production task against a frozen charged-campaign admission."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import tomllib
from pathlib import Path

from admit_charged_fg_campaign import REMAINING


TASK_COLUMNS=("task_id","nm","endpoint_pair","manifest_path","result_root","threads","manifest_sha256","required_mem_bytes","required_time_seconds")


def sha256(path:Path)->str:
    digest=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1<<20),b""):digest.update(block)
    return digest.hexdigest()


def main(argv=None)->int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--admission-root",type=Path,required=True);parser.add_argument("--manifest",type=Path,required=True)
    parser.add_argument("--result-root",type=Path,required=True);parser.add_argument("--threads",type=int,required=True)
    parser.add_argument("--allocated-mem-bytes",type=int,required=True)
    parser.add_argument("--allocated-time-seconds",type=int,required=True)
    args=parser.parse_args(argv)
    try:
        if (args.admission_root/"CAMPAIGN_ADMISSION.SUCCESS").read_text(encoding="utf-8")!="PASS\n":raise ValueError("campaign admission marker mismatch")
        receipt={}
        for line in (args.admission_root/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
            name,digest=line.split(",",1)
            if name in receipt:raise ValueError("duplicate campaign receipt entry")
            receipt[name]=digest
        expected={"CAMPAIGN_ADMISSION.json","remaining_exact6.tsv"}
        if set(receipt)!=expected or any(sha256(args.admission_root/name)!=digest for name,digest in receipt.items()):raise ValueError("campaign receipt mismatch")
        payload=json.loads((args.admission_root/"CAMPAIGN_ADMISSION.json").read_text(encoding="utf-8"))
        if payload.get("status")!="PASS" or payload.get("remaining_table_sha256")!=sha256(args.admission_root/"remaining_exact6.tsv"):raise ValueError("campaign admission payload mismatch")
        if payload.get("remaining_exact_set")!=[list(item) for item in REMAINING]:raise ValueError("campaign remaining exact-set mismatch")
        with (args.admission_root/"remaining_exact6.tsv").open(encoding="utf-8",newline="") as stream:
            reader=csv.DictReader(stream,delimiter="\t")
            if tuple(reader.fieldnames or ())!=TASK_COLUMNS:raise ValueError("campaign table schema mismatch")
            rows=list(reader)
        if len(rows)!=6 or len({row["task_id"] for row in rows})!=6:raise ValueError("campaign table cardinality mismatch")
        identities={(int(row["nm"]),row["endpoint_pair"]) for row in rows}
        if identities!=set(REMAINING):raise ValueError("campaign table identity exact-set mismatch")
        payload_rows=payload.get("remaining_tasks")
        if not isinstance(payload_rows,list) or len(payload_rows)!=6:raise ValueError("campaign payload task list mismatch")
        normalized_payload=[{key:str(item[key]) for key in TASK_COLUMNS} for item in payload_rows]
        if normalized_payload!=rows:raise ValueError("campaign table/payload task mismatch")
        manifest_sha=sha256(args.manifest)
        matches=[row for row in rows if row["manifest_sha256"]==manifest_sha]
        if len(matches)!=1:raise ValueError("manifest is not uniquely admitted")
        row=matches[0]
        with args.manifest.open("rb") as stream:manifest=tomllib.load(stream)
        identity=(int(manifest["nm"]),str(manifest["endpoint_pair"]))
        if identity not in REMAINING or int(row["nm"])!=identity[0] or row["endpoint_pair"]!=identity[1]:raise ValueError("production task identity mismatch")
        if Path(row["result_root"]).resolve()!=args.result_root.resolve() or Path(manifest["result_root"]).resolve()!=args.result_root.resolve():raise ValueError("production result-root mismatch")
        if int(row["threads"])!=args.threads or int(manifest["solver"]["threads"])!=args.threads:raise ValueError("production thread class mismatch")
        required_mem=int(row["required_mem_bytes"]);required_time=int(row["required_time_seconds"])
        if not required_mem<=args.allocated_mem_bytes<=int(1.25*required_mem):raise ValueError("production memory allocation outside admitted range")
        if not required_time<=args.allocated_time_seconds<=int(1.25*required_time):raise ValueError("production time allocation outside admitted range")
    except (OSError,KeyError,TypeError,ValueError,json.JSONDecodeError,tomllib.TOMLDecodeError) as error:
        print(f"ERROR: {error}");return 2
    print(f"PASS admitted production task N={identity[0]} endpoint={identity[1]} threads={args.threads}")
    return 0


if __name__=="__main__":raise SystemExit(main())
