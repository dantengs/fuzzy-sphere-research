#!/usr/bin/env python3
"""Admit the exact six charged jobs only after the N6-F and N9-F pilots pass."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import tomllib
from pathlib import Path


PILOTS=((6,"F_01_02"),(9,"F_01_02"))
REMAINING=((6,"V_07_08"),(7,"F_01_02"),(7,"V_07_08"),(8,"F_01_02"),(8,"V_07_08"),(9,"V_07_08"))
MANIFEST_NAMES={
    (n,pair):f"n{n}_{pair.lower()}.toml"
    for n,pair in PILOTS+REMAINING
}
COMMON_REPORT_KEYS=("source_commit","source_tree_sha256","operator_contract_sha256","deployment")
SCHEDULER_ROW_KEYS={"nm","endpoint_pair","job_id","state","exit_code","alloc_cpus","node_list","time_limit","raw_record_sha256"}
GIB=1<<30


def sha256(path:Path)->str:
    digest=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1<<20),b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path:Path)->dict:
    value=json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value,dict): raise ValueError(f"JSON object required: {path}")
    return value


def read_manifest(path:Path)->dict:
    with path.open("rb") as stream:return tomllib.load(stream)


def checked_scheduler_receipt(path:Path)->dict[tuple[int,str],dict]:
    payload=read_json(path)
    expected_top={"schema_version","collector","collector_sha256","collected_at_utc","collector_host","pilots"}
    if set(payload)!=expected_top or payload.get("schema_version")!=1 or payload.get("collector")!="scontrol-show-job-v1" or not isinstance(payload.get("pilots"),list):
        raise ValueError("scheduler receipt schema mismatch")
    collector=Path(__file__).with_name("collect_charged_pilot_scheduler_receipt.py")
    if payload.get("collector_sha256")!=sha256(collector):raise ValueError("scheduler collector digest mismatch")
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?Z",str(payload.get("collected_at_utc",""))):
        raise ValueError("scheduler collection timestamp mismatch")
    if not str(payload.get("collector_host","")):raise ValueError("scheduler collector host missing")
    rows={}
    for row in payload["pilots"]:
        if set(row)!=SCHEDULER_ROW_KEYS:raise ValueError("scheduler pilot row schema mismatch")
        key=(int(row["nm"]),str(row["endpoint_pair"]))
        if key in rows: raise ValueError("duplicate scheduler pilot")
        if str(row.get("state"))!="COMPLETED" or str(row.get("exit_code"))!="0:0" or not str(row.get("job_id","")).isdigit():
            raise ValueError("pilot scheduler terminal state rejected")
        expected_cpus=8 if key[0]==9 else 4
        if int(row.get("alloc_cpus",0))!=expected_cpus or not str(row.get("node_list","")):
            raise ValueError("pilot scheduler allocation mismatch")
        if not re.fullmatch(r"[0-9a-f]{64}",str(row.get("raw_record_sha256",""))):
            raise ValueError("pilot scheduler raw-record digest mismatch")
        rows[key]=row
    if set(rows)!=set(PILOTS): raise ValueError("scheduler pilot exact-set mismatch")
    if len({str(row["job_id"]) for row in rows.values()})!=2:raise ValueError("pilot job ids must differ")
    return rows


def rounded_resources(nm:int,pilots:list[dict])->tuple[int,int]:
    endpoints={int(row["nm"]):row for row in pilots}
    if set(endpoints)!={6,9}:raise ValueError("resource pilot endpoints incomplete")
    fraction=(nm-6)/3
    def interpolate(key:str)->float:
        lo=float(endpoints[6][key]);hi=float(endpoints[9][key])
        if lo<=0 or hi<=0:raise ValueError("non-positive pilot resource observation")
        return math.exp((1-fraction)*math.log(lo)+fraction*math.log(hi))
    peak=max(interpolate("peak_bytes"),1.0)
    elapsed=max(interpolate("elapsed_seconds"),1.0)
    required_mem=max(4*GIB,math.ceil(1.5*peak/GIB)*GIB)
    required_time=max(1800,math.ceil(2.0*elapsed/300)*300)
    return required_mem,required_time


def validate(bundle:Path,result_root:Path,scheduler_receipt:Path)->tuple[list[dict],list[dict],dict]:
    manifest_dir=bundle/"manifests"
    actual={path.name for path in manifest_dir.glob("*.toml")}
    expected=set(MANIFEST_NAMES.values())
    if actual!=expected: raise ValueError("campaign manifest exact-set mismatch")
    scheduler=checked_scheduler_receipt(scheduler_receipt)
    pilots=[]
    common=None
    for nm,pair in PILOTS:
        manifest_path=manifest_dir/MANIFEST_NAMES[(nm,pair)]
        manifest=read_manifest(manifest_path)
        output=result_root/"charged"/f"n{nm}_{pair.lower()}"
        if Path(manifest["result_root"])!=output: raise ValueError("pilot result-root mismatch")
        report_path=Path(str(output)+".validation.json")
        success_path=Path(str(output)+".SUCCESS")
        if success_path.read_text(encoding="utf-8")!="PASS\n": raise ValueError("pilot SUCCESS marker mismatch")
        report=read_json(report_path)
        if report.get("status")!="PASS" or int(report.get("nm",-1))!=nm or report.get("endpoint_pair")!=pair:
            raise ValueError("pilot validation identity mismatch")
        if report.get("manifest_sha256")!=sha256(manifest_path): raise ValueError("pilot manifest hash mismatch")
        runtime_provenance=report.get("runtime_provenance",{})
        if str(runtime_provenance.get("slurm_job_id",""))!=str(scheduler[(nm,pair)]["job_id"]):
            raise ValueError("pilot scheduler/provenance job mismatch")
        identity={key:report.get(key) for key in COMMON_REPORT_KEYS}
        if any(value is None for value in identity.values()): raise ValueError("pilot common provenance incomplete")
        if common is None: common=identity
        elif identity!=common: raise ValueError("mixed pilot provenance")
        time_data=report.get("time_v",{})
        if float(time_data.get("elapsed_seconds",0))<=0 or not 0.5<=float(time_data.get("cpu_efficiency",0))<=1.25:
            raise ValueError("pilot telemetry admission incomplete")
        peak_bytes=max(int(time_data.get("max_rss_kb",0))*1024,int(report.get("cgroup_peak_bytes",0)))
        if peak_bytes<=0 or int(report.get("allocated_mem_bytes",0))<=0 or int(report.get("allocated_time_seconds",0))<=0:
            raise ValueError("pilot allocation evidence incomplete")
        pilots.append({
            "nm":nm,"endpoint_pair":pair,"job_id":str(scheduler[(nm,pair)]["job_id"]),
            "hostname":str(runtime_provenance.get("hostname","")),
            "manifest_sha256":sha256(manifest_path),"validation_sha256":sha256(report_path),
            "success_sha256":sha256(success_path),"threads":int(manifest["solver"]["threads"]),
            "elapsed_seconds":float(time_data["elapsed_seconds"]),"cpu_efficiency":float(time_data["cpu_efficiency"]),
            "peak_rss_kb":int(time_data["max_rss_kb"]),"cgroup_peak_bytes":int(report["cgroup_peak_bytes"]),
            "peak_bytes":peak_bytes,"allocated_mem_bytes":int(report["allocated_mem_bytes"]),
            "allocated_time_seconds":int(report["allocated_time_seconds"]),
        })
    tasks=[]
    for nm,pair in REMAINING:
        manifest_path=manifest_dir/MANIFEST_NAMES[(nm,pair)]
        manifest=read_manifest(manifest_path)
        output=result_root/"charged"/f"n{nm}_{pair.lower()}"
        if Path(manifest["result_root"])!=output: raise ValueError("remaining result-root mismatch")
        expected_threads=8 if nm==9 else 4
        if int(manifest["solver"]["threads"])!=expected_threads: raise ValueError("remaining resource-class mismatch")
        for key,value in common.items():
            if manifest.get(key)!=value: raise ValueError("remaining task provenance mismatch")
        required_mem,required_time=rounded_resources(nm,pilots)
        tasks.append({"task_id":f"n{nm}_{pair.lower()}","nm":nm,"endpoint_pair":pair,
                      "manifest_path":manifest_path.as_posix(),"result_root":output.as_posix(),
                      "threads":expected_threads,"manifest_sha256":sha256(manifest_path),
                      "required_mem_bytes":required_mem,"required_time_seconds":required_time})
    return pilots,tasks,common


def main(argv=None)->int:
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle-root",type=Path,required=True)
    parser.add_argument("--campaign-result-root",type=Path,required=True)
    parser.add_argument("--scheduler-receipt",type=Path,required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    args=parser.parse_args(argv)
    if args.output_dir.exists():raise SystemExit("create-only campaign admission exists")
    try:
        pilots,tasks,common=validate(args.bundle_root,args.campaign_result_root,args.scheduler_receipt)
        staging=Path(str(args.output_dir)+f".staging.{os.getpid()}")
        if staging.exists():raise ValueError("campaign admission staging collision")
        staging.mkdir(parents=True)
        try:
            table=staging/"remaining_exact6.tsv"
            with table.open("x",encoding="utf-8",newline="") as stream:
                writer=csv.DictWriter(stream,fieldnames=tuple(tasks[0]),delimiter="\t",lineterminator="\n")
                writer.writeheader();writer.writerows(tasks)
            payload={"schema_version":1,"status":"PASS","pilot_exact_set":[list(x) for x in PILOTS],
                     "remaining_exact_set":[list(x) for x in REMAINING],"common_provenance":common,
                     "pilots":pilots,"remaining_tasks":tasks,"scheduler_receipt_sha256":sha256(args.scheduler_receipt),
                     "remaining_table_sha256":sha256(table)}
            admission=staging/"CAMPAIGN_ADMISSION.json"
            admission.write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n",encoding="utf-8")
            (staging/"SHA256SUMS").write_text(
                f"CAMPAIGN_ADMISSION.json,{sha256(admission)}\nremaining_exact6.tsv,{sha256(table)}\n",encoding="utf-8")
            (staging/"CAMPAIGN_ADMISSION.SUCCESS").write_text("PASS\n",encoding="utf-8")
            staging.rename(args.output_dir)
        except Exception:
            if staging.exists():shutil.rmtree(staging)
            raise
    except (OSError,KeyError,TypeError,ValueError,json.JSONDecodeError,tomllib.TOMLDecodeError) as error:
        print(f"ERROR: {error}")
        return 2
    print("PASS charged campaign admitted: pilots=N6-F,N9-F remaining=6")
    return 0


if __name__=="__main__":raise SystemExit(main())
