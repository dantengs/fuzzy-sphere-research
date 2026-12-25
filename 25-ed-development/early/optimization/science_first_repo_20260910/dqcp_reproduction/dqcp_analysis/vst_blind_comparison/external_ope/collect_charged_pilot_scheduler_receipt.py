#!/usr/bin/env python3
"""Collect fail-closed Slurm evidence for the exact N6-F/N9-F pilots."""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import re
import socket
import subprocess
from pathlib import Path


PILOTS={(6,"F_01_02"):4,(9,"F_01_02"):8}
DENIED_NODES={"example-node-384-4"}


def sha256_bytes(value:bytes)->str:
    return hashlib.sha256(value).hexdigest()


def parse_record(text:str)->dict[str,str]:
    fields={}
    for match in re.finditer(r"(?:^|\s)([A-Za-z][A-Za-z0-9_]*)=(\S*)",text.strip()):
        key,value=match.groups()
        if key in fields:raise ValueError(f"duplicate scontrol field: {key}")
        fields[key]=value
    return fields


def duration_seconds(value:str)->int:
    match=re.fullmatch(r"(?:(\d+)-)?(\d+)(?::(\d+))?(?::(\d+))?",value)
    if not match:raise ValueError(f"unsupported Slurm duration: {value}")
    days_token,first,second,third=match.groups()
    days=int(days_token or 0)
    if third is not None:
        hours,minutes,seconds=int(first),int(second),int(third)
    elif second is not None:
        if days_token is None:
            hours,minutes,seconds=0,int(first),int(second)
        else:
            hours,minutes,seconds=int(first),int(second),0
    else:
        if days_token is None:
            hours,minutes,seconds=0,int(first),0
        else:
            hours,minutes,seconds=int(first),0,0
    if minutes>=60 or seconds>=60:raise ValueError(f"invalid Slurm duration: {value}")
    total=days*86400+hours*3600+minutes*60+seconds
    if total<=0:raise ValueError("non-positive Slurm duration")
    return total


def query(job_id:str)->str:
    if not re.fullmatch(r"[0-9]+",job_id):raise ValueError("numeric Slurm job id required")
    return subprocess.check_output(
        ["scontrol","show","job","-o",job_id],text=True,encoding="utf-8",errors="strict"
    ).strip()


def checked_row(nm:int,endpoint_pair:str,job_id:str,raw:str)->dict:
    identity=(nm,endpoint_pair)
    if identity not in PILOTS:raise ValueError("scheduler pilot exact-set mismatch")
    fields=parse_record(raw)
    if fields.get("JobId")!=job_id:raise ValueError("scontrol job id mismatch")
    if fields.get("JobState")!="COMPLETED" or fields.get("ExitCode")!="0:0":
        raise ValueError("pilot scheduler terminal state rejected")
    if not fields.get("NodeList") or fields["NodeList"] in DENIED_NODES|{"(null)"}:
        raise ValueError("pilot node rejected")
    if int(fields.get("AllocCPUS","0"))!=PILOTS[identity]:raise ValueError("pilot CPU allocation mismatch")
    duration_seconds(fields.get("TimeLimit",""))
    return {
        "nm":nm,"endpoint_pair":endpoint_pair,"job_id":job_id,"state":fields["JobState"],
        "exit_code":fields["ExitCode"],"alloc_cpus":int(fields["AllocCPUS"]),
        "node_list":fields["NodeList"],"time_limit":fields["TimeLimit"],
        "raw_record_sha256":sha256_bytes((raw+"\n").encode("utf-8")),
    }


def collector_sha256()->str:
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def main(argv=None)->int:
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    duration=commands.add_parser("duration",help="print current allocation TimeLimit in seconds")
    duration.add_argument("--job-id",required=True)
    collect=commands.add_parser("collect",help="write the exact two-pilot scheduler receipt")
    collect.add_argument("--pilot",action="append",nargs=3,metavar=("N","ENDPOINT","JOB_ID"),required=True)
    collect.add_argument("--output",type=Path,required=True)
    args=parser.parse_args(argv)
    try:
        if args.command=="duration":
            fields=parse_record(query(args.job_id))
            if fields.get("JobId")!=args.job_id:raise ValueError("scontrol job id mismatch")
            print(duration_seconds(fields.get("TimeLimit","")))
            return 0
        if args.output.exists():raise ValueError("create-only scheduler receipt exists")
        requested=[]
        for n,pair,job_id in args.pilot:
            requested.append((int(n),pair,job_id))
        if {(n,pair) for n,pair,_ in requested}!=set(PILOTS) or len(requested)!=len(PILOTS):
            raise ValueError("scheduler pilot exact-set mismatch")
        rows=[checked_row(n,pair,job_id,query(job_id)) for n,pair,job_id in sorted(requested)]
        if len({row["job_id"] for row in rows})!=2:raise ValueError("pilot job ids must differ")
        payload={
            "schema_version":1,"collector":"scontrol-show-job-v1",
            "collector_sha256":collector_sha256(),
            "collected_at_utc":dt.datetime.now(dt.timezone.utc).isoformat().replace("+00:00","Z"),
            "collector_host":socket.gethostname(),"pilots":rows,
        }
        with args.output.open("x",encoding="utf-8") as stream:
            json.dump(payload,stream,indent=2,sort_keys=True);stream.write("\n")
    except (OSError,ValueError,subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}")
        return 2
    print("PASS collected exact N6-F/N9-F Slurm receipt")
    return 0


if __name__=="__main__":raise SystemExit(main())
