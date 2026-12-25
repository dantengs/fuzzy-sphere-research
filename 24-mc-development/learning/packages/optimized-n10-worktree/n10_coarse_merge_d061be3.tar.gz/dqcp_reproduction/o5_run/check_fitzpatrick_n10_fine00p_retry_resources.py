#!/usr/bin/env python3
"""Resource acceptance gate for the cold N10 fine:00p retry only.

The retry intentionally has a separate gate: it requires cgroup-v2 evidence
and classifies the 614.4--691.2 GiB band as review-required instead of silently
accepting a run merely because it did not OOM.
"""
import argparse, json
from pathlib import Path
from check_fitzpatrick_n67_resources import (parse_cgroup_snapshot, parse_key_value_text,
                                              parse_lscpu_topology, read_regular_text,
                                              parse_process_resource_log, parse_cpuset)
from fitzpatrick_n10_cohort_contract import create_complete_json

ALLOCATED = 768 * 1024 ** 3
# Yellow preserves evidence but prevents automatic numerical acceptance;
# red is an even stronger manual-capacity-review boundary, never a reason to
# shrink the allocation retrospectively.
GREEN_PEAK = ALLOCATED * 4 // 5
YELLOW_PEAK = ALLOCATED * 9 // 10

def check(root):
    root=Path(root)
    if root.is_symlink() or not root.is_dir(): raise ValueError("retry root missing or linked")
    launch=parse_key_value_text(read_regular_text(root/"launch.meta"))
    for key,value in {"cohort":"fine","sector":"00p","julia_version":"julia version 1.11.7",
                      "optimization_shim":"forbidden","allocated_memory_bytes":str(ALLOCATED),
                      "cores":"48","native_threads":"48"}.items():
        if launch.get(key)!=value: raise ValueError(f"retry launch identity mismatch: {key}")
    # exit.meta is written by the EXIT trap only after this gate succeeds.  The
    # monitor's terminal child status is therefore the numerical success proof.
    process_log=read_regular_text(root/"sector.log")
    parse_process_resource_log(process_log)
    topology=parse_lscpu_topology(read_regular_text(root/"topology_before.log"))
    before_text=read_regular_text(root/"cgroup_before.meta"); after_text=read_regular_text(root/"cgroup_after.meta")
    before=parse_cgroup_snapshot(before_text); after=parse_cgroup_snapshot(after_text)
    sample=parse_key_value_text(read_regular_text(root/"cgroup_sample.meta"))
    if (sample.get("cgroup_path") != before["path"] or int(sample.get("sample_count", "0")) < 1
            or sample.get("sample_period_seconds") != "0.200"
            or "task.cpus_allowed_list" not in sample):
        raise ValueError("missing valid 0.2-second periodic cgroup sample")
    sampled_affinity = parse_cpuset(sample["task.cpus_allowed_list"])
    if sampled_affinity != after["task_affinity"]:
        raise ValueError("sampled numerical affinity differs from cgroup evidence")
    if (before["path"]!=after["path"] or before["memory_max"]!=ALLOCATED
            or after["memory_max"]!=ALLOCATED): raise ValueError("cgroup identity or allocation mismatch")
    if (not after["task_affinity"].issubset(after["cpuset"]) or len(after["task_affinity"]) != 48
            or before["task_affinity"] != after["task_affinity"]): raise ValueError("task affinity is not stable 48 CPUs inside cgroup")
    if not after["task_affinity"].issubset(topology): raise ValueError("affinity CPU is absent from topology")
    physical={(topology[cpu][0],topology[cpu][1]) for cpu in after["task_affinity"]}
    if len(physical) != 48: raise ValueError("task affinity is not 48 distinct physical cores")
    raw_before,raw_after=parse_key_value_text(before_text),parse_key_value_text(after_text)
    if (not raw_before.get("cpuset.mems.effective")
            or raw_before.get("cpuset.mems.effective") != raw_after.get("cpuset.mems.effective")):
        raise ValueError("cgroup NUMA memory set is missing or changed")
    if "memory.events.oom_group_kill" not in raw_before or "memory.events.oom_group_kill" not in raw_after:
        raise ValueError("cgroup oom_group_kill evidence is missing")
    deltas={key:after["events"].get(key,0)-before["events"].get(key,0) for key in ("max","oom","oom_kill")}
    deltas["oom_group_kill"]=int(raw_after["memory.events.oom_group_kill"])-int(raw_before["memory.events.oom_group_kill"])
    if any(value != 0 for value in deltas.values()): raise ValueError("cgroup memory event changed")
    if after["memory"]["memory.swap.current"] or after["memory"]["memory.swap.peak"]: raise ValueError("swap usage is non-zero")
    if int(sample.get("memory.swap.current.sample_peak", "-1")) != 0:
        raise ValueError("sampled swap usage is non-zero")
    peak=after["memory"]["memory.peak"]
    if peak <= 0 or peak > ALLOCATED: raise ValueError("invalid cgroup memory peak")
    sampled_peak = int(sample.get("memory.current.sample_peak", "-1"))
    if sampled_peak <= 0 or sampled_peak > peak:
        raise ValueError("sampled cgroup memory peak is invalid")
    state="green" if peak <= GREEN_PEAK else "yellow" if peak <= YELLOW_PEAK else "red"
    return {"schema":1,"resource_gate_passed":state=="green","capacity_review_required":state!="green",
            "physical_accepted":False,"allocated_memory_bytes":ALLOCATED,"memory_peak_bytes":peak,
            "memory_peak_green_limit_bytes":GREEN_PEAK,"memory_peak_yellow_limit_bytes":YELLOW_PEAK,
            "capacity_tier":state,"memory_events_delta":deltas,
            "swap_used":False,"affinity_ok":True,"cpuset_cpus":len(after["cpuset"]),
            "task_affinity_cpus":len(after["task_affinity"]),"physical_cores":len(physical),
            "scope":"N10 fine:00p cold retry resource gate"}

def main(argv=None):
    p=argparse.ArgumentParser(); p.add_argument("root",type=Path); p.add_argument("--output",type=Path); a=p.parse_args(argv)
    try:
        payload=check(a.root); create_complete_json(a.output or a.root/"retry_resource_gate.json",payload); print(json.dumps(payload,sort_keys=True)); return 0 if payload["resource_gate_passed"] else 1
    except (OSError,ValueError,KeyError) as e: print(json.dumps({"resource_gate_passed":False,"physical_accepted":False,"error":str(e)},sort_keys=True)); return 1
if __name__ == "__main__": raise SystemExit(main())
