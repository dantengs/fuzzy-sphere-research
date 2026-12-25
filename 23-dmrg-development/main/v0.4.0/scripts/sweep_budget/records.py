"""Use measured DMRG rounds only. Each charge is one actual recorded sweep or group."""
import os
from dataclasses import dataclass
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(BASE/"scripts"/name) for name in ("cal14","calibration")]
sys.modules["fsdmrg.ed"] = None
from budget import digest, need, read
from match import point
from resolution import ROLES, checks, earlier
from response import rows_to_point

RUN10 = BASE/"results_cluster/calibration_n10/dmrg"
RUN12 = BASE/"results_cluster/calibration_n12/dmrg"


@dataclass
class Sample:
    point: dict
    labels: bool
    work: dict
    parents: tuple = ()


def union(*items):
    out = {}
    for x in items:
        for k,v in x.work.items():
            need(out.setdefault(k,v)==v,"inconsistent cost for shared solve")
    return sum(v[0] for v in out.values()),sum(v[1] for v in out.values())


def ten(name,short=False):
    """Replay the same early / final stencils as match.point. Includes all preceding caps."""
    root = RUN10/name
    g = read(root/"schedule.json")["g"]
    wd = Path.cwd()
    try:
        os.chdir(RUN10)
        p = point(10,name,g,{},"early" if short else "final")
    finally:
        os.chdir(wd)
    work,ok = {},True
    for k,role in enumerate(ROLES):
        suffix = ("-4" if not k else "-3") if short else ""
        m = read(root/(role+suffix+".json"))
        key = "N10-"+role if k else "pair"
        hist = read(root/key/"result.json")["records"]
        stop = m["generation"]
        need(1<=stop<=len(hist) and (short or stop==len(hist)), "missing measured generation")
        for i,r in enumerate(hist[:stop],1):
            need(r["job"]==m["job"]==p["jobs"][role] and r["job"]==m["target_job"], "job changed")
            work[m["job"],i] = ((len(r["noises"]),r["dmrg_s"]) if k else (1,r["elapsed"]))
        if k:
            r = hist[stop-1]
            need(abs(r["energies"][0]-m["energy"][0])<1e-8 and r["M"]==m["M"],"changed state")
            ok &= abs(r["L2"][0]-(2 if k==1 else 6))<.01 and abs(r["C2"][0]-(3 if k==1 else 0))<.01
        else:
            ok &= max(map(abs,m["angular"]))<.01
    return Sample(p,ok,work)


def archived(tag,first=False):
    """Read the same-g prefix of a final point. Skip earlier g when charging confirmation."""
    data = read(RUN12/"reports"/(tag+".json"))
    folders = data["folders"]
    need(len(folders) in (2,3),"folders")
    runs = {}
    chains,parents = [],[]
    for folder,role in zip(list(folders)+[folders[-1]],ROLES):
        loc = (folder,role)
        chain = []
        while True:
            need(loc not in runs and len(loc)==2 and loc[1]==role, "cycle or role change")
            path = RUN12.joinpath(*loc,"result.json")
            d = read(path)
            cfg = d["identity"]
            need(cfg["role"]==role and cfg["source"]==data["source"] and
                 cfg["N"]==data["N"] and cfg["phase"]==loc[0], "unrelated run")
            if not chain:
                need(cfg["job"]==data["jobs"][role] and data["inputs"][path.relative_to(RUN12).as_posix()]
                     ==digest(path) and cfg["g"]==data["point"]["g"],"input changed")
            runs[loc] = d
            if cfg["g"] != data["point"]["g"]:
                parents.append(cfg["job"])
                break
            chain.append(d)
            if not cfg.get("parent"):
                break
            loc = tuple(cfg["parent"].split("/"))
            plan = read(path.parent.parent/"plan.json")
            need(plan["parent_hashes"][role]==digest(RUN12.joinpath(*loc,"result.json")),
                 "wrong parent digest")
        values = list(earlier(chain[0],runs))[::-1]
        need(len(values)==sum(len(r["rows"]) for r in chain) and
             values[-1][1]==data["rows"][len(chains)],"missing path")
        if first:
            end = values[-1][1]["M"]
            stop = next(i for i,(_,row) in enumerate(values) if row["M"]==end)
            values = values[:stop+1]
        chains.append(values)
    work = {}
    for seq in chains:
        for job,r in seq:
            k = (job,r["M"],r["sweeps"])
            need(r["g"]==data["point"]["g"] and k not in work and r["dmrg_s"]>0, "mixed solve")
            work[k] = (2,r["dmrg_s"])
    rows = [s[-1][1] for s in chains]
    p = rows_to_point(rows)
    if not first:
        need(p==data["point"],"inconsistent physical data")
    return Sample(p,checks(rows)[0],work,tuple(parents))
