"""Shard a frozen N12 current campaign, preserving the original global RNG IDs."""
import hashlib
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "campaign"
SRC = HERE.parent / "source_8924d773"
SNAP = HERE / "snapshot"
SHARDS = HERE / "shards"
POINT = "N12_g1.0"
ARMS = ("main", "dt_half", "theta_deep")
NODES = (0, 3, 4)
ALL = set(range(1536))
FIX = "85a76317f307f461f847ad08fcf11d214286fd9c80fd36f08bb5e0d813704193"
BASE = "ccfca81a385743bee7a410a35690eae2f6698267cca2e0d8cd955f7e419d538b"
STATE = {"checkpoint_files", "completed_chain_ids", "planned_chain_ids", "status", "failed_chain_errors"}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def path(root, arm):
    return root / "points" / POINT / f"{POINT}_{arm}.json"


def read(p):
    return json.loads(p.read_bytes())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def write(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(f".{os.getpid()}.writing")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf8")
    tmp.replace(p)


def config(d):
    return {k: v for k,v in d.items() if k not in STATE}


def verify_code(d, src=SRC):
    expected = d["source_sha256"]
    require(len(expected)==8 and expected["stabilization"] == (BASE if src==SRC else FIX), "unexpected version")
    for key, digest in expected.items():
        require(sha(src / "dqcp_v2" / (key+".py")) == digest, "source changed: " + key)


def index(d, manifest, check=True):
    ids = d["completed_chain_ids"]
    plan = d["planned_chain_ids"]
    require(ids == sorted(set(ids)) and plan == sorted(set(plan)) and set(ids) <= set(plan) <= ALL, "invalid IDs")
    data = {}
    for r in d["checkpoint_files"]:
        cid, = r["chain_ids"]
        f = Path(r["path"])
        require(cid not in data and f == manifest.with_name(manifest.stem+"_raw") / f"chain_{cid:05d}.npz",
                f"unexpected path or duplicate {cid}")
        if check:
            require(sha(f) == r["sha256"], f"bad SHA: {f}")
        data[cid] = r
    require(sorted(data) == ids, "manifest ID mismatch")
    return data


def snapshot():
    require(not (HERE / "dispatch.json").exists(), "already dispatched")
    for arm in ARMS:
        src = path(OLD,arm)
        d = read(src)
        verify_code(d)
        require(d["point"]==POINT and d["arm"]==arm and d["planned_chain_ids"]==sorted(ALL), "unexpected campaign")
        data = index(d,src)
        if arm != "dt_half":
            require(ALL-set(data)==({367} if arm=="main" else set()), "unexpected main/deep gaps")
        dest = path(SNAP,arm)
        raw = dest.with_name(dest.stem+"_raw")
        raw.mkdir(parents=True, exist_ok=True)
        if dest.exists():
            before = read(dest)
            require(config(before) == config(d) and set(before["completed_chain_ids"]) <= set(data), "input regressed")
        for cid,r in data.items():
            f = Path(r["path"])
            copy = raw / f.name
            if not copy.exists():
                tmp = copy.with_suffix(".part")
                tmp.write_bytes(f.read_bytes())
                tmp.replace(copy)
            require(sha(copy) == r["sha256"], f"bad copy {cid}")
            r["path"] = str(copy)
        write(dest, d)
        print(arm, len(data), "verified", sha(dest), flush=True)


def dispatch():
    from dqcp_v2.current_campaign import _writer_lock
    p = path(OLD,"dt_half")
    with _writer_lock(p.with_suffix(".lock")):
        snapshot()
        d = read(path(SNAP,"dt_half"))
        missing = sorted(ALL-set(d["completed_chain_ids"]))
        require(0 < len(missing) <= 840, "recheck allocation")
        ids = {str(n):missing[i::len(NODES)] for i,n in enumerate(NODES)}
        for node, chains in ids.items():
            target = path(SHARDS / ("half"+node), "dt_half")
            require(not target.exists(), "existing shard")
            write(target,dict(config(d), planned_chain_ids=chains, completed_chain_ids=[],
                              checkpoint_files=[], failed_chain_errors={}, status="PREPARED"))
        write(HERE / "dispatch.json", {"nodes":ids,"frozen":{a:sha(path(SNAP,a)) for a in ARMS}})
        print("dispatched",len(missing), {k:len(v) for k,v in ids.items()},flush=True)


def run(node):
    from dqcp_v2 import current_campaign as cc
    from time import sleep
    require(Path(cc.__file__).resolve()==SRC/"dqcp_v2/current_campaign.py","wrong import")
    d = read(path(OLD,"dt_half"))
    verify_code(d)
    require(os.environ["SLURMD_NODENAME"]=="example-node-384-"+node, "node mismatch")
    write(HERE / "checks" / ("ready"+node+".json"), {"job":os.environ["SLURM_JOB_ID"],
          "cpus":len(os.sched_getaffinity(0)), "source_sha256":d["source_sha256"]})
    schedule = HERE / "dispatch.json"
    for _ in range(900):
        if schedule.exists():
            break
        sleep(1)
    plan = read(schedule)
    ids = plan["nodes"][node]
    dest = SHARDS / ("half"+node)
    doc = read(path(dest,"dt_half"))
    require(ids==doc["planned_chain_ids"] and config(doc)==config(d),"invalid shard")
    require(len(os.sched_getaffinity(0)) >= len(ids), "insufficient logical CPUs")
    print("RUNNING", node, len(ids), ids[:5], ids[-5:], flush=True)
    cc.run_arm(config(d), dest, len(ids), ids[0], 1)


if __name__=="__main__":
    if sys.argv[1]=="run":
        run(sys.argv[2])
    else:
        {"snapshot":snapshot,"dispatch":dispatch}[sys.argv[1]]()
