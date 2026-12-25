"""Offline, pinned calibration diagnostics. Only --capture reads closed N=14 logs."""
from hashlib import sha256
import argparse
import gzip
import io
import json
from pathlib import Path
import subprocess
import tarfile

from decision import require


BASE = Path(__file__).resolve().parents[2]
OUT = BASE/"results_cluster/spectral_control"
SNAP = "snap_2026-12-24T173227.json.gz"
DIGEST = "3ffd81acb423229290cf198dfe8fbbcdc448209ce4c4438347371446efb34e7c"
REVISION = "3cd484e8d5f72cafa33f3aa1af7cf51f8709059d"
CLUSTER = "/work/example/dqcp_dmrg"
OLD = "v0.4.0/calibration-n14-01"
FINE = "v0.4.0/cal1416-1224-b"
JT = "jt-repeat14-1223"
PAIR = "pair-repeat14-1223/ax14"
RAW = OUT/"n14.tar.gz"
G14 = 1.081747608217717
PARENTS = (("recoverp","pair","44792"),("priorj","current","44618"),("retryt","stress","44710"))
FINE_JOBS = {"pair":"44827","current":"44825","stress":"44826"}


def snapshot(raw):
    require(sha256(raw).hexdigest()==DIGEST,"unrecognized handoff")
    data=json.loads(gzip.decompress(raw))
    require(data["revision"]==REVISION and data["at"]=="2026-12-24T17:32:27+08:00"
            and sorted(r["job"] for r in data["items"])==list(range(44825,44837)),
            "unexpected campaign")
    return data


def members(raw):
    files={}
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:gz") as src:
        for item in src:
            s=item.name
            require(item.isfile() and s not in files and s.startswith((OLD+"/",FINE+"/",JT+"/",PAIR+"/"))
                    and ".." not in s.split("/") and item.size<16<<20,"invalid metadata")
            files[s]=src.extractfile(item).read()
    index = b"".join((sha256(files[k]).hexdigest()+"  "+k+"\n").encode() for k in sorted(files))
    require(len(files)==232 and sha256(index).hexdigest()==
            "3d658673a02708d0c60f7e1805a4a5b41b7ef4e2034d85ae14fec61733a460ab",
            "changed N14 evidence")
    return files


def capture(directory):
    """Do not request terminal receipts after their expiry or access any live N=16 folder."""
    raw=(directory/SNAP).read_bytes()
    handoff=snapshot(raw)
    paths=[f"{FINE}/revision",f"{FINE}/fine14/plan.json",f"{FINE}/launch/campaign.py"]
    for name,role,job in PARENTS:
        paths.extend((f"{OLD}/{name}/plan.json",f"{OLD}/logs/{job}-solve.json",f"{OLD}/logs/{job}.start",
                      f"{OLD}/logs/g14-{name}-{role}-{job}.out"))
        raised=FINE_JOBS[role]
        paths.extend((f"{FINE}/logs/{raised}-{role}.json",f"{FINE}/logs/{raised}.start",
                      f"{FINE}/logs/fine14-{role}-{raised}.out"))
        for root in (f"{OLD}/{name}/{role}",f"{FINE}/fine14/{role}"):
            paths.extend(f"{root}/{tail}" for tail in ("result.json","round-*.json",
                          "checkpoints/generation_*/manifest.json","checkpoints/generation_*/COMPLETE"))
    for channel,job in (("current","44815"),("stress","44816")):
        root=f"{JT}/{channel}14-a"
        paths.extend(f"{root}/{tail}" for tail in ("job","revision.json","staged.sha256",
            f"logs/{job}.start",f"logs/repeat-{job}.out",f"logs/{job}-*.json","runs/*/*.json",
            "runs/*/checkpoints/generation_*/manifest.json","runs/*/checkpoints/generation_*/COMPLETE"))
    paths.extend(f"{PAIR}/{tail}" for tail in ("job","revision.json","inputs.sha256","logs/44817.start",
                 "logs/path-44817.out","logs/*.json","logs/a1/*.json","logs/b2/*.json"))
    # All globs above refer to this fixed list of completed DMRG trials.
    cmd=f"set -euo pipefail; cd {CLUSTER}; LC_ALL=C tar -czf - -- "+" ".join(paths)
    packet=subprocess.check_output(["ssh","-o","BatchMode=yes","research-cluster",cmd])
    files=members(packet)
    require(files[FINE+"/revision"].decode().strip()==REVISION and
            sha256(files[FINE+"/launch/campaign.py"]).hexdigest()==handoff["sources"]["launch/campaign.py"],
            "different campaign")
    for item in handoff["items"][:3]:
        name=f"{FINE}/fine14/{item['role']}/result.json"
        require(sha256(files[name]).hexdigest()==item["result_sha"],"changed N14 record")
    OUT.mkdir(parents=True,exist_ok=True)
    for path,value in ((OUT/SNAP,raw),(RAW,packet)):
        if not path.exists():
            with path.open("xb") as fp:
                fp.write(value)
        require(path.read_bytes()==value or (path==RAW and members(path.read_bytes())==files),
                "different file already present")
        print(path.name,path.stat().st_size,sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--capture",type=Path,required=True)
    capture(ap.parse_args().capture)
