"""Create a local-only post-release evidence record. Never unlock or decrypt."""
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
RUN = "i5_fullkk_20261215_a"
ROOT = HERE.parents[2]/"scratch"/"ising5"/RUN
FROZEN = "9b7afe2cb142c3e88818c6f2340dcdc44e310bed9a332c0ea9db72cefce36026"


def load(path,pin=None):
    raw = (ROOT/path).read_bytes()
    if pin is not None and hashlib.sha256(raw).hexdigest()!=pin:
        raise RuntimeError("wrong campaign")
    return json.loads(raw)


def make(pair,audit):
    config = load("freeze.json",FROZEN)
    out = dict(run=RUN,commit=config["commit"],frozen=FROZEN,pair=pair,audit=audit,
               roles={},scores={},build=config["build"]["wall_user_system_kb"])
    for role,key in (("pair",pair),("audit",audit)):
        lock = load(role+".lock",key)
        if lock["frozen"]!=FROZEN or role=="audit" and not all(
                x["ok"] for x in lock["receipts"].values()):
            raise RuntimeError("incomplete lock")
        sched = (ROOT/(role+"_slurm.txt")).read_text(encoding="utf-8-sig").splitlines()
        statuses = {s["JobId"]:s for s in (dict(y.split("=",1) for y in x.split()) for x in sched)}
        for name,item in lock["receipts"].items():
            perf = ROOT/"released"/name/"performance.json"
            data = dict(receipt=item,slurm=statuses[item["job"]])
            if perf.is_file():
                info = load(perf)
                if info["manifest"]!=item["manifest"] or not info["ok"]:
                    raise RuntimeError("bad release")
                data["performance"] = info
            out["roles"][name] = data
    for n in config["sizes"]:
        tag = f"audit{n}"
        if not all(out["roles"][role+str(n)]["receipt"]["ok"] for role in ("mc","ref")):
            out["scores"][n] = None
            continue
        path = ROOT/"released"/tag/"score.json"
        score = load(path)
        if score["n"]!=n or not score["audit"]["ok"]:
            raise RuntimeError("bad score")
        out["scores"][n] = hashlib.sha256(path.read_bytes()).hexdigest()
    with (HERE/"release_manifest.json").open("x",encoding="utf-8",newline="\n") as fp:
        json.dump(out,fp,indent=2,allow_nan=False,sort_keys=True)
        fp.write("\n")


if __name__=="__main__":
    make(*sys.argv[1:])
