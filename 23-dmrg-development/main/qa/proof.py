"""Verify a cold/warm DMRG receipt against its Git object, including both sides of a merge."""
import argparse
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"qa/n6"))
from audit import audit, compare, files_of, LIMIT
from submit import need

BASE = "7d81baeb1df786645fdc7c6615828abc5cb3fdd8"
NOTES = "refs/notes/dmrg-n6"
ZERO = "0"*40


def git(*args,data=None):
    return subprocess.check_output(["git","-C",str(ROOT),*args],input=data)


def commit(sha):
    need(re.fullmatch("[0-9a-f]{40}",sha) and
         git("rev-parse","--verify",sha+"^{commit}").decode().strip()==sha,"need a complete commit ID")
    return sha


class Receipt:
    def __init__(self,data):
        self.data = data

    def read_bytes(self):
        return self.data


def verify(raw,sha):
    report = audit(Receipt(raw),commit(sha),ROOT)
    if sha==BASE:
        need(report["receipt_sha256"]=="ae3b5ce42e3803380c08b29e47d317af2eb07aca620a1d8c7eff2119a0c3ea6c",
             "wrong import evidence")
    else:
        archive = files_of(raw)
        for part in ("run.sbatch","gate.py","reference.json","cache.sha256","sources.txt","submit.py"):
            name = "qa/n6/"+part
            need(git("show",sha+":"+name)==archive[name],"different test harness: "+name)
    return report


def record(sha,receipt):
    raw = receipt.read_bytes()
    report = verify(raw,sha)
    obj = git("hash-object","-w","--stdin",data=raw).decode().strip()
    git("notes","--ref="+NOTES,"add","-C",obj,sha)
    need(git("notes","--ref="+NOTES,"show",sha)==raw,"note round trip failed")
    print("Recorded",sha,"N=6 job",report["job"],report["receipt_sha256"])


def read(sha):
    raw = git("notes","--ref="+NOTES,"show",commit(sha))
    return verify(raw,sha)


def check_merge(sha):
    parents = git("show","-s","--format=%P",commit(sha)).decode().split()
    need(len(parents)==2,"main requires a two-parent merge")
    before,after = read(parents[1]),read(sha)
    need(before["job"]!=after["job"],"merge requires a fresh calculation")
    need(before["states"].keys()==after["states"].keys(),"missing states")
    errors = [compare(before["states"][k],v) for k,v in after["states"].items()]
    worst = max(max(d.values()) for d in errors)
    need(worst<LIMIT,"post-merge physical regression")
    print("PASS",sha,"pre",before["job"],"post",after["job"],"maximum change",worst)


def check_push(lines):
    updates = [line.split() for line in lines]
    notes = [new for _,new,remote,_ in updates if remote==NOTES]
    for _,new,remote,old in updates:
        if remote!="refs/heads/main":
            continue
        commit(new)
        need(notes==[git("rev-parse",NOTES).decode().strip()],
             "push main together with its current refs/notes/dmrg-n6 using --atomic")
        previous = commit(BASE if old==ZERO else old)
        if old==ZERO:
            read(BASE)
        if previous==new:
            continue
        sequence = git("rev-list","--first-parent","--reverse",previous+".."+new).decode().split()
        need(sequence,"main cannot move backward")
        for sha in sequence:
            need(git("rev-parse",sha+"^1").decode().strip()==previous,"unverified main history")
            check_merge(sha)
            previous = sha
        need(previous==new,"incomplete ancestry")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command",required=True)
    store = sub.add_parser("record")
    store.add_argument("sha")
    store.add_argument("receipt",type=Path)
    sub.add_parser("check").add_argument("sha")
    sub.add_parser("push")
    args = p.parse_args()
    if args.command=="record":
        record(args.sha,args.receipt)
    elif args.command=="check":
        check_merge(args.sha)
    else:
        check_push(sys.stdin)
