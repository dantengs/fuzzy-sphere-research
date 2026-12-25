"""Recheck the 21 archived stages and establish the source timeline from Git objects.

Offline, read-only. No decryption or report data. Python >= 3.11 for file_digest.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = ROOT/"scratch"/"so3_n12"
ORIGINAL = "6f7e07ccb4ac951b3e9fd70a9305f1fa72d91a51"


def require(ok):
    if not ok:
        raise ValueError("archive mismatch")


def read(p):
    return json.loads(p.read_bytes())


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def git(*args, optional=False):
    p = subprocess.run(["git","--no-replace-objects","-C",str(ROOT),*args],
                       capture_output=True,timeout=25)
    if optional and p.returncode == 128:
        return None
    require(p.returncode == 0)
    return p.stdout


def tracked(p,commit="HEAD",optional=False):
    obj = git("cat-file","blob",commit+":"+p.relative_to(ROOT).as_posix(),optional=optional)
    return hashlib.sha256(obj).hexdigest() if obj is not None else None


def independent(*args):
    p = subprocess.run([sys.executable,"-I","-B",*args],cwd=ROOT,capture_output=True,
                       timeout=180,check=True)
    return p.stdout.decode("ascii").strip().splitlines()


def chronology(records):
    out = {}
    for family in ("af","direct"):
        cohort = records[family+"1"]
        commit = cohort["commit"]
        plans = [("1",[family+".py",family+".json"]),("_review1",[family+"_verify.py"]),
                 ("_join1",[family+"_join.py"])]
        previous = commit
        rows = {}
        for suffix, files in plans:
            name = family+suffix
            later = records[name]["commit"]
            git("merge-base","--is-ancestor",previous,later)
            previous = later
            stage = read(BASE/name/"manifest.json")
            require(stage["commit"] == later)
            for f in files:
                p = HERE/f
                code = digest(p)
                key = p.relative_to(ROOT).as_posix()
                require(all(j["files"][key] == code for j in stage["jobs"].values()))
                require(code == tracked(p) == tracked(p,later))
                earlier = tracked(p,commit,optional=True)
                if f == "af_join.py":
                    require(earlier is None)
                    require(git("ls-tree",commit,"--",key) == b"")
                else:
                    require(earlier == code)
                rows[f] = dict(sha256=code, in_producer_commit=(earlier == code), deployed=name)
        out[family] = dict(producer=commit, files=rows)
    return out


def verify():
    require(sys.flags.isolated and sys.dont_write_bytecode and __debug__)
    require(git("branch","--show-current").strip() == b"codex/fuzzy-sphere-so3-mc")
    stages = {p.stem:read(p) for p in sorted((HERE/"records").glob("*.json"))}
    census = read(HERE/"inventory.json")
    archive = read(HERE/"local_audit.json")
    extended = read(HERE/"campaign_check.json")
    require(set(stages) == set(archive["stages"]) == set(extended["scan"]))
    require(len(stages) == census["stages"] == 21)
    require(sum(len(r["jobs"]) for r in stages.values()) == census["jobs"] == 65)
    for k,h in archive["artifacts"].items():
        require(tracked(HERE/k,ORIGINAL) == h)
        if k != "resources.py":
            require(digest(HERE/k) == h)
    for k,h in extended["pins"].items():
        require(tracked(HERE/k) == digest(HERE/k) == h)
    for p in ["local_audit.json","campaign_check.json","inventory.json","proof_chain.json"]:
        require(tracked(HERE/p) == digest(HERE/p))
    results = independent(HERE/"offline_check.py",*stages)
    require(len(results) == len(stages))
    for (name,record),line in zip(stages.items(),results,strict=True):
        path = HERE/"records"/(name+".json")
        row = archive["stages"][name]
        require(digest(path) == tracked(path) == row["record"])
        require(line == row["independent"] and line.startswith(name+" PASS jobs="+str(len(record["jobs"]))+" "))
        require(independent(HERE/"dispatch.py","verify",name) == [row["dispatch"]] == ["ARCHIVE_OK "+name])
        for p,k in [("input.tar","source_tar"),("sealed.tar","archive"),("manifest.json","manifest")]:
            require(digest(BASE/name/p) == record[k])
        scan = extended["scan"][name]
        require(scan["manifest"] == record["manifest"] and set(scan["jobs"]) == set(record["jobs"]))
        for label,job in record["jobs"].items():
            require(scan["jobs"][label] == dict(id=job["id"],started=True,flags=[],private=False,
                    receipt=job["receipt"],freeze=job["freeze"],verified=job["receipt"]))
    return chronology(stages)


if __name__ == "__main__":
    try:
        result = verify()
        if sys.argv[1:] == ["--print-code-timeline"]:
            print(json.dumps(result,indent=2,sort_keys=True))
        else:
            require(not sys.argv[1:])
    except BaseException:
        sys.exit("ARCHIVE REVIEW BLOCKED")
    print("VERIFIED 21 STAGES AND CODE TIMELINE")
