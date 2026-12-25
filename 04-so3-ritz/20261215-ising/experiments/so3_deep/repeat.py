"""Bind the failed-audit pilot to its rerun, without loading physical values here."""
import json
from pathlib import Path
import subprocess
import sys
import tarfile

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from proof import REMOTE, offline, verify
from campaign import d, SCRATCH, ROOT, PARENT, git, require, digest, PREFIX

def run():
    verify("bs_check4")
    newer,_ = offline("bs4")
    record = HERE/"records/bs3.json"
    require(record.read_bytes()==git("cat-file","blob","HEAD:"+PREFIX+"records/bs3.json"))
    old = d.read(record)
    proof = d.read(HERE/"proofs/bs_check4.json")
    info = d.read(SCRATCH/"bs3/manifest.json")
    require(old["directory"]==PARENT+"/bs3")
    require(digest((SCRATCH/"bs3/manifest.json").read_bytes())==old["manifest"])
    require(digest((SCRATCH/"bs3/input.tar").read_bytes())==old["source_tar"])
    d.check_tar(SCRATCH/"bs3/sealed.tar",old,info)
    fresh = d.read(SCRATCH/"bs4/manifest.json")
    require(info["jobs"]==fresh["jobs"] and info["supervisor"]==fresh["supervisor"])
    require(set(old["jobs"])==set(newer["jobs"]))
    for key in old["jobs"]:
        require(old["jobs"][key]["id"]!=newer["jobs"][key]["id"])
    with tarfile.open(SCRATCH/"bs3/input.tar","r:") as src:
        for name,obj in info["jobs"].items():
            for path,h in obj["files"].items():
                require(digest(src.extractfile("objects/"+h).read())==h)
    source = "review="+repr(old)+"\n"+REMOTE.split("raw, evidence = {}, {}")[0]+"""
print(json.dumps({k:read_job(review,k)[1]["sha256"] for k in review["jobs"]},sort_keys=True))
"""
    cmd = ("set -eu; cd "+old["directory"]+"; ulimit -c 0; ulimit -v 1572864; "
           "timeout 90s nice -n 19 /usr/bin/python3 -B -I -S -")
    r = subprocess.run(["ssh",*d.SSH,d.TARGET,cmd],input=source.encode(),cwd=ROOT,
                       timeout=115,check=True,capture_output=True)
    matched = json.loads(r.stdout)
    require(matched=={k:proof["jobs"][k]["sha256"] for k in newer["jobs"]})
    result = dict(raw=matched,exact_check=True,same_jobs=True,
                  manifests=[old["manifest"],newer["manifest"]],
                  double_cancellation_reproduced=proof["roundoff"]>0)
    target = HERE/"proofs/repeat.json"
    if not target.exists():
        d.write(target,result)
    require(d.read(target)==result)
    print("PILOT RAW BYTES MATCH",len(matched),"ORIGINAL ROUNDING REPRODUCED",
          result["double_cancellation_reproduced"])

if __name__=="__main__":
    try:
        run()
    except BaseException:
        sys.exit("PILOT REPLAY BLOCKED")
