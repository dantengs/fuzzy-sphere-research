"""Check the original pairing test against the corrected full-probe submission.

This isolated digest verifier does not export any spectrum or vector.
"""
from pathlib import Path
import json
import subprocess
import sys
import tarfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from proof import REMOTE, offline, verify
from campaign import ROOT, SCRATCH, PARENT, PREFIX, d, git, require, digest, encode, NEW


COMPARE = r"""
out = {}
for k in sorted(review["jobs"]):
    x,xmeta = read_job(first,k)
    y,ymeta = read_job(review,k)
    x0,y0 = json.loads(x),json.loads(y)
    assert x0["label"]==y0["label"]==k
    assert x0["case"]==y0["case"]
    assert x0["vector_hash"]==y0["vector_hash"]
    assert ymeta["sha256"]==expected[k]["sha256"]
    if y0["case"]["kind"]=="trial":
        del y0["result"]["quadrupoles"]
        t = y0["result"]["connected"]
    else:
        assert y0["case"]["kind"]=="reference"
        t = y0["result"]["probes"]
        if t:
            del t["Tdensity"]
    if t:
        assert "T" in t
        t["T"] = t.pop("Tpair")
    unchanged = json.dumps(y0,sort_keys=True,allow_nan=False).encode("ascii")+b"\x0a"
    assert unchanged==x
    out[k] = dict(original=xmeta["sha256"],current=ymeta["sha256"],
                  vectors=x0["vector_hash"],unaffected=sha(unchanged))
print(json.dumps(out,sort_keys=True))
"""


def run():
    verify("cs_check9")
    latest,_ = offline("cs9")
    path = HERE/"records/cs6.json"
    require(path.read_bytes()==git("cat-file","blob","HEAD:"+PREFIX+"records/cs6.json"))
    first = d.read(path)
    require(first["directory"]==PARENT+"/cs6")
    old = SCRATCH/"cs6"
    meta = d.read(old/"manifest.json")
    fresh = d.read(SCRATCH/"cs9"/"manifest.json")
    require(digest((old/"manifest.json").read_bytes())==first["manifest"])
    require(digest((old/"input.tar").read_bytes())==first["source_tar"])
    require(meta["commit"]==first["commit"] and meta["stage"]=="cs6")
    require(meta["git"].keys()==fresh["git"].keys() and len(meta["git"])==19)
    require(PREFIX+"plan.json" in meta["git"] and PREFIX+"plan.md" in meta["git"])
    plan = json.loads(git("cat-file","blob",first["commit"]+":"+PREFIX+"plan.json"))
    tasks = plan["stages"]["cs6"]["jobs"]
    require(tasks.keys()==meta["jobs"].keys() and plan["schema"]=="so3-control-plan/1")
    for name,h in meta["git"].items():
        require(digest(git("cat-file","blob",first["commit"]+":"+name))==h)
    d.check_tar(old/"sealed.tar",first,meta)
    require(meta["supervisor"]==fresh["supervisor"])
    require(set(meta["jobs"])==set(fresh["jobs"])==set(latest["jobs"])==set(first["jobs"]))
    require(len(first["jobs"])==4)
    with tarfile.open(old/"input.tar","r:") as z:
        for key,job in meta["jobs"].items():
            require(first["jobs"][key]["id"]!=latest["jobs"][key]["id"])
            other = fresh["jobs"][key]
            settings = tasks[key]
            source = plan["modules"][settings["cases"]["kind"]]
            expected = {NEW+Path(k).name:meta["git"][k] for k in source}
            require(len(expected)==len(source))
            expected[NEW+"cases.json"] = digest(encode(settings["cases"]))
            require(job["files"]==expected and job["inputs"]=={})
            for field in ("entry","minutes","mem_gib"):
                require(job[field]==settings[field])
            require(job.keys()==other.keys())
            for attribute,value in job.items():
                if attribute!="files":
                    require(value==other[attribute])
            require(job["files"].keys()==other["files"].keys())
            for name,h in job["files"].items():
                require(digest(z.extractfile("objects/"+h).read())==h)
                if other["files"][name]!=h:
                    require(Path(name).name in ("neutral.py","ladder.py","independent.py"))
    proof = d.read(HERE/"proofs/cs_check9.json")
    source = ("review="+repr(latest)+"\nfirst="+repr(first)+"\nexpected="+repr(proof["jobs"])+"\n"
              +REMOTE.split("raw, evidence = {}, {}")[0]+COMPARE)
    cmd = ("set -eu; cd "+latest["directory"]+"; ulimit -c 0; ulimit -v 1572864; "
           "timeout 90s nice -n 19 /usr/bin/python3 -B -I -S -")
    r = subprocess.run(["ssh",*d.SSH,d.TARGET,cmd],input=source.encode(),
                       timeout=110,capture_output=True,cwd=ROOT,check=True)
    pairs = json.loads(r.stdout)
    require(pairs.keys()==first["jobs"].keys())
    for name,x in pairs.items():
        require(x["original"]==x["unaffected"] and x["current"]==proof["jobs"][name]["sha256"])
    result = dict(unchanged=True,matched=pairs,manifests=[first["manifest"],latest["manifest"]])
    path = HERE/"proofs/quadrupoles.json"
    if not path.exists():
        d.write(path,result)
    require(d.read(path)==result)
    print("REPLAY PASSED",len(pairs),"SPECTRA AND VECTOR HASHES")


if __name__=="__main__":
    try:
        run()
    except BaseException:
        sys.exit("CONTROL REPLAY BLOCKED")
