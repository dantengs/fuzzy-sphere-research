"""Complete the operational proofs for the two legacy attestations and raw direct array IDs.

No MC or ED results are exported. Prior audits are verified as receipts only.
"""
from pathlib import Path
import json
import re
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import dispatch as d

REMOTE = r"""
import ast,io,json,sys,zipfile
from hashlib import sha256
from pathlib import Path
def sha(b):
    return sha256(b).hexdigest()

def read_job(stage,label):
    rec = records[stage]
    root = Path(rec["directory"])
    assert root == Path.cwd().parent/stage and root.resolve() == root
    m = (root/"manifest.json").read_bytes()
    assert sha(m) == rec["manifest"]
    doc = json.loads(m)
    assert rec["commit"] == doc["commit"] and doc["stage"] == stage
    job = doc["jobs"][label]
    r = rec["jobs"][label]
    assert r["state"] == "COMPLETED" and r["exit_code"] == "0:0"
    folder = root/"scratch"/"so3_blind"/label
    lock = (folder/"freeze.json").read_bytes()
    frozen = json.loads(lock)
    assert sha(lock) == r["freeze"] and frozen["manifest"] == rec["manifest"]
    assert frozen["job"] == job and frozen["stage"] == stage and frozen["label"] == label
    packet = engine.payload(folder,r["receipt"],r["freeze"])
    with zipfile.ZipFile(io.BytesIO(packet)) as z:
        engine.validate_outputs(z,job["expect"],str(r["id"]),r["node"],r["freeze"],
                                sha(engine.task_bytes(label,job)))
        files = {k:z.read("data/"+k) for k in job["expect"]}
        return job, files, dict(receipt=r["receipt"],runtime=sha(z.read("runtime.json")),
                                files={k:sha(v) for k,v in files.items()})

assert __debug__ and sys.flags.isolated and sys.flags.no_site
root = Path.cwd()
m = (root/"manifest.json").read_bytes()
assert sha(m) == anchor
for k,h in json.loads(m)["supervisor"].items():
    assert sha((root/k).read_bytes()) == h
sys.path.insert(0,str(root/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(anchor) == json.loads(m)
out = {n:{} for n in records}
for k in ("vmc","walk","af02","af04","ed"):
    first,src,x = read_job("prior1",k)
    second,rev,y = read_job("prior_attest1",k)
    assert set(src) == set(rev) == {"audit.json"}
    assert second["inputs"][k]["receipt"] == x["receipt"]
    a,b = json.loads(src["audit.json"]),json.loads(rev["audit.json"])
    assert a["label"] == b["label"] == k
    assert a["auditor"] == first["files"]["experiments/so3_mc/n12/prior.py"]
    assert a["stage"] == "done" and a["integrity"] == a["implementation"] == "PASS"
    assert a["status"] == "VERIFIED_WITHIN_SCOPE" and "private_failure" not in a
    assert b["verified"] is True and b["prior_audit"] == x["files"]["audit.json"]
    assert a["receipt"] == b["audited_receipt"] == first["inputs"][k]["receipt"]
    assert a["checks"] == b["coverage"] and len(a["checks"])==7
    if k != "ed":
        assert a["replayed_groups"] == a["archived_bitwise_groups"] == 128
    out["prior1"][k],out["prior_attest1"][k] = x,y
for k,seed in (("dmain",4122127301),("drep",4122127302)):
    first,src,x = read_job("direct1",k)
    second,rev,y = read_job("direct_review1",k)
    assert second["inputs"][k]["receipt"] == x["receipt"]
    a = json.loads(rev["audit.json"])
    assert a["raw_sha256"] == x["files"]["raw.npz"] and a["summary_sha256"] == x["files"]["summary.json"]
    assert a["validator_sha256"] == second["files"]["experiments/so3_mc/n12/direct_verify.py"]
    assert a["sources"] == {Path(p).name:h for p,h in first["files"].items()
                            if Path(p).name in ("direct.py","states.py","direct.json")}
    assert a["seeds"] == {f+str(l):[[seed,12,i,l,g] for g in range(64)]
                           for i,f in enumerate("fj") for l in (1,2)}
    for strata in a["sampled_portion"].values():
        for cell in strata.values():
            assert (cell["absolute"] > 0) == (cell["status"]=="OBSERVED")
    values = {}
    with zipfile.ZipFile(io.BytesIO(src["raw.npz"])) as z:
        for f,w,core in (("f",15,1),("j",6,24)):
            for l in range(3):
                head = f+str(l)
                shape = (64,1536) if l else (core,)
                kinds = [(head,"<f8",shape+(2,w)),(head+"keys","<i8",shape)]
                if l:
                    kinds.append((head+"p","<f8",shape))
                for key,dtype,axes in kinds:
                    buf = z.read(key+".npy")
                    assert buf[:8] == b"\x93NUMPY\x01\x00"
                    start = 10+int.from_bytes(buf[8:10],"little")
                    hdr = ast.literal_eval(buf[10:start].decode("ascii"))
                    assert hdr == dict(descr=dtype,shape=axes,fortran_order=False)
                    size = 8
                    for extent in axes:
                        size *= extent
                    assert len(buf)-start == size
                    values[key] = sha(memoryview(buf)[start:])
        assert len(z.namelist()) == len(values) == 16
    assert a["array_sha256"] == values
    x["arrays"] = values
    out["direct1"][k],out["direct_review1"][k] = x,y
print(json.dumps(out,sort_keys=True))
"""


def verify():
    stages = ("prior1","prior_attest1","direct1","direct_review1")
    recs = {k:d.read(HERE/"records"/(k+".json")) for k in stages}
    for k,r in recs.items():
        d.require(r["stage"]==k and r["directory"] == d.PARENT+"/"+k)
    cmd = ("set -eu; umask 077; cd "+d.PARENT+"/direct_join1; ulimit -c 0; "
           "ulimit -v 1572864; timeout 60s nice -n 19 /usr/bin/python3 -I -B -S -")
    anchor = d.read(HERE/"records"/"direct_join1.json")["manifest"]
    script = "records="+repr(recs)+"\nanchor="+repr(anchor)+"\n"+REMOTE
    proc = subprocess.run(["ssh",*d.SSH,d.TARGET,cmd],capture_output=True,check=True,
                          timeout=80,cwd=d.ROOT,input=script.encode())
    result = json.loads(proc.stdout)
    chain = d.read(HERE/"proof_chain.json")["direct"]
    d.require(set(result)==set(stages))
    for k,rows in result.items():
        d.require(set(rows)==set(recs[k]["jobs"]))
        for n,r in rows.items():
            d.require(set(r)==({"receipt","runtime","files","arrays"} if k=="direct1"
                               else {"receipt","runtime","files"}))
            d.require(r["receipt"] == recs[k]["jobs"][n]["receipt"])
            files = r["files"]
            if k == "direct1":
                d.require(files == {"raw.npz":chain["origin"][n]["raw"],
                                    "summary.json":chain["origin"][n]["summary"]})
                keys = {f+str(i)+s for f in "fj" for i in range(3)
                        for s in (("","keys","p") if i else ("","keys"))}
                d.require(set(r["arrays"]) == keys)
            else:
                d.require(set(files) == {"audit.json"})
                if k == "direct_review1":
                    d.require(files["audit.json"] == chain["reviews"][n]["proof"])
            d.require(all(re.fullmatch(d.HEX,h) for h in
                          [r["runtime"],*files.values(),*r.get("arrays",{}).values()]))
    return dict(script=d.sha(Path(__file__).read_bytes()),stages=result,verified=True)


if __name__=="__main__":
    try:
        result = verify()
        path = HERE/"extra_receipts.json"
        if path.exists():
            d.require(d.read(path)==result)
        else:
            d.write(path,result)
    except BaseException:
        sys.exit("SUPPLEMENTARY RECEIPT REVIEW BLOCKED")
    print("ADDITIONAL RECEIPTS VERIFIED")
