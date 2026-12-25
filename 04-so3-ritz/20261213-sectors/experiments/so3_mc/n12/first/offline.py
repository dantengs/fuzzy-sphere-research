"""Offline freeze and archive checks for first-layer runs, without decryption."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from offline_check import (anchor, archive, blob, check_sidecars, committed, compatible_states,
                           decode, encode, git, input_link, metadata, need, sha, tree, worker_pin,
                           LIB, MC, N12, PACKAGES, ROOT, SCALE)

BASE = "1d28934941fddd16ebf40869f2861412fdd4084b"
TRIAL = N12+"first/"
REMOTE = "/nfs/work/researcher/dqcp_so3_n12_first_20261213.1NUsTUJl"


def inspect(size,head,used):
    labels = ["first3","first4"] if size == "small" else ["first12"]
    parent = None
    proof = decode(committed(head,TRIAL+"proofs/"+size+".json"))
    need(proof["verified"] is True and set(proof["pairs"]) == set(labels))
    need(proof["verifier"] == sha(committed(head,TRIAL+"proof.py")))
    need(set(proof["numerical_sources"]) == {N12+"direct.py",N12+"direct.json",MC+"states.py",
          TRIAL+"first_sum.py",TRIAL+"first_verify.py",TRIAL+"protocol.md"})
    need(len(set(proof["checks"])) == len(proof["checks"]) == 16)
    need(set(proof["records"]) == {"first_"+size+"1","first_"+size+"_review1"})
    for k in labels:
        p = proof["pairs"][k]
        need(set(p)=={"source","review","raw","summary","audit","arrays"})
        need(set(p["arrays"]) == {f+t+".npy" for f in "fj" for t in ("rows","keys","peers","sizes")})
        for h in (p["raw"],p["summary"],p["audit"],*p["arrays"].values()):
            need(len(h)==64 and all(c in "0123456789abcdef" for c in h))
    for rev in (False,True):
        stage = "first_"+size+("_review" if rev else "")+"1"
        folder = ROOT/"scratch"/"so3_first"/stage
        need(folder.resolve(strict=True)==folder)
        path = TRIAL+"records/"+stage+".json"
        data = committed(head,path)
        need(metadata(ROOT/path)==data and sha(data)==proof["records"][stage])
        r = decode(data)
        commit = r["commit"]
        need(r["stage"] == stage and r["directory"] == REMOTE+"/"+stage)
        git("merge-base","--is-ancestor",BASE,commit)
        git("merge-base","--is-ancestor",commit,head)
        b = metadata(folder/"manifest.json")
        doc = decode(b)
        need(encode(doc)==b and sha(b)==r["manifest"] and doc["base"]==BASE)
        need(doc["commit"]==commit and doc["stage"]==stage and doc["format"]=="so3-cluster/1")
        ids,pins = check_sidecars(folder,r,labels)
        need(not used.intersection(ids.values()))
        used.update(ids.values())
        originals = {p:blob(oid) for p,oid in tree(commit,set(doc["git"])).items()}
        need({p:sha(x) for p,x in originals.items()}==doc["git"])
        need(all(doc["git"][k] == h for k,h in proof["numerical_sources"].items()))
        for k,v in originals.items():
            if not k.startswith(TRIAL):
                need(committed(BASE,k) == v)
        worker = worker_pin(originals[N12+"engine.py"])
        need(doc["supervisor"] == {p:sha(originals[p]) for p in
                                  (MC+"blind.py",N12+"engine.py",N12+"batch.sh")})
        entry = "first_verify" if rev else "first_sum"
        files = {N12+"direct.json":originals[N12+"direct.json"],
                 N12+entry+".py":originals[TRIAL+entry+".py"]}
        if not rev:
            files.update({MC+"states.py":compatible_states(originals[MC+"states.py"]),
                          N12+"direct.py":originals[N12+"direct.py"],
                          LIB+"__init__.py":b"",LIB+"native.py":originals[SCALE+"native.py"]})
        need(set(doc["jobs"])==set(labels))
        for k in labels:
            task = dict(entry=entry,scope="review" if rev else "solver",reference=False,
                        files={p:sha(v) for p,v in files.items()},
                        inputs={k:input_link(parent,k)} if rev else {},
                        interface="single" if rev else "none",minutes=12 if rev else 10,
                        mem_gib=6 if rev else 4,nodes=None,
                        expect=["audit.json"] if rev else ["raw.npz","summary.json"])
            need(task==doc["jobs"][k])
            lock = dict(format="so3-n12/1",label=k,commit=commit,stage=stage,manifest=r["manifest"],
                        job=task,worker=worker,python="3.9.25",packages=PACKAGES)
            need(sha(encode(lock)) == pins[k])
        inputs = dict(doc["supervisor"])
        inputs["manifest.json"] = sha(b)
        inputs.update({"objects/"+sha(v):sha(v) for v in files.values()})
        need(archive(folder/"input.tar",r["source_tar"],set(inputs)) == inputs)
        names = {"manifest.json","submitted.ids","tested.json"}
        for k in labels:
            names.update("scratch/so3_blind/"+k+"/"+p for p in
                         ("freeze.json","receipt.json","sealed.bin","VERIFIED"))
        sealed = archive(folder/"sealed.tar",r["archive"],names)
        need(sealed["manifest.json"]==sha(b) and sealed["tested.json"]==sha(encode(pins)))
        need(sealed["submitted.ids"]==sha("".join(k+" "+ids[k]+"\n" for k in sorted(ids)).encode()))
        for k in labels:
            prefix = "scratch/so3_blind/"+k+"/"
            receipt = sha(encode(dict(status="SEALED",freeze=pins[k],artifact=sealed[prefix+"sealed.bin"])))
            need(sealed[prefix+"freeze.json"]==pins[k] and sealed[prefix+"receipt.json"]==receipt)
            need(sealed[prefix+"VERIFIED"] == sha((receipt+"\n").encode()))
            need(receipt == r["jobs"][k]["receipt"] == proof["pairs"][k]["review" if rev else "source"]["receipt"])
        parent = r


if __name__ == "__main__":
    try:
        need(sys.flags.isolated and sys.dont_write_bytecode and __debug__)
        need(sys.argv[1:] in (["small"],["all"]))
        head = anchor()
        used = set()
        inspect("small",head,used)
        if sys.argv[1] == "all":
            inspect("large",head,used)
    except BaseException:
        sys.exit("FIRST ARCHIVE BLOCKED")
    print("FIRST ARCHIVE VERIFIED",len(used),"JOBS")
