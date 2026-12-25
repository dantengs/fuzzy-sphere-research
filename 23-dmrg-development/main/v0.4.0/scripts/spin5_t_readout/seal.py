"""Freeze the exact input generations independently of their old measured values."""
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = HERE.parents[1]/"results_cluster"
WARM = HERE.parent/"spin5_t_warm"
sys.path.insert(0,str(WARM))
from design import G,METHODS,NODE,TOL,digest,need,read,save


INDEX = HERE/"endpoints.json"
REMOTE = Path("/work/example/dqcp_dmrg/spin5-t-warm-1223")
EXPECTED = {"44752":6,"44753":8,"44754":10,"44759":10}
PEAK = {6:.50,8:2.,10:12.}
OBS = ("H","P","L2","C2")


def seal():
    """Build deployment metadata from locally archived, independent validation receipts."""
    from cluster import files_of,hashdata
    from review import PROOFS,compare_repeats,review
    out = {}
    rows = []
    for path in sorted(PROOFS.glob("transfer*.tar.gz")):
        record = review(path)
        rows.append(record)
        archive = files_of(path.read_bytes())
        rev,job = record["revision"],record["job"]
        need(all(record["tests"].values()) and EXPECTED[job]==rev["N"],"unqualified sample")
        item = dict(N=rev["N"],g=rev["g"],tag=rev["tag"],job=job,order=record["order"],
                    revision=rev["sha"],source=hashdata(archive["inputs.sha256"]),
                    receipt=record["receipt_sha256"])
        for method in METHODS:
            base = "warm/"+method+"/"
            item[method] = dict(result=hashdata(archive[base+"result.json"]),
                                check=hashdata(archive[base+"check.json"]),
                                manifest=record[method]["rounds"][-1]["manifest"])
        out[job] = item
    compare_repeats(rows)
    need(set(out)==set(EXPECTED),"missing parent")
    return out


def load(job,method):
    item = read(INDEX)[job]
    base = REMOTE/item["tag"]
    folder = base/"warm"/method
    proof = item[method]
    gen = folder/"checkpoints/generation_00000002"
    need(digest(base/"inputs.sha256")==item["source"] and
         digest(folder/"result.json")==proof["result"] and digest(folder/"check.json")==proof["check"]
         and digest(gen/"manifest.json")==proof["manifest"]==(gen/"COMPLETE").read_text("ascii"),
         "changed source or generation")
    meta = read(folder/"result.json")
    i = meta["identity"]
    n = EXPECTED[job]
    need(i["source"]==item["source"] and i["revision"]==item["revision"]
         and i["job"]==item["job"]==job and i["N"]==item["N"]==n and i["g"]==item["g"]==G[n]
         and i["sector"]==[0,0,4] and i["nroots"]==1 and i["settings"]["algo"]==method
         and len(meta["rows"])==2 and meta["rows"][-1]["manifest"]==proof["manifest"],
         "wrong T identity")
    return folder,meta,item


if __name__=="__main__":
    frozen = seal()
    if not INDEX.exists():
        save(INDEX,frozen)
    need(frozen==read(INDEX),"frozen evidence changed")
    print("Verified",len(frozen)*len(METHODS),"original checkpoints")
