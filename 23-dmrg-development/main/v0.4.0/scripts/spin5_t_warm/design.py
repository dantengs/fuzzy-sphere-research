"""T-only warm-start identities and fixed pre-run tests. No numerical libraries."""
from hashlib import sha256
import json
from pathlib import Path


NODE = "example-node-384-2"
OLD = Path("/work/example/dqcp_dmrg/v0.4.0/spin5-t-1223")
HERE = Path(__file__).resolve().parent
G = {6:0.862,8:0.891,10:0.9441}
CHECKS = {6:(44685,44686),8:(44688,44689),10:(44704,44705)}
METHODS = ("ab","spin")
LIMIT = dict(E=5e-5,slope=2e-4,L2=5e-4,C2=1e-4)
MATCH = dict(E=2e-4,slope=5e-4)
TOL = 1e-8


def need(ok,msg):
    if not ok:
        raise ValueError(msg)


def read(p):
    return json.loads(Path(p).read_bytes())


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def save(path,obj):
    with Path(path).open("x",encoding="utf8",newline="\n") as f:
        json.dump(obj,f,indent=1,allow_nan=False)
        f.write("\n")


def frozen(root):
    """Identify each public parent by its earlier independent same-state check."""
    out = {}
    for n,pair in CHECKS.items():
        out[str(n)] = {}
        for method,job in zip(METHODS,pair):
            case = f"checks-0{2 if n==10 else 1}/trial-{job}/check.json"
            chk = read(root/case)
            path = f"{chk['source']}/trial-{chk['input_job']}"
            loc = root/path
            result = read(loc/"result.json")
            who = result["identity"]
            need(chk["N"]==who["N"]==n and chk["method"]==who["settings"]["algo"]==method
                 and chk["generation"]==len(result["rows"]) and chk["round"]==result["rows"][-1]
                 and max(map(abs,chk["difference"].values()))<TOL,"wrong historical verification")
            need(digest(loc.parent/"inputs.sha256")==who["source"],"parent source")
            out[str(n)][method] = dict(path=path,job=chk["input_job"],g=who["g"],
                check=case,check_sha=digest(root/case),result_sha=digest(loc/"result.json"),
                source=who["source"],generation=chk["generation"],manifest=chk["manifest"])
    return out


def parent(n,method,base=OLD):
    seal = read(HERE/"parents.json")[str(n)][method]
    folder = base/seal["path"]
    path = folder/"cp"/("generation_%08d"%seal["generation"])
    need(digest(folder/"result.json")==seal["result_sha"] and
         digest(base/seal["check"])==seal["check_sha"] and
         digest(folder.parent/"inputs.sha256")==seal["source"] and
         digest(path/"manifest.json")==seal["manifest"]==(path/"COMPLETE").read_text("ascii"),
         "sealed parent metadata changed")
    meta = read(folder/"result.json")
    prior = meta["identity"]
    last = meta["rows"][-1]
    cfg = prior["settings"]
    need(prior["N"]==cfg["N"]==n and prior["sector"]==[0,0,4] and prior["nroots"]==1
         and prior["g"]==seal["g"]!=G[n] and prior["source"]==seal["source"]
         and cfg["algo"]==method and last["M"]==cfg["caps"][-1]
         and prior["penalty_C2"]==(0. if method=="spin" else 8.),"invalid parent")
    if method=="spin":
        need(prior["single"]==[0,0,0,-4] and cfg["center"]=="after-cold" and cfg["extra"]>0,
             "invalid singlet")
    else:
        need(not prior["config"]["full_fci"] and prior["config"]["keep_one"],"wrong AB settings")
    return folder,meta,seal


def transfer(prior,old_g,measured,g):
    expected = {k:prior[k] for k in LIMIT}
    expected["E"] += (g-old_g)*prior["slope"]
    diff = {k:measured[k]-v for k,v in expected.items()}
    need(0<abs(g-old_g)<0.001 and abs(measured["norm"]-1)<TOL
         and all(abs(v)<TOL for v in diff.values()),"physical state changed on import")
    return dict(measured=measured,expected=expected,difference=diff)


def pair_test(data,refs=()):
    """Judge two repeated-round responses and any independent same-point DMRG record."""
    verdict = {}
    rows = {}
    for method in METHODS:
        first,last = data[method]["rows"]
        rows[method] = last
        verdict[method+"_labels"] = abs(last["L2"]-6)<=.002 and abs(last["C2"])<=.0002
        verdict[method+"_drift"] = all(abs(last[k]-first[k])<=v for k,v in LIMIT.items())
    for name,a,b in [("cross",rows["ab"],rows["spin"])]+[
            (method+"_old",rows[method],ref) for method in METHODS for ref in refs]:
        verdict[name] = all(abs(a[k]-b[k])<=v for k,v in MATCH.items())
    return verdict


if __name__=="__main__":
    index = frozen(HERE.parents[1]/"results_cluster/spin5_t")
    path = HERE/"parents.json"
    if not path.exists():
        save(path,index)
    need(index==read(path),"changed frozen parents")
    print("verified",len(index)*len(METHODS),"public T checkpoint identities")
