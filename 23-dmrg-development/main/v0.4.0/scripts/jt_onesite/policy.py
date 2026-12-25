"""Frozen DMRG parents, physical comparisons and order for the AB single-root test."""
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = HERE.parents[1]/"results_cluster"
PROOFS = BASE/"jt_onesite"
WARM = HERE.parent/"spin5_t_warm"
sys.path.insert(0,str(WARM))
from design import G,LIMIT,MATCH,NODE,TOL,digest,need,read,save


INDEX = HERE/"parents.json"
OLD = Path("/work/example/dqcp_dmrg/v0.4.0")
MEM = {6:12,8:20,10:48}
ROLES = {"j":([2,0,2],0.,2.,3.),"t":([0,0,4],8.,6.,0.)}
CAP = {6:(1200,384),8:(2048,2000),10:(6000,6000)}
CROSS = dict(E=1e-5,slope=5e-5,L2=2e-4,C2=5e-5)
MODES = ("22","12")
PHASES = ("first","strict","check")
REFS = {6:"calibration_n6/raw/hi/pilot",10:"calibration_n10/dmrg/hi"}


GROUPS = {"onesite":MODES,"both":("22a","22r","22k"),
          "s1":("22a","22r"),"s2":("22a","22k"),"combined":("22a","22r")}


def order(n,group="onesite"):
    need(n in G and group in GROUPS,"unknown warm trial")
    a,b = ("j","t") if n!=8 else ("t","j")
    modes = GROUPS[group]
    return [a+mode for mode in modes]+[b+mode for mode in reversed(modes)]


def settings(parent_cfg,mode,index):
    """Only the first return may depart from the selected strict control."""
    need(index in (0,1) and mode in MODES+GROUPS["both"],"unknown update")
    cfg = dict(parent_cfg)
    if mode in MODES:
        if index:
            cfg["threshold"] = 1e-18
    else:
        cfg["threshold"] = 1e-10 if index==0 and mode=="22r" else 1e-14
        cfg["keep_one"] = not (index==0 and mode=="22k")
    return cfg


def current(n):
    if n==8:
        root = PROOFS/"parents/j8"
        run,proof = root/"44637/solve.json",root/"44667/check.json"
        cp = root/"44637/checkpoints"
        path,generation = "spin5j-1223/runs/44637",1
    else:
        root = BASE/("n10_jt/N10-current" if n==10 else "calibration_n6/raw/confirm/N6-current")
        run,proof = root/"result.json",root/"checked.json"
        path = "n10-jt-01/N10-current" if n==10 else "calibration-n6-01/confirm/N6-current"
        cp = (root if n==10 else PROOFS/"parents/j6")/"checkpoints"
        generation = 5 if n==10 else 3
    gen = cp/("generation_%08d"%generation)
    sha = digest(gen/"manifest.json")
    meta,chk,manifest = map(read,(run,proof,gen/"manifest.json"))
    i,val = meta["identity"],chk["measured"]
    need(i==chk["identity"]==manifest["identity"] and i["sector"]==ROLES["j"][0] and
         manifest["state"]["dot"]==2 and manifest["state"]["nroots"]==1 and
         sha==(gen/"COMPLETE").read_text("ascii"),"J parent artifact")
    prev = dict(E=val["H"],L2=val["L2"],C2=val["C2"])
    sources = [run,proof,gen/"manifest.json"]
    if n==8:
        need(i["method"]=="ab" and i["nroots"]==1 and i["N"]==n and
             meta["history"]==manifest["progress"]["history"] and chk["measured_by"]=="44667",
             "J8 metadata")
        cfg = dict(keep_one=True,threshold=i["tol"]**2,lowmem_noise=True,subspace=i["space"])
        job,cap,g,seed = i["job"],i["caps"][-1],i["g"],i["seed"]
        prev["slope"] = val["slope"]
    else:
        need(i["target"]=="current" and i["C2_penalty"]==0 and i["config"]["N"]==n and
             meta["records"]==manifest["progress"]["records"],"J6/J10 metadata")
        cfg0 = i["config"]
        cfg = {k:cfg0[k] for k in ("keep_one","threshold","lowmem_noise","subspace")}
        job,cap,g,seed = chk["job"],cfg0["dims"][-1],cfg0["g"],cfg0["seed"]
        if n==6:
            src = root.parent/"pilot/current.json"
            v = read(src)
            need(v["passed"] and v["g"]==g and v["job"]==job and
                 abs(v["energy"][0]-prev["E"])<TOL,"wrong J6 response")
            prev["slope"] = v["slope"][0]
            sources.append(src)
    return dict(job=job,path=path,source=i["source"],result=run.name,result_sha=digest(run),
                generation=generation,manifest=sha,cp="checkpoints",previous=prev,g=g,M=cap,
                seed=seed,cfg=cfg,sources={p.relative_to(BASE).as_posix():digest(p) for p in sources})


def stress(n):
    from design import frozen
    prior = frozen(BASE/"spin5_t")[str(n)]["ab"]
    need(prior==read(WARM/"parents.json")[str(n)]["ab"],"changed T parent")
    path = "spin5-t-1223/"+prior["path"]
    run = BASE/"spin5_t"/prior["path"]/"result.json"
    meta = read(run)
    i,last = meta["identity"],meta["rows"][-1]
    return dict(job=prior["job"],path=path,source=i["source"],result=run.name,
                result_sha=prior["result_sha"],generation=prior["generation"],cp="cp",
                manifest=prior["manifest"],previous={k:last[k] for k in LIMIT},g=i["g"],
                M=last["M"],seed=i["seed"],cfg=i["config"],
                sources={p[0]:p[1] for p in ((run.relative_to(BASE).as_posix(),digest(run)),
                         ("spin5_t/"+prior["check"],prior["check_sha"]))})


def parents():
    result = {}
    for n in G:
        result[str(n)] = row = {"j":current(n),"t":stress(n)}
        for k,(role,entry) in enumerate(row.items()):
            need(CAP[n][k]==entry["M"] and entry["cfg"]["keep_one"] and
                 0<abs(entry["g"]-G[n])<.001,"wrong parent schedule")
    return result


def parent(n,role):
    p = read(INDEX)[str(n)][role]
    root = OLD/p["path"]
    cp = root/p["cp"]
    gen = cp/("generation_%08d"%p["generation"])
    need(digest(gen/"manifest.json")==p["manifest"]==(gen/"COMPLETE").read_text("ascii")
         and digest(root/p["result"])==p["result_sha"] and
         max(cp.glob("generation_*"))==gen,"changed generation")
    m = read(gen/"manifest.json")
    old = read(root/p["result"])
    ident = old["identity"]
    need(m["identity"]==ident and ident["sector"]==ROLES[role][0] and
         ident["source"]==p["source"] and m["state"]["dot"]==2 and
         m["state"]["nroots"]==1,"wrong identity")
    return p,cp,m


def transfer(p,row,g):
    expected = dict(p["previous"])
    expected["E"] += (g-p["g"])*expected.get("slope",row["slope"])
    delta = {k:row[k]-v for k,v in expected.items()}
    need(abs(row["norm"]-1)<TOL and all(abs(v)<TOL for v in delta.values()),
         "changed fixed state at new g")
    return delta


def diff(a,b,limits=LIMIT):
    return {k:a[k]-b[k] for k in limits}


def close(delta,limits):
    return all(abs(delta[k])<=v for k,v in limits.items())


def labels(role,row):
    _,_,l,c = ROLES[role]
    return abs(row["L2"]-l)<=.002 and abs(row["C2"]-c)<=.0002


def response(j,t):
    return dict(F=2*t["E"]-3*j["E"],dF=2*t["slope"]-3*j["slope"])


if __name__=="__main__":
    p = parents()
    if not INDEX.exists():
        save(INDEX,p)
    need(read(INDEX)==p,"changed parents")
    for n,r in p.items():
        print(n,[(x["job"],x["g"],x["M"]) for x in r.values()])
