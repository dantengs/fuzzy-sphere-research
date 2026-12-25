"""Read-only identities of two open parents and their public target plans."""
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PROOFS = HERE.parents[1]/"results_cluster/jt_repeat14"
sys.path.insert(0,str(HERE.parent/"jt_onesite"))
from policy import ROLES,INDEX,need,read,digest,save,transfer,G

BASE = Path("/work/example/dqcp_dmrg/v0.4.0/calibration-n14-01")
CLUSTER = "/work/example/dqcp_dmrg/jt-repeat14-1223"
PLAN = {"j":("priorj","probehj","current","44581","54de1c034b268fe46d4560c14fdcb05ade609d49be9898a270c630c181a95ba5"),
        "t":("retryt","probeht","stress","44588","af63b14e4e1da2135242cf704b6613ff039320924a989629ada6a147602a84b4")}
NODES = {"j":"example-node-384-2","t":"example-node-384-3","six":"example-node-384-2"}
ORDERS = {"j":("ja","jb"),"t":("tb","ta"),"six":("ja","jb","tb","ta")}
TARGET = 1.081747608217717
G0 = 1.090370622536859
M = 16000
THREADS = 32
LIMIT = 5e-5


def frozen(role,base):
    tag,phase,channel,job,sha = PLAN[role]
    path = base/tag/"plan.json"
    p = read(path)
    cfg = p["settings"]
    root = base/phase/channel
    result = read(root/"result.json")
    cp = root/"checkpoints"
    gen = cp/"generation_00000001"
    meta = read(gen/"manifest.json")
    old = result["rows"][-1]
    ident = result["identity"]
    need(digest(path)==sha and p["parent"]==phase and p["name"]==tag and p["N"]==14 and
         p["g"]==TARGET and p["caps"][channel]==[M] and cfg["adaptive_ceiling"]==M and
         cfg["threads"]==THREADS and cfg["stack_gib"]==160 and cfg["threshold"]==1e-14 and
         cfg["subspace"]==16 and cfg["later_noise"]==1e-7 and cfg["keep_one"],"different plan")
    need(digest(root/"result.json")==p["parent_hashes"][channel] and
         result["manifest"]==digest(gen/"manifest.json")==(gen/"COMPLETE").read_text("ascii")
         and list(cp.glob("generation_*"))==[gen] and
         meta["identity"]==ident and meta["progress"]["rows"]==result["rows"] and
         ident["seed"]==cfg["seed"]+(101 if role=="j" else 102) and ident["job"]==job
         and ident["source"]==p["source"] and ident["role"]==channel and ident["N"]==14 and
         ident["g"]==old["g"]==G0 and old["M"]==8000 and ident["M"]==[8000] and
         ident["sector"]==ROLES[role][0] and ident["penalty"]==ROLES[role][1] and
         meta["state"]["nroots"]==1 and meta["state"]["dot"]==2,"wrong parent")
    prev = dict(E=old["energy"][0],slope=old["slope"][0],L2=old["L2"][0],C2=old["C2"][0])
    return dict(job=job,source=p["source"],plan=sha,parent_result=p["parent_hashes"][channel],
                manifest=result["manifest"],g=G0,previous=prev,seed=ident["seed"],cfg=cfg,
                M=8000,target_M=M,target_g=TARGET),cp,meta


def old_state(role,session):
    if session=="six":
        from policy import parent
        a,cp,meta = parent(6,role)
        b = frozen(role,PROOFS/"parents")[0]
        cfg = dict(b["cfg"],N=6,g=G[6],stack_gib=2,adaptive_ceiling=2*a["M"])
        return dict(a,target_M=2*a["M"],target_g=G[6],cfg=cfg),cp,meta
    need(role==session and role in PLAN,"wrong channel")
    real = frozen(role,BASE)
    need(real[0]==frozen(role,PROOFS/"parents")[0],"different archived copy")
    return real


def state_gate(role,row,prev):
    _,_,l,c = ROLES[role]
    comparable = bool(prev and row["dot"]==prev["dot"]==2 and row["M"]==prev["M"])
    drift = abs(row["E"]-prev["E"]) if comparable else None
    labels = abs(row["L2"]-l)<.01 and abs(row["C2"]-c)<.01
    return dict(drift=drift,labels=labels,stable=bool(comparable and drift<=LIMIT and labels))


def check_initial(p,measured):
    if p["target_g"]==TARGET:
        expected = dict(p["previous"])
        expected["E"] += (TARGET-p["g"])*expected["slope"]
        delta = {k:measured[k]-v for k,v in expected.items()}
        need(abs(measured["norm"]-1)<1e-8 and all(abs(d)<1e-8 for d in delta.values()),
             "changed state at new point")
        return delta
    return transfer(p,measured,p["target_g"])


if __name__=="__main__":
    for role in PLAN:
        print(role,frozen(role,PROOFS/"parents")[0]["manifest"])
