"""Checks shared by the live job and the independent standard-library reader."""
import math
from anchor import need,restricted,directions_budget

OBS=("energy","slope","L2")
TOL=1.e-9
DRIFT=5.e-5
LABEL=.01
EQUAL=1.e-8


def distance(a,b):
    need(len(a)==len(b)==2 and all(map(math.isfinite,(*a,*b))),"invalid doublet")
    return max(abs(x-y) for x,y in zip(a,b))


def transfer(old,g,observed):
    dg=g-old["g"]
    need(abs(dg-.001)<1.e-13 and observed["method"] in ("fixed_state_quotient","density_pass"),
         "incorrect transfer")
    predicted=dict(old,energy=[e+dg*s for e,s in zip(old["energy"],old["slope"])])
    errors={k:distance(predicted[k],observed[k]) for k in OBS}
    need(max(errors.values())<EQUAL,"parent readout changed")
    return errors


def first_tolerance(mode):
    return {"a":TOL,"b":TOL,"c":TOL,"d":TOL,"e":TOL,"x":1.e-7,"y":1.e-6,"z":1.e-6}[mode[0]]


def local(one,n,cap,direction,tol=TOL):
    cuts=one["records"]
    order=list(range(1,n))
    if direction=="left":
        order.reverse()
    need(one["direction"]==direction and [c["k"] for c in cuts]==order and one["cap"]==cap,
         "wrong sweep or missing cut")
    for c in cuts:
        need(c["method"]=="block2-olsen" and len(c["residual"])==2
             and all(0<=v<=tol for v in c["residual"]) and 0<=c["gram"]<=1.e-10
             and len(c["aux"])==2 and c["aux"][0]<c["aux"][1] and all(map(math.isfinite,c["aux"])),
             "bad local solve")


def status(row,aux,previous):
    for k in OBS:
        distance(row[k],row[k])
    error=distance([e+8*l for e,l in zip(row["energy"],row["L2"])],aux)
    need(error<EQUAL and row["energy"][0]<row["energy"][1],"wrong root pair")
    changes={k:distance(row[k],previous[k]) for k in OBS} if previous else {}
    labels=max(map(abs,row["L2"]))<LABEL
    stable=labels and bool(changes) and changes["energy"]<=DRIFT
    return dict(reconstruction=error,changes=changes,labels=labels,stable=stable)


def verify_limit(one,mode,index,full):
    target=directions_budget(mode,index,full)
    limits=[c["expansion"][side]["added"] for c in one["records"][1:-1]
            for side in ("left","right")]
    need(one["directions_budget"]==target and limits and all(type(x) is int and 0<=x<=target for x in limits)
         and max(limits)>0,"unexpected effective expansion")


def verify(data,history,spec,native):
    n=spec["N"]
    cfg=data["identity"]
    need(data["errors"]==transfer(spec["old"],spec["g"],data["transfer"]),"changed transfer errors")
    rows=data["rows"]
    need(len(rows) in (2,3) and len(history)==2*len(rows),"missing independent second round")
    last=None
    for i,row in enumerate(rows):
        for direction,one in zip(("right","left"),history[2*i:2*i+2]):
            tol=first_tolerance(cfg["mode"]) if not i else TOL
            need(cfg.get("first_tol",TOL)==first_tolerance(cfg["mode"]) and cfg["tol"]==TOL,
                 "unexpected tolerance schedule")
            local(one,n,cfg["cap"],direction,tol)
            if cfg["mode"].startswith(("c","d")):
                from pair_support import verify_support
                verify_support(one,restricted(cfg["mode"],2*i+int(direction=="left")))
            elif cfg["mode"].startswith("e"):
                verify_limit(one,cfg["mode"],2*i+int(direction=="left"),cfg["extra"])
        need(all(row[k]==x for k,x in status(row,history[2*i+1]["aux"],last).items())
             and row["sweeps"]==2*i+2 and row["tiles"]>0
             and row["native_rect"]==(4*(n-3) if native else 0)
             and row["stable"]==(i==len(rows)-1)
             and row["action"]==("finish" if row["stable"] else "repeat"),
             "stopping rule, labels or measurement mismatch")
        last=row
    if n<=8:
        need(max(distance(last[k],data["direct"][k]) for k in OBS)<EQUAL,"full chain mismatch")


def physical(first,second):
    a,b=first[0],second[0]
    one,two=a["identity"],b["identity"]
    mixed={one.get("mode","")[:1],two.get("mode","")[:1]}=={"a","z"}
    need((one["bundle"]!=two["bundle"])==mixed and all(one[k]==two[k] for k in
             ("parent","N","g","cap","job","threads","seed","init","extra","tol","budget")),
         "different tolerance inputs")
    return {name+"_"+k:distance(a["rows"][i][k],b["rows"][i][k])
            for name,i in (("first",0),("final",-1)) for k in OBS}


def compare(first,second):
    a,x=first
    b,y=second
    need(len(a["rows"])==len(b["rows"]) and len(x)==len(y),"different stopping rounds")
    differences={k:distance(a["transfer"][k],b["transfer"][k]) for k in OBS}
    for old,new in zip(a["rows"],b["rows"]):
        need(all(old[k]==new[k] for k in ("tiles","batches","large","sweeps","action")),
             "projection or iteration count changed")
        for k in OBS:
            differences[k]=max(differences[k],distance(old[k],new[k]))
    for old,new in zip(x,y):
        for l,r in zip(old["records"],new["records"]):
            need(all(l[k]==r[k] for k in ("k","size","npaths","napply","method","iterations")),
                 "local work changed")
            for k in ("aux","loss","residual"):
                if k!="loss" or k in l or k in r:
                    differences[k]=max(differences.get(k,0.),distance(l[k],r[k]))
    need(max(differences.values())<EQUAL,"changed physical path")
    return differences
