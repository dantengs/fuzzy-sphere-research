"""Full energy dipole and local contact checks on already sealed trial vectors.

No reference eigenvectors or spectral input. The labels, energies and connected
amplitude are re-evaluated with two independent matrix-free operator kernels.
"""
from hashlib import sha256
from math import isfinite, sqrt
import json
from pathlib import Path
import numpy as np
from neutral import Shell
from independent import Check

LABELS = {"0":(0,0,1),"S":(0,0,1),"J":(2,3,-1),"T":(6,0,1),
          "x":(2,0,-1),"y":(2,0,-1)}
CUTOFF = 1.e-12


def need(x):
    if not x:
        raise ValueError("diagnostic check")


def norm(x):
    y = float(np.linalg.norm(x))
    need(isfinite(y))
    return y


def dot(x,y):
    t = float(x@y)
    need(isfinite(t))
    return t


def compare(x,y):
    error = norm(np.asarray(x)-np.asarray(y))
    need(error<=1.e-9*max(1.,norm(x),norm(y)))
    return error


def recalculate(obj,v,E,channel):
    """Return intermediate vectors, with all operators applied to 1-D states."""
    def actions(u):
        if channel=="positive":
            return obj.squared(obj.angular,u),obj.squared(obj.spin,u),u[obj.parity]
        return tuple(obj.actions(u))

    def defects(key,u):
        images = actions(u)
        need(len(images)==3 and u.ndim==1)
        return [norm(y-t*u) for y,t in zip(images,LABELS[key])]

    h = {k:obj.h(u) for k,u in v.items()}
    residual = {k:h[k]-E[k]*u for k,u in v.items()}
    qn = {k:defects(k,u) for k,u in v.items()}
    image = {"x":obj.dipole(v["S"]),"y":obj.dipole(v["0"])}
    x = image["x"]
    length = {k:norm(w) for k,w in image.items()}
    for k,u in image.items():
        if length[k]>CUTOFF:
            qn[k] = defects(k,u/length[k])

    ground = v["0"]
    t = obj.potential(ground) if channel=="positive" else obj.probe(ground,"S")
    t = t-ground*(dot(ground,t)/dot(ground,ground))
    m = abs(dot(v["S"],t))
    strength = norm(t)

    # Unnormalised raw vectors, even if x is too small for moment ratios.
    b = obj.dipole(residual["S"])
    u = obj.h(x)-E["S"]*x
    comm = obj.h(x)-obj.dipole(h["S"])
    compare(u-b,comm)
    moments = dict(xx=dot(x,x),xu=dot(x,u),uu=dot(u,u),bb=dot(b,b),
                   cc=dot(comm,comm),xc=dot(x,comm),ub=dot(u,b),xb=dot(x,b))
    num = dict(amplitude=m,norm=strength,weight=(m/strength)**2 if strength>CUTOFF else None,
               labels=qn,energy={k:dot(v[k],d) for k,d in h.items()},
               errors={k:norm(t) for k,t in residual.items()},length=length,moments=moments,
               response=None)
    normalized = {}
    for k,w in image.items():
        if length[k]>CUTOFF:
            normalized[k]=w/length[k]
    if length["x"]>CUTOFF:
        scale = length["x"]
        psi = x/scale
        z = obj.h(psi)-E["S"]*psi
        normalized["z"]=z
        compare(u,scale*z)
        a = dot(psi,z)
        width = norm(z-a*psi)
        response = dict(mean=a,width=width,vacuum_ratio=length["y"]/scale)
        for k,d in (("J",2),("T",3)):
            omega = (E[k]-E["0"])/d
            response[k] = None
            if omega>0.:
                eta = norm(z-omega*psi)/(2*omega)
                epsilon = norm(b)/(2*omega*scale)
                other = norm(comm-omega*x)/(2*omega*scale)
                compare((2*omega*eta)**2,(a-omega)**2+width**2)
                need(abs(eta-other)<=epsilon+1.e-9*max(1.,eta,other))
                response[k] = dict(omega=omega,eta=eta,epsilon=epsilon,commutator=other)
        num["response"]=response
    vectors = dict(h,**image,b=b,u=u,comm=comm,t=t)
    return num,vectors,normalized


def assess(n,doc,states):
    archive = states/"states.npz"
    need(doc["vector_hash"]==sha256(archive.read_bytes()).hexdigest())
    trial = doc["result"]
    a,c = Shell(n),Check(n)
    with np.load(archive,allow_pickle=False) as z:
        need(np.array_equal(c.basis,z["basis"]) and np.array_equal(c.basis,a.states))
        v = {k:z[k][:,0] for k in ("J","T")}
        v.update({"0":z["S"][:,0],"S":z["S"][:,1]})
    need(trial["n"]==n and trial["dim"]==len(c.basis))
    need(all(y.dtype==np.float64 and y.shape==(len(c.basis),) and np.isfinite(y).all()
             for y in v.values()))
    m = np.column_stack(list(v.values()))
    need(norm(m.T@m-np.eye(4))<1.e-9)
    E,H = {},{}
    for k in v:
        key = "S" if k=="0" else k
        row = trial["paths"][key][-1]
        need(row["depth"]==64)
        E[k],H[k] = [row[name][int(k=="S")] for name in ("roots","H")]
    raw,p,pn = recalculate(a,v,E,"positive")
    alt,q,qn = recalculate(c,v,E,"density")
    discrepancies = {k:compare(p[k],q[k]) for k in p}
    errors = []
    for name in ("x","y","t"):
        lo,hi = sorted((norm(p[name]),norm(q[name])))
        if lo<=CUTOFF<hi or (hi>=CUTOFF and discrepancies[name]>1.e-8*hi):
            errors.append(name+"_SENSITIVE")
    unit_diff={}
    for name in sorted(pn.keys() & qn.keys()):
        left,right=pn[name],qn[name]
        diff=norm(left-right)
        size=max(1.,norm(left),norm(right))
        unit_diff[name]=dict(difference=diff,scale=size)
        if diff>1.e-9*size:
            errors.append(("x" if name=="z" else name)+"_SENSITIVE")
    for k,label in LABELS.items():
        for r in (raw,alt):
            if k in r["labels"] and max(r["labels"][k])>=1.e-8:
                errors.append(k+"_LABEL")
        if k in v:
            for r in (raw,alt):
                compare(r["energy"][k],E[k])
                compare(r["errors"][k],H[k])
                if r["errors"][k]>=1.e-8:
                    errors.append(k+"_RESIDUAL")
    ca = trial["connected"]["S"]
    for r in (raw,alt):
        compare(r["norm"],ca["norm"])
        if ca["weights"] is not None:
            compare(r["amplitude"],ca["norm"]*sqrt(ca["weights"][1]))
            if r["weight"] is None or abs(r["weight"]-ca["weights"][1])>1.e-9:
                errors.append("t_SENSITIVE")
        elif r["weight"] is not None:
            errors.append("t_SENSITIVE")
    w1,w2 = raw["weight"],alt["weight"]
    if (w1 is None)!=(w2 is None) or (w1 is not None and abs(w1-w2)>1.e-9):
        errors.append("t_SENSITIVE")
    compare(raw["amplitude"],alt["amplitude"])
    if min(raw["amplitude"],alt["amplitude"])<=CUTOFF:
        errors.append("AMPLITUDE_MISSING")
        if max(raw["amplitude"],alt["amplitude"])>CUTOFF:
            errors.append("AMPLITUDE_SENSITIVE")
    elif abs(raw["amplitude"]-alt["amplitude"])>1.e-8*max(raw["amplitude"],alt["amplitude"]):
        errors.append("AMPLITUDE_SENSITIVE")
    for key in ("x","y"):
        compare(raw["length"][key],alt["length"][key])
    if min(r["length"]["x"] for r in (raw,alt))<=CUTOFF:
        errors.append("DIPOLE_MISSING")
    if "DIPOLE_MISSING" not in errors:
        f,g=raw["response"],alt["response"]
        def sensitive(x,y):
            return abs(x-y)>1.e-9*max(1.,abs(x),abs(y))
        for field in ("mean","width","vacuum_ratio"):
            if sensitive(f[field],g[field]):
                errors.append("x_SENSITIVE")
        for key in ("J","T"):
            if f[key] is None:
                need(g[key] is None)
                errors.append(key+"_SCALE")
            else:
                for field in ("omega","eta","epsilon","commutator"):
                    if sensitive(f[key][field],g[key][field]):
                        errors.append("x_SENSITIVE")
    return dict(n=n,basis=len(c.basis),energies=E,positive=raw,density=alt,
                flags=sorted(set(errors)),difference=discrepancies,unit_difference=unit_diff,
                vector_hash=doc["vector_hash"])


def run(label,inputs,out):
    cases = json.loads(Path(__file__).with_name("cases.json").read_bytes())
    need(label==cases["job"] and set(inputs)==set(cases["sources"]))
    rows = []
    for key,case in sorted(cases["sources"].items(),key=lambda x:x[1]["n"]):
        folder = inputs[key]
        need(sorted(x.name for x in folder.iterdir())==["result.json","states.npz"])
        raw = (folder/"result.json").read_bytes()
        need(sha256(raw).hexdigest()==case["sha256"])
        doc = json.loads(raw)
        need(doc["label"]==key and doc["schema"]=="so3-control/1")
        need(doc["case"]==dict(n=case["n"],kind="trial"))
        rows.append(assess(case["n"],doc,folder))
    report=dict(schema="so3-dipole/1",verified=True,cases=cases,rows=rows)
    with (out/"audit.json").open("x",encoding="ascii") as stream:
        stream.write(json.dumps(report,sort_keys=True,allow_nan=False,indent=2)+"\n")
