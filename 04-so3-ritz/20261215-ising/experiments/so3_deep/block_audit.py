"""Independent, post-freeze block audit. The solver has no access to this code."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from so3_deep.calibrate import calibration
from dimensions import encode, compute
from verify_dimensions import check_fresh


def need(ok):
    if not ok:
        raise ValueError("block validation")


def read(data):
    def unique(items):
        d = dict(items)
        need(len(d)==len(items))
        return d
    return json.loads(data,object_pairs_hook=unique,parse_constant=lambda _:need(False))


def near(x,y,tol=2e-10):
    a,b = np.asarray(x,float),np.asarray(y,float)
    need(a.shape==b.shape and np.all(np.isfinite(a)) and np.all(np.isfinite(b)))
    need(np.all(abs(a-b)<=tol*np.maximum(1,abs(b))))


def parse(doc,n):
    names = ["A"]+["X"+str(r) for r in range(0,n,2)]+["T"]
    labels = names+["D"+s for s in names]
    need(set(doc)=={"n","columns","G","H"} and doc["n"]==n and doc["columns"]==labels)
    pair = []
    for key in ("G","H"):
        matrix = doc[key]
        need(len(matrix)==len(labels))
        for row in matrix:
            need(len(row)==len(labels) and all(type(x) is str and x==str(F(x)) for x in row))
        a = np.array([[F(x) for x in r] for r in matrix],dtype=object)
        need(np.array_equal(a,a.T))
        pair.append(a)
    return pair


def algebra(g,h,n,anchor):
    u = 2*n-1
    d = len(g)//2
    k = d-2
    need(np.array_equal(g[d:],h[:d]-u*g[:d]))
    for m in (g,h):
        need(np.array_equal(m[d],-m[1]))
        for i in (0,d):
            need(np.array_equal(m[i+1:i+k+1].sum(axis=0),n*m[i]))
            for j in (0,d):
                need(not any(m[i+d-1,j:j+d-1]))
    cov = g[1:k+1,1:k+1]-np.outer(g[1:k+1,0],g[0,1:k+1])/g[0,0]
    ds = np.array([F(u-4*i) for i in range(k)],dtype=object)
    need(np.array_equal(cov,F(6,n*(n+1))*(np.diag(ds)-np.outer(ds,ds)/sum(ds))))
    m = anchor["moments"]
    vac = [g[0,0],g[0,d]/u,g[d,d]/u**2,g[d,d]/u**2,(h[d,d]-u*g[d,d])/u**3]
    stress = [g[d-1,d-1],g[d-1,2*d-1]/u]
    need(vac==list(map(F,m["vac"])) and stress==list(map(F,m["T"])))
    for x in (g,h):
        a = np.asarray(x,float)
        need(np.linalg.eigvalsh(a)[0]>=-1.e-11*max(1.,np.linalg.norm(a)))


def design(g,n):
    """Construct shared seeds by eliminating the contact plane in the raw metric."""
    m = len(g)//2
    eye = np.eye(2*m)
    a = eye[:,0:1]
    t = eye[:,m-1:m]
    x = eye[:,1:m-1]
    plane = np.column_stack((a,x[:,0]))
    if x.shape[1]>=3:
        raw = x[:,1:-1]
        c = np.linalg.solve(plane.T@g@plane,plane.T@g@raw)
        broad = np.column_stack((a,raw-plane@c))
    else:
        broad = a
    full = np.column_stack((a,x))
    def both(b):
        return np.column_stack((b,np.roll(b,m,axis=0)))
    return dict(one=a,pair=both(a),shared1=broad,shared2=both(broad),
                all1=full,all2=both(full),stress1=t,stress2=both(t))


def spectra(g,h,n,levels,diagnostic):
    """Diagonalize the raw normalized pencil by metric eigendecomposition."""
    exact_g = g
    g,h = np.asarray(g,float),np.asarray(h,float)
    reconstructed = {}
    transforms = design(g,n)
    need(set(transforms)==set(levels))
    k = (n+1)//2
    ranks = dict(one=1, pair=min(2,k), shared1=max(1,k-1), shared2=max(1,2*k-2),
                 all1=k, all2=2 if n==3 else 2*k-1, stress1=1,stress2=1 if n<=3 else 2)
    for name,r in transforms.items():
        gram = r.T@g@r
        need(np.min(np.diag(gram))>=-1.e-12)
        raw_scale = np.sqrt(np.maximum(0.,np.diag(gram)))
        raw_scale[raw_scale==0] = 1.
        z,p = eigh(gram/np.outer(raw_scale,raw_scale))
        pos = z > 1e-11*z[-1]
        rank = int(pos.sum())
        need(rank==levels[name]["rank"]==ranks[name])
        need(set(levels[name])=={"rank","metric_ratio","weights","roots","coefficients"})
        # Reconstruct the first independent raw columns prior to the
        # solver's exact orthogonalization. Use the same order, an independent
        # numerical test of dependence, and an independently scaled metric.
        taken = []
        for j in range(len(gram)):
            if gram[j,j]<=0:
                need(np.max(abs(gram[j]))<1.e-10)
                continue
            candidate = taken+[j]
            m = gram[np.ix_(candidate,candidate)]
            scales = np.sqrt(np.diag(m))
            norm = m/np.outer(scales,scales)
            pivots = np.linalg.eigvalsh(norm)
            if pivots[0]>1.e-11*pivots[-1]:
                taken = candidate
                ratio = pivots[0]/pivots[-1]
        need(len(taken)==rank and ratio>1.e-9)
        near(float(levels[name]["metric_ratio"]),ratio,1.e-11)
        need(np.all(np.abs(z[~pos])<1.e-11*z[-1]))
        q = (r/raw_scale) @ (p[:,pos]/np.sqrt(z[pos]))
        near(q.T@g@q,np.eye(rank))
        levels0,vecs = eigh(q.T@h@q)
        roots = np.array(levels[name]["roots"],float)
        near(roots,levels0)
        reconstructed[name] = dict(roots=levels0.tolist())
        # Verify the submitted eigenvectors, not just the independent solution.
        user = np.array(levels[name]["coefficients"],float).T
        need(user.shape==(len(g),rank))
        near(user.T@g@user,np.eye(rank))
        overlap = q.T@g@user
        near(overlap.T@overlap,np.eye(rank))
        defect = user-q@overlap
        for i in range(rank):
            # Redundant coordinates can leave a large exact null vector
            # even for perfect physical inclusion. Its squared norm is a
            # cancellation problem. Keep the identical strict 10^-18 bound
            # but evaluate the quadratic form over Q with the original Gram.
            if abs(defect[:,i]@g@defect[:,i])>=1.e-18:
                diagnostic[0] += 1
            z_exact = [F.from_float(float(x)) for x in defect[:,i]]
            norm2 = sum(u*sum(v*w for v,w in zip(row,z_exact) if w)
                        for u,row in zip(z_exact,exact_g) if u)
            need(0<=norm2<F(1,10**18))
            residual_i = q.T@(h@user[:,i]-roots[i]*(g@user[:,i]))
            need(np.linalg.norm(residual_i)<=1.e-9*max(1.,abs(roots[i])))
        residual = r.T@(h@user-(g@user)*roots)
        need(np.linalg.norm(residual)<1.e-9*max(1.,np.linalg.norm(r.T@h@user)))
        need(np.min(levels0)>=-1e-10 and float(levels[name]["metric_ratio"])>1.e-9)
        b = q@vecs
        residual = r.T@(h@b-(g@b)*levels0)
        need(np.linalg.norm(residual)<1.e-9*max(1.,np.linalg.norm(r.T@h@b)))
        vac = np.eye(len(g))[:,0]
        centered = np.eye(len(g))[:,1] - vac*(g[0,1]/g[0,0])
        probes = {} if name.startswith("stress") else {"vac":vac}
        if n>=3 and probes:
            probes["contact"] = centered
        need(set(probes)==set(levels[name]["weights"]))
        for key,v in probes.items():
            estimate = np.array(levels[name]["weights"][key],float)
            expected = (v@g@b)**2/(v@g@v)
            near(estimate,(v@g@user)**2/(v@g@v),1.e-9)
            need(len(estimate)==rank and np.all(estimate>=0))
            # Weights inside a degenerate cluster depend on the eigenbasis.
            for group in np.split(np.arange(rank),1+np.nonzero(np.diff(levels0)>1.e-8)[0]):
                near(sum(estimate[group]),sum(expected[group]),1.e-8)


    return reconstructed


def independent_scales(anchor,g,h,other):
    """Use the second current construction and both ordered generalized roots."""
    n = anchor["n"]
    u = 2*n-1
    need(set(anchor)=={"n","moments","roots","ranks","offsets"})
    need(set(anchor["moments"])=={"vac","J","T"})
    need(set(anchor["roots"])==set(anchor["ranks"])=={"vac1","vac2","J1","J2","T1"})
    need(set(anchor["offsets"])=={"S2","J1","J2","T1"})
    i,j = len(g)//2-1,len(g)-1
    need(other["T"]==list(map(str,(g[i,i],g[i,j],g[j,j],h[j,j]))))
    need(other["J"]==anchor["moments"]["J"])
    roots = {}
    for key in ("J","vac"):
        a,b,c,k,e = map(F,other["J"] if key=="J" else anchor["moments"]["vac"])
        need(a>0 and c==k and c>=0 and a*c>=b*b)
        roots[key+"1"] = [float(u*(1+b/a))]
        rank = 0 if not c else 1 if (10**9+1)**2*b*b>=(10**9-1)**2*a*c else 2
        need(anchor["ranks"][key+"1"]==1 and anchor["ranks"][key+"2"]==rank)
        if rank==2:
            weigh = np.array([[a,b],[b,c]],float)
            insert = np.array([[b,c],[k,e]],float)
            roots[key+"2"] = (u*(1+eigh(insert,weigh,eigvals_only=True))).tolist()
        else:
            roots[key+"2"] = []
    roots["T1"] = [float(h[i,i]/g[i,i])]
    need(anchor["ranks"]["T1"]==1)
    for k,v in roots.items():
        near(anchor["roots"][k],v)
    return roots


def calibrations(n,levels,anchor,recomputed,base):
    converted = calibration(n,levels,anchor)
    def first(levels):
        return float(levels[0]) if levels else None

    vac = [first(base["vac1"]),first(base["vac2"])]
    j = [first(base["J1"]),first(base["J2"])]
    ts = [first(base["T1"]),first(recomputed["stress2"]["roots"]) if n>=4 else None]
    def gap(x,y):
        return None if x is None or y is None else x-y
    gaps = dict(J1=gap(j[0],vac[0]),T1=gap(ts[0],vac[0]),
                J2=gap(j[1],vac[1]),T2=gap(ts[1],vac[1]))
    for i in ("1","2"):
        t,a = gaps["T"+i],gaps["J"+i]
        q = converted["scales"]["T"+i+"_over_J"+i]
        if t is None or a is None or min(t,a)<=0:
            need(q is None)
        else:
            near(float(q),(t/3)/(a/2))
    need(set(converted["spaces"])=={"pair","all1","all2","shared1","shared2"})
    for name,report in converted["spaces"].items():
        values = recomputed[name]["roots"]
        s = values[1]-values[0] if len(values)>1 else None
        if s is None:
            need(report["s"] is None)
        else:
            near(float(report["s"]),s)
        near(float(report["vacuum"]),values[0])
        tests = dict(gaps,Jblock=gap(j[1],values[0]),Tblock=gap(ts[1],values[0]))
        for key,val in tests.items():
            if val is None:
                need(report["gaps"][key] is None)
            else:
                near(float(report["gaps"][key]),val)
            why = ("MISSING_S" if s is None else "MISSING_SCALE" if val is None else
                   "NONPOSITIVE_SCALE" if val<=0 else "CONDITIONAL")
            need(report["flags"][key]==why)
            if why=="CONDITIONAL":
                near(float(report["dimensions"][key]),s/(val/(2 if key[0]=="J" else 3)))
            else:
                need(report["dimensions"][key] is None)
    return converted


def run(label,inputs,out):
    case = read(Path(__file__).with_name("cases.json").read_bytes())
    need(set(inputs)==set(case["inputs"]) and not any(out.iterdir()))
    sizes = case["sizes"]
    digests,docs = {},{}
    for key,folder in inputs.items():
        need([p.name for p in folder.iterdir()]==["result.json"])
        raw = (folder/"result.json").read_bytes()
        digests[key] = sha256(raw).hexdigest()
        obj = read(raw)
        need(obj["schema"]=="so3-block/2" and obj["case"]==case["inputs"][key] and obj["label"]==key)
        kind = obj["case"]["kind"]
        docs.setdefault(kind,{})
        ns = obj["case"]["sizes"]
        need(len(set(ns))==len(ns) and set(ns)<=set(sizes))
        if kind=="anchor":
            need(set(obj)=={"schema","case","label","document","standalone_sha256"})
            doc = obj["document"]
            rows = doc["points"]
            csv = encode(compute([doc]))
            need(sha256(csv).hexdigest()==obj["standalone_sha256"])
            need(check_fresh(doc,csv,ns) is True)
        else:
            need(set(obj)=={"schema","case","label","rows"})
            rows = obj["rows"]
        need(len(rows)==len(ns))
        for n,row in zip(ns,rows):
            need(n not in docs[kind])
            if kind not in ("anchor","independent"):
                need(row["matrix"]["n"]==n)
                if kind!="explicit":
                    meta = row["cost"]
                    need(meta["trace"]==kind and meta["reverse"]==(kind!="pole")
                         and meta["accelerated"]==(kind!="all"))
                    need(0<meta["blocks"]<=meta["rows"] and meta["packed_bits"]>0)
                need(("levels" in row)==(kind=="pole"))
            else:
                need(row["n"]==n)
            docs[kind][n] = row
    need(set(docs["pole"])==set(docs["anchor"])==set(docs["independent"])==set(sizes))
    output,diagnostic = [],[0]
    for n in sizes:
        item,anchor = docs["pole"][n],docs["anchor"][n]
        matches = set()
        for kind,other in docs.items():
            if kind in ("pole","anchor","independent") or n not in other:
                continue
            need(other[n]["matrix"]==item["matrix"])
            matches.add(kind)
        required = ({"all","explicit"} if n<=6 else {"all"} if n<=9 else {"shifted"})
        need(matches==required)
        g,h = parse(item["matrix"],n)
        algebra(g,h,n,anchor)
        reconstructed = spectra(g,h,n,item["levels"],diagnostic)
        external = independent_scales(anchor,g,h,docs["independent"][n])
        output.append(calibrations(n,item["levels"],anchor,reconstructed,external))
    checks = ["algebra","alternate_trace","anchor_cli","calibration","canonical_fractions",
              "independent_pencil","independent_J_T","metric_rank","moments","residual","weights"]
    need(case["checks"]==checks)
    conversion = sha256(json.dumps(output,allow_nan=False,sort_keys=True,
                                   separators=(",",":")).encode("ascii")).hexdigest()
    report = dict(roundoff=diagnostic[0],calibration=conversion,schema="so3-block-audit/2",verified=True,inputs=digests,sizes=sizes,checks=checks)
    with (out/"audit.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(report,sort_keys=True,indent=2)+"\n")
