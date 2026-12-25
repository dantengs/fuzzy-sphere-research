"""Registered comparisons. Run only after MC and ED snapshots are locked."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.linalg import eigh
from scipy.stats import t

sys.path.insert(0,str(Path(__file__).resolve().parent))
from moments import ELL, LINKS, NAMES, WIDTH, observables, matrices, primary, calibrate


def pooled(n,src,depth):
    mc = "words" in src
    def get(k):
        return src[k].mean(axis=0) if mc else src[k]
    energies,vectors,sigma2 = [],[],[]
    for j in range(7):
        a,b = get(f"G{j}"),get(f"K{j}")
        keep = np.arange(len(a)) if depth else src[f"mask{j}"]
        ix = np.ix_(keep,keep)
        e,c = eigh(b[ix],a[ix])
        energies.append(e)
        h2 = get(f"R{j}") if mc else src[f"HB{j}"].T @ src[f"HB{j}"]
        v = np.zeros((len(a),len(keep)))
        v[keep] = c
        vectors.append(v)
        sigma2.append(np.diag(v.T @ h2 @ v)-e*e)
    moments = {}
    for i,j in LINKS:
        tag = "1_" if i==j else ""
        def m(op):
            if mc:
                return get(f"{op}{i}{j}")
            return src[f"B{tag}{i}"].T @ src[f"{op}B{tag}{j}"]
        moments[i,j] = np.array([vectors[i].T @ m(op) @ vectors[j] for op in "AV"])
    values,details = analyze(n,energies,moments)

    # Test a full-Fock residual guard separately. It is not the eigensolver
    # residual of the retained problem. Keep signed variance before sqrt.
    if min(map(min,sigma2)) < -2e-7:
        raise ArithmeticError("negative residual norm")
    estimates = [np.sqrt(np.maximum(s,0)) for s in sigma2]
    c,_,_ = calibrate(energies,moments,values[11])
    z = matrices(moments,c)
    q = np.zeros((2,2))
    guards = []
    for i in (4,2,5):
        bound = max(1e-8,10*(max(estimates[2][:2])+max(estimates[i])))
        mask = energies[i][:,None]<energies[2][:2]-bound
        k = np.where(mask,z[i,2][:,:2],0.)
        q += (2*ELL[i]+1)/5*(k.T @ k)
        guards.append(float(bound))
    lam,_,p,_,ok = primary(q,energies[2])
    details.update(full_variance=[s.tolist() for s in sigma2],
        full_guard=dict(bounds=guards,q=lam.tolist(),p=p.tolist(),mode=ok))
    return values,details


def analyze(n,energies,moments):
    details = {}
    y,flags = observables(n,energies,moments,details)
    details["flags"] = flags
    return y,details


def resources(mc,ed,trial):
    result = {}
    for obj,fields in ((mc,("mc_wall","mc_cpu","sample_wall","mc_rss_kb","dp_entries")),
                       (ed,("ed_cpu","ed_wall","ed_rss_kb")),
                       (trial,("trial_cpu","trial_wall","trial_rss_kb"))):
        result.update({k:obj[k].item() for k in fields})
    combined = mc["costs"].sum(axis=0)
    total = combined.sum(axis=0)
    leave = total-combined
    ratio = total[0]/total[1]
    deleted = leave[:,0]/leave[:,1]
    se = np.sqrt((len(leave)-1)*deleted.var(axis=0))
    result.update(seconds=total.tolist(),speed=ratio.tolist(),speed_se=se.tolist(),
                  calls=mc["calls"].sum(axis=(0,1)).tolist(),
                  mc_cached_estimate=float(result["mc_wall"]-total[0,0]))
    return result


def score(n,mc,ed,trial,audit):
    if not audit["ok"] or audit["n"]!=n:
        raise ArithmeticError("independent audit")
    exact,ed_detail = analyze(n,[ed[f"E{i}"] for i in range(7)],
        {(i,j): np.array([ed[f"{s}{i}{j}"] for s in "AV"]) for i,j in LINKS})
    s,trial_info = zip(*(pooled(n,trial,d) for d in (0,1)))
    m,mc_info = zip(*(pooled(n,mc,d) for d in (0,1)))
    s = np.stack(s)
    value,se,bias = (mc[k].reshape(3,2,WIDTH) for k in ("value","se","bias"))
    y,err = value[0],se[0]
    for a,b in ((y,m),(s,audit["trial"]),(exact,audit["ref"])):
        if not np.allclose(a,b,atol=2e-7,rtol=2e-7):
            raise ArithmeticError("replay mismatch")
    failures = {k[5:]:mc[k].tolist() for k in mc.files if k.startswith("fail_")}
    if set(failures)!=set(ed_detail["flags"]):
        raise ArithmeticError("missing diagnostics")
    c = float(t.ppf(1-.05/(2*1300),63))
    width = c*err+1e-8
    scales = np.ones(WIDTH)
    scales[[0,1,2,3,4,5,17]] = abs(exact[8])
    spectral = [*range(6,17),18,19,20,43]
    scales[spectral] = abs(exact[spectral])
    scales[21:23] = abs(exact[15])
    scales[27:35] = np.maximum(abs(exact[27:35]),1.)
    scales[39:43] = np.maximum(abs(exact[39:43]),1.)
    delta = s[1]-s[0]
    diff = np.hstack((-np.eye(WIDTH),np.eye(WIDTH)))
    paired = diff @ mc["cov"][0] @ diff.T
    paired_width = c*np.sqrt(np.maximum(0,np.diag(paired)))+1e-8
    replica_width = c*np.hypot(se[1],se[2])+1e-8
    tests = dict(
        interval=abs(y-s)<=width,
        replica=abs(value[1]-value[2])<=replica_width,
        precision=width<=.015*scales,
        bias=abs(bias[0])<=.5*err+1e-8,
        paired=abs(y[1]-y[0]-delta)<=paired_width,
        truncation=abs(s-exact)<=np.array([[.02],[.01]])*scales,
        stable=abs(delta)<=.015*scales,
        total=abs(y-exact)+width<=.05*scales)
    # Structural validity gates apply separately to ED, S and all MC replicates.
    theta = np.stack([y[:,18]-y[:,14]-2,y[:,43]-y[:,14]-2],axis=1)
    theta_se = []
    for j in range(2):
        cov = mc["cov"][0,j*WIDTH:(j+1)*WIDTH,j*WIDTH:(j+1)*WIDTH]
        rows = np.eye(WIDTH)[[18,43]]-np.eye(WIDTH)[14]
        theta_se.append(np.sqrt(np.maximum(0,np.diag(rows @ cov @ rows.T))))
    flags = dict(
        positive=bool(np.all(exact[6:13]>0) and np.all(s[:,6:13]>0)
                      and mc["nonpositive"]==0 and np.all(y[:,11:13]>10*err[:,11:13])),
        full=bool(all(all(info["flags"].values()) for info in (*mc_info,*trial_info,ed_detail))
                  and all(sum(x)==0 for x in failures.values())),
        separation=bool(np.all(y[:,[23,26]]-width[:,[23,26]]>=.90)
                        and np.all(y[:,[24,25]]+width[:,[24,25]]<.90)),
        parents=bool(np.all(y[:,[35,36,37,46]]-width[:,[35,36,37,46]]>=.90)
                     and np.all(y[:,[44,45]]+width[:,[44,45]]<=.10)),
        T=bool(np.all(abs(y[:,20]-3)+width[:,20]<=.15)),
        spacing=bool(np.all(abs(y[:,16]-1)+width[:,16]<=.10)),
        epsilon2=bool(np.all(abs(theta[:,0])+c*np.array(theta_se)[:,0]+1e-8<=.15)),
        improved=bool(np.all(y[:,22]-width[:,22]>0)))
    cost = resources(mc,ed,trial)
    perf = bool(cost["speed"][0]-c*cost["speed_se"][0]>1.)
    return dict(n=n,names=NAMES,critical=c,cost=cost,performance_pass=perf,
        passed=all(flags.values()) and all(v.all() for v in tests.values()),
        checks={k:v.tolist() for k,v in tests.items()},flags=flags,failed_solves=failures,
        mc=value.tolist(),se=se.tolist(),bias=bias.tolist(),w=width.tolist(),
        trial=s.tolist(),ref=exact.tolist(),scale=scales.tolist(),detail_mc=mc_info,
        detail_trial=trial_info,detail_ed=ed_detail,theta=theta.tolist(),
        theta_se=np.array(theta_se).tolist(),paired_width=paired_width.tolist(),
        replica_width=replica_width.tolist(),limits=mc["limits"].tolist(),audit=audit)


if __name__=="__main__":
    with np.load("mc.npz") as a,np.load("ed.npz") as b,np.load("trial.npz") as d:
        result = score(int(sys.argv[1]),a,b,d,json.loads(Path("audit.json").read_bytes()))
    with open("score.json","x") as f:
        json.dump(result,f,sort_keys=True,allow_nan=False)
