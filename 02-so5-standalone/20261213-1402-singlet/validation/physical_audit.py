"""Independent check of PP1 roles, probe blocks, directions and paired decisions.

No imports of frontend.physical*, spectrum files or optimizers used in PP1.
The search works directly on resampled chain rows, not covariance matrices.
"""
import argparse
import csv
import hashlib
import itertools
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh


def _hash(data):
    return hashlib.sha256(data).hexdigest()


def _read(path,digest):
    data = path.read_bytes()
    if _hash(data)!=digest:
        raise ValueError("wrong hash "+str(path))
    return json.loads(data)


def _verify(x,y,label):
    # A real projection would miss corruption in an imaginary cross term.
    if np.iscomplexobj(x) or np.iscomplexobj(y):
        _verify(np.real(x),np.real(y),label+" real")
        _verify(np.imag(x),np.imag(y),label+" imaginary")
        return
    a,b = np.asarray(x,float),np.asarray(y,float)
    if a.shape!=b.shape or not np.allclose(a,b,rtol=1.e-7,atol=1.e-9,equal_nan=True):
        raise ArithmeticError(f"independent PP1 mismatch: {label}")


def _identities(n):
    def tag(i):
        key = f"dqcp-v2-pcn-v1\0{2026121301}\0physical-pp1-n{n}\0{i}".encode()
        raw = hashlib.sha256(key).digest()
        state = np.random.PCG64(np.frombuffer(raw,dtype="<u4").tolist()).state["state"]
        payload = state["state"].to_bytes(16,"little")+state["inc"].to_bytes(16,"little")
        return _hash(json.dumps(["<u8",[4],_hash(payload)],separators=(",",":")).encode())
    ids = [tag(i) for i in range(384)]
    order = sorted(range(384),key=lambda i:_hash(("pp1-split/"+ids[i]).encode()))
    return ids,order


def _blocks(root,lock,plan,n,blocks,seen):
    ids,order = _identities(n)
    registration = plan["points"][str(n)]
    if (order[:128]!=registration["train"] or order[128:]!=registration["hold"]
            or ids!=[s["stream"] for s in registration["streams"]]):
        raise ValueError("split mismatch")
    for row,i in enumerate(order):
        src = root/"probes"/f"n{n}-{i:04d}"
        rec = lock["chains"][str(n)][i]
        report = _read(src/"report.json",rec["probe"])
        if report["stream"]!=ids[i] or report["chain"]!=rec["chain"]:
            raise ValueError("chain identity mismatch")
        path = src/"matrices.npz"
        if _hash(path.read_bytes())!=report["sha256"]:
            raise ValueError("changed payload")
        with np.load(path,allow_pickle=False) as raw:
            tags = set(map(bytes,raw["field_sha256"]))
            if not tags.isdisjoint(seen):
                raise ValueError("repeated fields")
            seen.update(tags)
            for b in range(3):
                w = raw["weight"][96*b:96*(b+1)]
                _verify(w.sum(),blocks["weight"][row,b],"bridge")
            for name in ("dJ","tensor_T"):
                y = raw[name]
                weighted = y*raw["weight"][:,None,None,None,None]
                value = np.stack([a.sum(axis=(0,2))/y.shape[2] for a in np.split(weighted,3)])
                _verify(value,blocks[name][row],"weighted field sum")


def _draws(n,train,hold,boot):
    a,b = np.arange(train),np.arange(hold)
    yield a,b
    for i in a:
        yield np.delete(a,i),b
    for i in b:
        yield a,np.delete(b,i)
    gen = np.random.default_rng(np.random.SeedSequence(2026121301,spawn_key=(n,)))
    for _ in range(boot):
        yield gen.integers(train,size=train),gen.integers(hold,size=hold)


def _signal(x,w):
    mu = x.sum(0)/w.sum()
    err = np.linalg.norm(x-w[:,None]*mu,axis=0)*np.sqrt(len(w)/(len(w)-1))/w.sum()
    return mu/np.where(err>0,err,np.nan)


@lru_cache(None)
def _grid(name,n):
    idx = [int(c) for c in name if c.isdigit()]
    points = [0,-1/8,1/8,-1/4,1/4,-1/2,1/2,-1,1]
    values = list(itertools.product(points,repeat=len(idx)-1))
    u = np.zeros((len(values),n))
    u[:,0] = 1.
    u[:,idx[1:]] = values
    return u


def _directions(train,w,names):
    """List every candidate explicitly using the original per-chain contributions."""
    n = train.shape[-1]
    c0,c1,c8 = train[:,[0,1,8]].sum(0)/w.sum()
    directions = []
    for name in names:
        if name.isdigit():
            directions.append(np.eye(n)[int(name)])
            continue
        indices = [int(k) for k in name if k.isdigit()]
        ids = np.ix_(indices,indices)
        d = np.sqrt(np.diag(c0)[indices])
        # A failed sub-basis has NaN on every active coordinate. Operators
        # omitted by design have exactly zero coefficient even on a failure.
        v = np.zeros(n)
        v[indices] = np.nan
        if np.all(d>0):
            if name.startswith("gevp"):
                # Generalized eigensolve in original units.
                e = np.linalg.eigvalsh(c0[ids]/np.outer(d,d))
                tol = np.sqrt(np.finfo(float).eps)
                if e[0]>tol*e[-1]:
                    lam,q = eigh(c1[ids],c0[ids])
                    if lam[-1]>0 and lam[-1]-lam[-2]>tol*max(abs(lam)):
                        v = np.zeros(n)
                        v[indices] = q[:,-1]
                        if v[np.argmax(abs(v))]<0:
                            v *= -1
            else:
                grid = _grid(name,n)
                vec = grid.copy()
                vec[:,indices] /= d
                norm = np.sum((vec@c0)*vec,axis=1)
                signal = np.sum((vec@c8)*vec,axis=1)
                outer = (vec[:,:,None]*vec[:,None,:]).reshape(len(vec),n*n)
                score = _signal(train[:,8].reshape(len(w),-1)@outer.T,w)
                valid = (norm>0)&(signal>0)&(signal/norm>=signal[0]/norm[0])&np.isfinite(score)
                if valid.any():
                    v = vec[np.argmax(np.where(valid,score,-np.inf))]
        directions.append(v)
    return np.stack(directions)


def _summary(x,train,hold):
    p = 1+train+hold
    jack = x[1:p]
    var = 0.
    for y in (jack[:train],jack[train:]):
        var += (1-1/len(y))*sum((y-y.mean())**2)
    bs = x[p:]
    valid = np.isfinite(bs)
    ok = np.isfinite(x[0]) and valid.all()
    return dict(value=x[0],jk=np.sqrt(var),failed_deletes=sum(~np.isfinite(jack)),
                failed_boot=sum(~valid),se=bs.std(ddof=1) if ok else None,
                ci95=np.percentile(bs,[2.5,97.5]) if ok else None,
                ci_family=np.percentile(bs,[.3125,99.6875]) if ok else None)


def _case(n,channel,x,w,result,payload,train=128,boot=8192):
    hold = len(w)-train
    d = x.shape[-1]
    subsets = ("01","02","03","012","013","0123") if d==4 else ("01","02","012")
    names = list(map(str,range(d)))
    for group in subsets:
        names.append("gevp"+group)
        if d==4:
            names.append("snr"+group)
    primary = "snr0123" if channel=="dJ" else "gevp012"
    if (result["order"]!=names or result["primary"]!=primary or
            result["train"]!=train or result["hold"]!=hold or result["bootstrap"]!=boot):
        raise ValueError("wrong method or split")
    points = 1+len(w)+boot
    vectors = np.empty((points,len(names),d))
    snr = np.empty((points,len(names)))
    curve = np.empty((points,len(names),17))
    for i,(left,right) in enumerate(_draws(n,train,hold,boot)):
        v = vectors[i] = _directions(x[left],w[left],names)
        ix = train+right
        c = x[ix].sum(0)/w[ix].sum()
        curve[i] = (c@v.T*v.T).sum(1).T
        u = (x[ix,8]@v.T*v.T).sum(1)
        snr[i] = _signal(u,w[ix])
    for k,y in (("v",vectors),("snr",snr),("curve",curve)):
        _verify(y,payload[k],k)
    times = np.arange(5)*.08
    coef = -np.linalg.pinv(np.column_stack([np.ones(5),times]))[1]
    log = np.log(np.where(curve>0,curve,np.nan))
    ols = np.stack([log[:,:,j:j+5]@coef for j in range(1,13)],axis=-1)
    end = (log[:,:,1:13]-log[:,:,5:17])/.32
    drift = ols[:,:,-1]-ols[:,:,0]
    _verify(ols,payload["ols"],"OLS")
    _verify(end,payload["secant"],"secants")

    def check(stat,x):
        for k,y in _summary(x,train,hold).items():
            _verify(y,stat[k],"summary "+k)
    for j,name in enumerate(names):
        row = result["rows"][name]
        check(row["snr"],snr[:,j])
        check(row["drift"],drift[:,j])
        check(row["rms"],np.std(ols[:,j],axis=-1))
        for key,src in (("windows",ols),("endpoints",end)):
            for col in range(12):
                check(row[key][col],src[:,j,col])

    passed = True
    new = result["rows"][primary]
    a = names.index(primary)
    for ref in ("0",("snr01" if d==4 else "gevp01")):
        b = names.index(ref)
        comp = new["comparisons"][ref]
        ratio = np.where((snr[:,a]>0)&(snr[:,b]>0),snr[:,a]/snr[:,b],np.nan)
        reduction = abs(drift[:,b])-abs(drift[:,a])
        check(comp["log_snr_ratio"],np.log(ratio))
        check(comp["reduction"],reduction)
        check(comp["late_shift"],ols[:,a,-1]-ols[:,b,-1])
        check(comp["early_shift"],ols[:,a,0]-ols[:,b,0])
        effect = _summary(np.log(ratio) if d==4 else reduction,train,hold)
        passed &= bool(not effect["failed_deletes"] and effect["ci_family"] is not None
                       and effect["ci_family"][0]>0)
        if d==3:
            se = new["windows"][-1]["se"]
            other = result["rows"][ref]["windows"][-1]["se"]
            passed &= bool(se is not None and other is not None and se<=other)
    if d==3:
        val = np.einsum("i,btij,j->bt",vectors[0,a],x[train:],vectors[0,a])
        s = _signal(val,w[train:])
        _verify(s,new["conditional_snr"],"SNR curve")
        passed &= bool(np.all(s[np.r_[1:6,12:17]]>=5))
        for win in (new["windows"][0],new["windows"][-1]):
            passed &= win["se"] is not None and win["value"]>2*win["se"]
        for diag in (new["min_metric"],new["gap"]):
            passed &= diag["jk"] is not None and diag["value"]>2*diag["jk"]
    if passed!=result["advantage"]:
        raise ArithmeticError("unreproduced registered decision")
    return dict(methods=len(names),replicates=len(vectors),advantage=bool(passed))


def audit(root,out,pin,seal,digest):
    rr = _read(out/"report.json",digest)
    plan = _read(root/"plan.json",pin)
    locked = _read(root/"seal.json",seal)
    if (rr["plan"]!=pin or rr["seal"]!=seal or locked["plan"]!=pin or
            rr["status"]!="PP1_PAIRED_FINITE_TIME_ONLY"):
        raise ValueError("unbound report")
    for file,sha in rr["files"].items():
        if Path(file).name!=file or _hash((out/file).read_bytes())!=sha:
            raise ValueError("result digest mismatch")
    with (out/"summary.csv").open(encoding="utf8") as f:
        records = list(csv.DictReader(f))
    table = {(int(r["n"]),r["channel"],r["method"]):r for r in records}
    if len(table)!=44 or len(records)!=44:
        raise ValueError("incomplete method table")
    seen = set()
    cases = {}
    for n in (8,12):
        with np.load(out/f"n{n}_blocks.npz",allow_pickle=False) as z:
            blocks = dict(z)
        _blocks(root,locked,plan,n,blocks,seen)
        w = blocks["weight"].sum(1)
        for ch in ("dJ","tensor_T"):
            key = f"n{n}_{ch}"
            result = json.loads((out/(key+".json")).read_bytes())
            x = blocks[ch].sum(1).real
            with np.load(out/(key+".npz"),allow_pickle=False) as payload:
                cases[key] = _case(n,ch,(x+x.swapaxes(2,3))/2,w,result,payload)
            for name,stat in result["rows"].items():
                r = table.pop((n,ch,name))
                for what,row in (("early",stat["windows"][0]),("late",stat["windows"][-1]),
                                 ("drift",stat["drift"]),("snr",stat["snr"])):
                    _verify(row["value"],r[what] or None,"summary CSV value")
                    if what!="snr":
                        _verify(row["se"],r[what+"_se"] or None,"summary CSV SE")
                if r["warnings"]!="|".join(stat["warnings"]):
                    raise ValueError("wrong warning list")
    if table or len(seen)!=locked["distinct_fields"]:
        raise ValueError("extra row or field count mismatch")
    return dict(report=digest,cases=cases,csv_rows=len(records),distinct_fields=len(seen))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    for arg in ("pin","seal","digest"):
        p.add_argument(arg)
    print(json.dumps(audit(**vars(p.parse_args())),indent=2))
