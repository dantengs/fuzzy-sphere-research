"""PP1: train once, evaluate a disjoint holdout. No spectrum or file I/O.

Rows are [full, delete each training chain, delete each held chain, bootstrap].
The masks encode multiplicities, never independent time points or blocks.
"""
from itertools import product

import numpy as np

from .physical import NAMES

BOOT = 8192
SEED = 2026121301
STEP = .08
GRID = (0., -.125, .125, -.25, .25, -.5, .5, -1., 1.)
BASES = {"dJ": ("01", "02", "03", "012", "013", "0123"),
         "tensor_T": ("01", "02", "012")}
PRIMARY = {"dJ": "snr0123", "tensor_T": "gevp012"}
EPS = np.finfo(float).eps


def masks(n, train, hold, boot=BOOT):
    """Shared case order across channels. Draw training then holdout for each replicate."""
    rng = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(n,)))
    p = 1+train+hold
    a = np.ones((p+boot,train))
    b = np.ones((p+boot,hold))
    np.fill_diagonal(a[1:1+train],0)
    np.fill_diagonal(b[1+train:p],0)
    for i in range(p,p+boot):
        a[i] = np.bincount(rng.integers(train,size=train),minlength=train)
        b[i] = np.bincount(rng.integers(hold,size=hold),minlength=hold)
    return a,b


def _moments(data, w, counts):
    # The augmented second moment gives sum_i (x_i - mu w_i)^2 for
    # any projection at the one registered SNR point.
    total = counts@w
    mean = (counts@data.reshape(len(w),-1)/total[:,None]).reshape(len(counts),*data.shape[1:])
    z = np.column_stack((data[:,8].reshape(len(w),-1),w))
    gram = (counts@(z[:,:,None]*z[:,None,:]).reshape(len(w),-1)).reshape(len(counts),z.shape[1],-1)
    size = counts.sum(1)
    gram *= (size/(size-1)/total**2)[:,None,None]
    return mean,gram


def _snr(gram, v, mu):
    """Training or conditional held SNR, vectors [resample, candidate, component]."""
    a = (v[...,None]*v[...,None,:]).reshape(*mu.shape,-1)
    z = np.concatenate((a,-mu[...,None]),axis=-1)
    variance = np.sum((z@gram)*z,axis=-1)
    # An almost exact cancellation in the second moment is unresolved.
    scale = np.sum((np.abs(z)@np.abs(gram))*np.abs(z),axis=-1)
    return mu/np.sqrt(np.where(variance>64*EPS*scale,variance,np.nan))


def _project(y, v):
    return np.einsum("bmi,btij,bmj->bmt",v,y,v,optimize=True)


def _gevp(c, scale):
    """Largest transfer mode after symmetric whitening, no deletion of weak modes."""
    metric = c[:,0]*scale[:,:,None]*scale[:,None,:]
    first = c[:,1]*scale[:,:,None]*scale[:,None,:]
    ok = np.isfinite(metric).all((1,2)) & np.isfinite(first).all((1,2))
    safe = ok[:,None,None].copy()
    eig,q = np.linalg.eigh(np.where(safe,metric,np.eye(c.shape[-1])))
    ok &= eig[:,0] > np.sqrt(EPS)*eig[:,-1]
    white = q/np.sqrt(np.where(ok[:,None],eig,1.))[:,None,:]
    step = white.swapaxes(1,2)@np.where(safe,first,0.)@white
    lam,modes = np.linalg.eigh((step+step.swapaxes(1,2))*.5)
    gap = lam[:,-1]-lam[:,-2]
    transfer = np.where(ok[:,None],lam,np.nan)
    ok &= (lam[:,-1]>0) & (gap>np.sqrt(EPS)*np.max(abs(lam),axis=1))
    direction = scale*np.einsum("bij,bj->bi",white,modes[:,:,-1])
    sign = direction[np.arange(len(c)),np.argmax(abs(direction),axis=1)]
    direction = np.where((sign<0)[:,None],-direction,direction)
    return np.where(ok[:,None],direction,np.nan),np.where(safe[:,:,0],eig,np.nan),transfer


def _search(c, gram, scale):
    """SNR grid including raw. Neither held values nor a reference gap enter."""
    k = scale.shape[1]
    grid = np.array([(1.,*x) for x in product(GRID,repeat=k-1)])
    v = scale[:,None,:]*grid
    y0,y8 = _project(c[:,[0,8]],v).transpose(2,0,1)
    score = _snr(gram,v,y8)
    valid = ((y0>0) & (y8>0) & np.isfinite(score) &
             (y8/y0 >= y8[:,[0]]/y0[:,[0]]))
    score = np.where(valid,score,-np.inf)
    idx = np.argmax(score,axis=1)
    choice = v[np.arange(len(c)),idx]
    ok = np.any(valid,axis=1)
    return np.where(ok[:,None],choice,np.nan),np.where(ok,idx,-1)


def _train(channel, mean, gram):
    d = mean.shape[-1]
    names = [str(i) for i in range(d)]
    vectors = [np.broadcast_to(v,(len(mean),d)) for v in np.eye(d)]
    diagnostics = {}
    for key in BASES[channel]:
        idx = np.array(list(map(int,key)))
        c = mean[:,:,idx][:,:,:,idx]
        diag = np.diagonal(c[:,0],axis1=1,axis2=2)
        scale = 1/np.sqrt(np.where(diag>0,diag,np.nan))
        direction,e,lam = _gevp(c,scale)
        name = "gevp"+key
        diagnostics[name+"_metric"] = e
        diagnostics[name+"_transfer"] = lam
        def embed(x):
            full = np.zeros((len(x),d))
            full[:,idx] = x
            return full
        names.append(name)
        vectors.append(embed(direction))
        if channel=="dJ":
            # Restrict both matrix axes and the last, weight, coordinate.
            sub = np.r_[(idx[:,None]*d+idx).ravel(),d*d]
            direction,choice = _search(c,gram[:,sub][:,:,sub],scale)
            name = "snr"+key
            diagnostics[name+"_index"] = choice
            names.append(name)
            vectors.append(embed(direction))
    return names,np.stack(vectors,axis=1),diagnostics


def _batch(channel, x, w, a, b):
    split = a.shape[1]
    training = _moments(x[:split],w[:split],a)
    names,v,diag = _train(channel,*training)
    y,gram = _moments(x[split:],w[split:],b)
    curve = _project(y,v)
    snr = _snr(gram,v,curve[:,:,8])
    logc = np.log(np.where(curve>0,curve,np.nan))
    win = np.lib.stride_tricks.sliding_window_view(logc[:,:,1:],5,axis=-1)
    slope = -(win@np.arange(-2.,3.))/(10*STEP)
    end = (win[...,0]-win[...,-1])/(4*STEP)
    return names,dict(v=v,curve=curve,snr=snr,ols=slope,secant=end,**diag)


def _jk(x,train,hold):
    a,b = x[1:train+1],x[1+train:1+train+hold]
    return np.sqrt((train-1)*np.var(a,axis=0)+(hold-1)*np.var(b,axis=0))


def _summarize(x,train,hold):
    bs = x[1+train+hold:]
    finite = np.isfinite(bs)
    row = dict(value=x[0],jk=_jk(x,train,hold),failed_deletes=int(np.sum(
        ~np.isfinite(x[1:1+train+hold]))),failed_boot=int(np.sum(~finite)))
    # Keep all rows in the numerical payload. No successful-only confidence claim.
    row["finite_boot_sd"] = np.std(bs[finite],ddof=1) if finite.sum()>1 else None
    ok = np.isfinite(x[0]) and finite.all()
    row["se"] = row["finite_boot_sd"] if ok else None
    for label,alpha in (("ci95",.05),("ci_family",.05/8)):
        row[label] = np.quantile(bs,[alpha/2,1-alpha/2]) if ok else None
    return row


def _positive_ratio(x,y):
    return np.where((x>0)&(y>0),x/y,np.nan)


def _clean(x):
    if isinstance(x,dict):
        return {k:_clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list,np.ndarray)):
        return [_clean(a) for a in x]
    if isinstance(x,(np.floating,float)):
        return float(x) if np.isfinite(x) else None
    if isinstance(x,np.integer):
        return int(x)
    if isinstance(x,np.bool_):
        return bool(x)
    return x

def _report(channel,names,arrays,x,w,train):
    hold = len(w)-train
    p = 1+len(w)
    full = arrays["v"][0]
    held = np.einsum("bijk,mj,mk->bmi",x[train:],full,full,optimize=True)
    curve = arrays["curve"]
    err = np.sqrt(hold/(hold-1)*np.sum(
        (held-curve[0]*w[train:,None,None])**2,axis=0))/w[train:].sum()
    snr = curve[0]/np.where(err>0,err,np.nan)
    np.testing.assert_allclose(arrays["snr"][0],snr[:,8],atol=1e-7,rtol=1e-7,equal_nan=True)
    slope = arrays["ols"]
    drift = slope[:,:,-1]-slope[:,:,0]
    retention = _positive_ratio(curve[:,:,8],curve[:,:,0])
    summary = lambda a: _summarize(a,train,hold)
    rows = {}
    for m,key in enumerate(names):
        row = dict(vector=full[m],curve=curve[0,m],conditional_snr=snr[m],
                   snr=summary(arrays["snr"][:,m]),retention=summary(retention[:,m]),
                   drift=summary(drift[:,m]),rms=summary(np.std(slope[:,m],axis=1)),
                   windows=[summary(v) for v in slope[:,m].T],
                   endpoints=[summary(v) for v in arrays["secant"][:,m].T],
                   warnings=[],comparisons={})
        warn = row["warnings"]
        if key.startswith("gevp"):
            e = arrays[key+"_metric"]
            lam = arrays[key+"_transfer"]
            row["metric"] = e[0]
            row["transfer"] = lam[0]
            row["min_metric"] = summary(e[:,0])
            row["gap"] = summary(lam[:,-1]-lam[:,-2])
            for k in ("min_metric","gap"):
                z = row[k]
                if not np.isfinite(z["jk"]) or not z["value"]>2*z["jk"]:
                    warn.append("weak_"+k)
            if not np.all((lam[0]>0)&(lam[0]<1)):
                warn.append("nonphysical_transfer")
        if key.startswith("snr"):
            idx = arrays[key+"_index"]
            row["grid_index"] = idx[0]
            k,count = np.unique(idx[p:],return_counts=True)
            row["bootstrap_choices"] = {str(i):int(c) for i,c in zip(k,count)}
        if not np.isfinite(full[m]).all():
            warn.append("missing_direction")
        if not np.all(snr[m,np.r_[1:6,12:17]]>=5.):
            warn.append("low_snr")
        for k,win in zip(("early","late"),(row["windows"][0],row["windows"][-1])):
            if win["se"] is None or not win["value"]>2*win["se"]:
                warn.append("weak_"+k)
        if row["snr"]["failed_boot"] or row["snr"]["failed_deletes"]:
            warn.append("incomplete_snr")
        if any(r["failed_boot"] or r["failed_deletes"] for r in row["windows"]):
            warn.append("incomplete_windows")
        if row["drift"]["se"] is not None and abs(drift[0,m])>2*row["drift"]["se"]:
            warn.append("drift_detected")
        comparisons = ("0","snr01" if key.startswith("snr") else "gevp01")
        for ref in comparisons:
            if key==ref:
                continue
            r = names.index(ref)
            gain = _positive_ratio(arrays["snr"][:,m],arrays["snr"][:,r])
            diff = slope[:,m]-slope[:,r]
            pair = dict(log_snr_ratio=summary(np.log(gain)),snr_ratio=summary(gain),
                        reduction=summary(abs(drift[:,r])-abs(drift[:,m])),
                        drift_change=summary(drift[:,m]-drift[:,r]),
                        retention_change=summary(retention[:,m]-retention[:,r]),
                        early_shift=summary(diff[:,0]),late_shift=summary(diff[:,-1]))
            row["comparisons"][ref] = pair
            if ref=="0":
                for what in ("retention_change","early_shift","late_shift"):
                    z = pair[what]
                    if z["se"] is not None and abs(z["value"])>2*z["se"]:
                        warn.append("paired_"+what)
        rows[key] = row

    primary = PRIMARY[channel]
    new = rows[primary]
    veto = []
    for ctrl,pair in new["comparisons"].items():
        metric = pair["log_snr_ratio" if channel=="dJ" else "reduction"]
        if (metric["ci_family"] is None or metric["failed_deletes"]
                or not metric["ci_family"][0]>0):
            veto.append("unresolved_vs_"+ctrl)
        if channel=="tensor_T":
            late = new["windows"][-1]["se"]
            other = rows[ctrl]["windows"][-1]["se"]
            if late is None or other is None or late>other:
                veto.append("late_precision_vs_"+ctrl)
    if channel=="tensor_T":
        veto.extend(k for k in new["warnings"] if k in (
            "weak_min_metric","weak_gap","weak_early","weak_late","low_snr","missing_direction"))
    return _clean(dict(primary=primary,advantage=not veto,veto=veto,rows=rows,
                       bootstrap=len(curve)-p,train=train,hold=hold,order=names))


def analyze(channel, x, w, counts):
    """One size and channel in immutable role order. Numerators weighted once."""
    x,w = np.asarray(x),np.asarray(w)
    a,b = counts
    train,hold = a.shape[1],b.shape[1]
    d = len(NAMES[channel])
    if (min(train,hold)<3 or w.shape!=(train+hold,) or len(a)!=len(b) or len(a)<=2+len(w)
            or x.shape!=(len(w),17,d,d) or not np.isrealobj(x) or not np.isrealobj(w)
            or not np.isfinite(x).all() or not np.all(np.isfinite(w)&(w>0))
            or not np.array_equal(x,x.swapaxes(-1,-2))):
        raise ValueError("invalid whole-chain PP1 data")
    with np.errstate(invalid="ignore",divide="ignore"):
        chunks = []
        for i in range(0,len(a),64):
            names,batch = _batch(channel,x,w,a[i:i+64],b[i:i+64])
            chunks.append(batch)
        arrays = {k:np.concatenate([z[k] for z in chunks]) for k in chunks[0]}
        return _report(channel,names,arrays,x,w,train),arrays
