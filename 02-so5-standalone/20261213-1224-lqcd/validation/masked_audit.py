"""Read-only audit of an anonymous, already sealed run. No identity file or refitting."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from frontend import masked
from .masked_scores import check_scores


def _jackknife(a):
    if not len(a):
        return np.zeros(a.shape[1:])
    a = a - a[:1]
    return np.sqrt(15/16*np.square(a-a.mean(axis=0)).sum(axis=0))


def _log(x):
    return np.log(np.where(x>0,x,np.nan))


def _slope_failures(stats):
    e, d, s = stats["energy"], stats["drift"], stats["drift_se"]
    tol = 512*np.finfo(float).eps*max(1.,abs(e))
    flags = []
    if e <= 2*stats["se"]+tol:
        flags.append("unresolved_decay")
    if abs(d) > 2*s+tol:
        flags.append("drift_detected")
    if 2*s >= e:
        flags.append("drift_imprecise")
    return flags


def _screen(frame, stats):
    def errors(x):
        return np.hypot(_jackknife(x[1:17]),_jackknife(x[17:]))

    with np.errstate(divide="ignore",invalid="ignore"):
        logs = _log(frame)
        line = np.linspace(logs[:,0],logs[:,-1],frame.shape[1],axis=1)
        residual = (logs-line)[:,1:-1]
        tol = 512*np.finfo(float).eps*np.maximum(1.,abs(logs[0]).max())
        z = np.where(abs(residual[0])<=tol,0.,abs(residual[0])/errors(residual))
        stats.update(min_snr=np.min(frame[0]/errors(frame)),max_shape_z=np.max(z))
    flags = []
    if not np.isfinite(logs[0]).all():
        flags.append("invalid_signal")
    if not np.isfinite(logs[1:]).all():
        flags.append("invalid_jackknife")
    if stats["min_snr"] < 5:
        flags.append("low_snr")
    if stats["max_shape_z"] > 3:
        flags.append("curvature")
    return flags+_slope_failures(stats)


def _diagnostics(curves, raw, index, width):
    """Central estimate, 16 training deletions, 16 holdout deletions."""
    t = np.maximum(index[:, None],0) + np.array([0, width//2, width])
    rows = np.arange(len(curves))[:, None]
    with np.errstate(invalid="ignore", divide="ignore"):
        left, mid, right = _log(curves[rows, t]).T
        energy = (left-right)/width
        drift = 2*(2*mid-left-right)/width
        baseline = (_log(raw[rows[:,0],t[:,0]])-_log(raw[rows[:,0],t[:,2]]))/width
        values = np.column_stack((energy,drift,baseline,energy-baseline))
        values[index<0] = np.nan
        one = _jackknife(values[1:17])
        two = _jackknife(values[17:])
        se = np.hypot(one,two)
        return dict(energy=values[0,0],se=se[0],se_train=one[0],se_holdout=two[0],
                    drift=values[0,1],drift_se=se[1],delta_raw=values[0,3],delta_raw_se=se[3],
                    se_ratio=se[0]/se[2] if se[2]>0 else np.nan)


def _means(c,w):
    # Sum actual retained chains, independently of the worker's grouped reduction.
    ix = np.arange(len(w))
    retained = [ix] + [np.setdiff1d(ix,g) for g in np.split(ix,16)]
    return np.stack([c[g].sum(0)/w[g].sum() for g in retained])


def _training_reasons(plan,starts,windows,width,raw,v,metric):
    errors = {"invalid_metric","singular_metric","failed_gevp","unresolved_mode"}
    allowed = {"no_train_plateau"} if raw else errors | {"unstable_direction","no_train_plateau"}
    deleted = plan["deletions"]
    for x in deleted:
        if set(x["reasons"])-allowed or (x["window"] is None)!=bool(x["reasons"]):
            raise ValueError("invalid deletion reasons")
    # The inner jackknife for a deleted group was not archived. Its lock is an input.
    reasons = sorted(errors.intersection(plan["reasons"])) if not raw else []
    if not raw:
        missing = any(x["vector"] is None for x in [plan]+deleted)
        if missing!=bool(reasons):
            raise ValueError("inconsistent direction failure")
        if not missing:
            norm = np.sqrt(np.sum((v @ metric)*v,axis=1))
            cosine = np.min(abs(v[1:] @ metric @ v[0])/(norm[1:]*norm[0]))
            if plan["min_cosine"] is None or not math.isclose(cosine,plan["min_cosine"],rel_tol=1e-7):
                raise ValueError("inconsistent direction stability")
            if cosine<math.sqrt(.75):
                reasons.append("unstable_direction")
    ends = [i for i in range(3,len(windows)+1)
            if not any(r["train_failures"] for r in windows[i-3:i])]
    if not ends:
        reasons.append("no_train_plateau")
    if starts[0]!=(-1 if reasons else ends[-1]):
        raise ValueError("inconsistent training window")
    if np.any(starts[1:17]<0):
        reasons.append("missing_delete_lock")
    elif starts[0]!=-1 and np.ptp(starts)>width//2:
        reasons.append("unstable_window")
    if reasons!=plan["reasons"]:
        raise ValueError("inconsistent training reasons")
    return reasons


def check_projection(c,w,train,projection):
    """Rebuild each slope from the saved directions, including changing locks."""
    training = _means(c[train],w[train])
    holdout = _means(c[~train],w[~train])
    means = holdout[[0]*17+list(range(1,17))]
    width = 2*max(2, math.ceil(math.sqrt(c.shape[1]-2)/2))
    if projection["protocol"]!=dict(version=1,units="per_time_step",groups_per_split=16,
            train_chains=int(train.sum()),holdout_chains=int((~train).sum()),metric_step=[0,1],
            window_width=width,consecutive=3,min_snr=5.,min_decay_z=2.,max_drift_z=2.,
            max_shape_z=3.,min_cosine=math.sqrt(.75),max_lock_span=width//2,zero_se_ratio=None):
        raise ValueError("wrong sample, grid or thresholds")
    methods = projection["methods"]
    if set(methods)!={"raw","mix25","mix50","mix75","gevp"} or set(projection["selection"])!=set(methods):
        raise ValueError("missing projection method")
    counts = dict(candidates=0, rejected=0, fixed_windows=0, values_checked=0)
    max_error = 0.

    def compare(row, ref):
        nonlocal max_error
        for k,value in ref.items():
            actual = row[k]
            if not np.isfinite(value):
                if actual is not None:
                    raise ValueError("unexpected finite statistic "+k)
                continue
            if type(actual) not in (int,float) or not math.isclose(value,actual,rel_tol=1e-7,abs_tol=2e-10):
                raise ValueError(f"{name}: inconsistent {k} at {row.get('window','training')}")
            max_error = max(max_error,abs(actual-value))
            counts["values_checked"] += 1

    for alpha,name in enumerate(("raw","mix25","mix50","mix75","gevp")):
        method = methods[name]
        plan = projection["selection"][name]
        deleted = plan["deletions"]
        if (len(deleted)!=16 or method["window"]!=plan["window"] or method["vector"]!=plan["vector"]
                or method["alpha"]!=alpha/4):
            raise ValueError("training lock changed")
        plans = [plan]+deleted+[plan]*16
        v = np.array([x["vector"] if x["vector"] is not None else [np.nan]*2 for x in plans])
        if name=="raw" and not np.all(v==[1.,0.]):
            raise ValueError("changed raw operator")
        tr = np.einsum("bi,btij,bj->bt",v[:17],training,v[:17])
        curves = np.einsum("bi,btij,bj->bt",v,means,v)
        windows = method["windows"]
        if len(windows)!=c.shape[1]-width-1:
            raise ValueError("missing scan row")
        for start,row in enumerate(windows,1):
            stats = _diagnostics(tr,training[:,:,0,0],np.full(17,start),width)
            train_fail = _screen(tr[:,start:start+width+1],stats)
            compare(row["train"],{k:stats[k] for k in
                    ("energy","se","drift","drift_se","min_snr","max_shape_z")})
            ref = _diagnostics(curves,means[:,:,0,0],np.full(len(plans),start),width)
            fail = _screen(curves[:,start:start+width+1],ref)
            state = "rejected" if row["train_failures"] or fail else "pass"
            if (row["window"]!=[start,start+width] or row["status"]!=state
                    or fail!=row["holdout_failures"] or train_fail!=row["train_failures"]):
                raise ValueError("inconsistent scan or failure state")
            compare(row,ref)
            counts["fixed_windows"] += 1
        starts = np.array([x["window"][0] if x["window"] else -1 for x in plans])
        for x,i in zip(plans,starts):
            if x["window"] is not None and (i<3 or i>len(windows) or x["window"]!=[i,i+width]):
                raise ValueError("invalid lock")
        start = starts[0]
        reasons = _training_reasons(plan,starts,windows,width,name=="raw",v[:17],training[0,0])
        ref = _diagnostics(curves,means[:,:,0,0],starts,width)
        if start!=-1:
            if any(r["holdout_failures"] for r in windows[start-3:start]):
                reasons.append("holdout_failed")
            if not np.isfinite([ref["se"],ref["drift_se"]]).all():
                reasons.append("invalid_adaptive_jackknife")
            reasons.extend(_slope_failures(ref))
        elif not reasons:
            raise ValueError("missing training lock")
        state = "rejected" if reasons else "candidate"
        if reasons!=method["reasons"] or method["status"]!=state:
            raise ValueError("inconsistent decision")
        if reasons:
            ref["energy"] = np.nan
        compare(method,ref)
        counts["rejected" if reasons else "candidates"] += 1
    return dict(counts,max_abs_difference=max_error)


def audit(folder,ticket_pin,result_pin):
    folder = Path(folder)
    plan = masked.verify(folder,ticket_pin)
    data = (folder/"estimates.json").read_bytes()
    if masked.digest(data)!=result_pin:
        raise ValueError("wrong sealed output")
    result = json.loads(data)
    tags = {str(i) for i in range(plan["cases"])}
    if (result["ticket"]!=ticket_pin or result["status"]!=masked.STATUS or
            set(result["cases"])!=tags or masked.encode(result)!=data):
        raise ValueError("inconsistent case inventory or noncanonical encoding")
    cases = {}
    for tag,c,w,train in masked.samples((folder/"samples.npz").read_bytes(),plan):
        item = result["cases"][tag]
        cases[tag] = dict(projection=check_projection(c,w,train,item["projection"]),
                          spectrum=check_scores(c,w,train,item["spectrum"]))
    return dict(ticket=ticket_pin,result=result_pin,status=masked.STATUS,cases=cases)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("ticket_pin")
    parser.add_argument("result_pin")
    a = parser.parse_args()
    print(json.dumps(audit(a.folder,a.ticket_pin,a.result_pin),allow_nan=False,indent=2))
