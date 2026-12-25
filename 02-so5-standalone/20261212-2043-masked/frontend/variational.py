"""Held-out two-operator GEVP diagnostics for PQMC pilot chains.

All rows refer to a single channel, geometry and physical parameter set.
The first matrix index is the late adjoint, the second the early insertion.
Do not combine historical scalar estimates with new off-diagonal measurements.
"""
import math

import numpy as np

from .analysis import _without_each
from .statistics import covariance_factor

_EPS = 64*np.finfo(float).eps


def _ratios(group, count):
    w = np.asarray(group["weight"])
    x = np.asarray(group["numerator"])
    streams = group["streams"]
    if isinstance(streams, (str, bytes)) or any(
            not (isinstance(s, str) and s.strip() or
                 isinstance(s, (int, np.integer)) and not isinstance(s, bool) and s >= 0)
            for s in streams):
        raise ValueError("expected explicit stream identifiers")
    if (w.shape != (len(streams),) or len(w)<3 or x.shape != (len(w),count,2,2)
            or w.dtype.kind not in "iuf" or x.dtype.kind not in "iufc"
            or not np.isfinite(w).all() or np.any(w<=0) or not np.isfinite(x).all()):
        raise ValueError("expected at least three finite weighted 2x2 chains per set")

    def deletions(a):
        return np.concatenate((a.sum(axis=0,keepdims=True), _without_each(a)))

    return deletions(x.astype(complex))/deletions(w.astype(float))[:,None,None,None]


def _train(c, t0, td, info):
    """Solve in a diagonally scaled basis using only training matrices."""
    pair = c[:,[t0,td]]
    h = .5*pair + .5*pair.conj().swapaxes(-1,-2)
    info["skew_max_abs"] = np.max(abs(pair-h),axis=(0,2,3)).tolist()
    diagonal = np.diagonal(h[:,0],axis1=1,axis2=2).real
    if np.any(diagonal<=0):
        info["status"] = "NONPOSITIVE_METRIC_DIAGONAL"
        return
    scale = np.sqrt(diagonal)
    h = h/scale[:,None,:,None]/scale[:,None,None,:]
    values, basis = np.linalg.eigh(h[:,0])
    if not np.isfinite(values).all():
        raise FloatingPointError
    rank = (abs(values)>_EPS*abs(values).max(axis=1,keepdims=True)).sum(axis=1)
    info.update(metric_eigenvalues=values[0].tolist(),metric_rank=int(rank[0]),
                min_rank=int(rank.min()),metric_min=float(values[:,0].min()))
    if np.any(rank<2):
        info["status"] = "UNRESOLVED_METRIC"
        return
    if np.any(values[:,0]<0):
        info["status"] = "INDEFINITE_METRIC"
        return
    whitening = basis/np.sqrt(values)[:,None,:]
    reduced = whitening.conj().swapaxes(1,2) @ h[:,1] @ whitening
    lam, u = np.linalg.eigh(reduced)
    if not np.isfinite(lam).all():
        raise FloatingPointError
    gap = lam[:,1]-lam[:,0]
    info.update(eigenvalues=lam[0].tolist(),min_separation=float(gap.min()))
    if np.any(lam[:,1]<=0) or np.any(gap<=_EPS*abs(lam).max(axis=1)):
        info["status"] = "UNRESOLVED_MODE"
        return
    vectors = (whitening @ u[:,:,1:])[:,:,0]/scale
    if not np.isfinite(vectors).all():
        raise FloatingPointError
    info.update(status="SOLVED",vector=[[float(v.real),float(v.imag)] for v in vectors[0]])
    return vectors


def _error(x, n):
    # Rows: pooled, n training deletions, then independent validation deletions.
    # Never centre or scale the two jackknives as if they were a single sample.
    def se(rows):
        return np.hypot.reduce(covariance_factor(rows),axis=0)

    return np.hypot(se(x[1:n+1]),se(x[n+1:]))


def _estimate(x, n):
    return dict(value=float(x[0]),se=float(_error(x,n)))


def _diagnose(curve, times, window, n, rules):
    """Use raw held-out projections, including the unsymmetrized imaginary part."""
    i,j = window[0],window[-1]
    x = curve.real
    se = _error(x,n)
    im_se = _error(curve.imag,n)
    resolved = se>_EPS*abs(x[0])
    snr = np.divide(x[0],se,out=np.zeros_like(se),where=resolved)
    result = dict(status="UNRESOLVED",signal=x[0].tolist(),signal_se=se.tolist(),
                  imag=curve[0].imag.tolist(),imag_se=im_se.tolist(),
                  snr=[float(r) if ok else None for r,ok in zip(snr,resolved)])
    fit = slice(i,j+2)
    if np.any(x[:,fit]<=0):
        result["reason"] = "NONPOSITIVE_CORRELATOR"
        return result, {}
    dt = np.diff(times[fit])
    slopes = np.log1p(-np.diff(x[:,fit],axis=1)/x[:,i+1:j+2])/dt
    primary = slopes[:,:-1].mean(axis=1)
    shifted = slopes[:,1:].mean(axis=1)
    tail = slopes[:,-1]
    outputs = dict(original=primary,shifted=shifted,tail=tail,
                   shift_drift=shifted-primary,tail_drift=tail-primary)
    result.update(effective=slopes[0].tolist(),effective_se=_error(slopes,n).tolist(),
                  **{k:_estimate(v,n) for k,v in outputs.items()})
    floor = _EPS*(1/dt + abs(slopes).max(axis=0))
    if np.any(slopes<=0):
        result["reason"] = "NONPOSITIVE_SLOPE"
    elif (not resolved[fit].all() or np.any(_error(slopes,n)<=floor)
          or result["original"]["se"]<=floor[:-1].mean()
          or result["shifted"]["se"]<=floor[1:].mean()):
        result["reason"] = "UNRESOLVED_ERROR"
    elif rules is None:
        result["status"] = "DIAGNOSTIC"
    elif np.any(snr[fit]<rules["min_snr"]):
        result["reason"] = "LOW_SNR"
    elif np.any(abs(curve[0,fit].imag)>rules["z"]*im_se[fit]+_EPS*x[0,fit]):
        result["reason"] = "IMAGINARY_SIGNAL"
    elif any(result[k]["se"]>rules["max_relative_se"]*result[k]["value"]
             or result[k]["value"]<=rules["z"]*result[k]["se"]
             for k in ("original","shifted","tail")):
        result["reason"] = "LOW_PRECISION"
    else:
        a,b = np.triu_indices(len(dt),1)
        delta = slopes[:,a]-slopes[:,b]
        # Anticorrelated slopes can leave their mean far better resolved
        # than any individual interval. Test the paired drifts themselves.
        primary_floor = floor[:-1].mean()
        if np.any(abs(delta[0])>rules["z"]*_error(delta,n)+floor[a]+floor[b]):
            result["reason"] = "NONFLAT"
        elif abs(outputs["tail_drift"][0])>rules["z"]*result["tail_drift"]["se"]+primary_floor+floor[-1]:
            result["reason"] = "TAIL_DRIFT"
        elif abs(outputs["shift_drift"][0])>rules["z"]*result["shift_drift"]["se"]+primary_floor+floor[1:].mean():
            result["reason"] = "SHIFT_DRIFT"
        else:
            result["status"] = "CONSISTENT"
    return result, outputs


def analyze(training, validation, times, t0, td, window, *, rules=None):
    """Train at integer indices t0 < td and check a fixed held-out window.

    Each group contains independent stream IDs, positive summed weight per
    chain, and (chain, time, 2, 2) sums of weighted matrices. 'original' and
    'shifted' average adjacent slopes, shifting by one grid point. 'tail' is
    the first slope after the window. Only the central training vector acts
    on validation deletions. Retrain each time a training chain is deleted.

    With no rules there is no statistical acceptance decision. Optional
    min_snr, z and max_relative_se screen this pilot only. A diagnostic
    estimate in an unresolved row must not be used as a production result.
    """
    t = np.asarray(times)
    window = list(window)
    if (t.ndim!=1 or t.dtype.kind not in "iuf" or not np.isfinite(t).all()
            or np.any(t<=0) or np.any(np.diff(t.astype(float))<=0)
            or any(type(i) is not int for i in [t0,td,*window])
            or not 0<=t0<td<len(t) or len(window)<3 or window[0]<0
            or window[-1]+1>=len(t) or window!=list(range(window[0],window[-1]+1))):
        raise ValueError("expected positive times, ordered GEVP indices and contiguous window with tail")
    if rules is not None:
        keys = ("min_snr","z","max_relative_se")
        if not isinstance(rules,dict) or any(
                type(rules.get(k)) not in (int,float) or not math.isfinite(rules[k])
                or rules[k]<=0 for k in keys):
            raise ValueError("invalid pilot rules")
        rules = {k:rules[k] for k in keys}

    t = t.astype(float)
    result = dict(status="UNRESOLVED",times=t.tolist(),t0=t0,td=td,
                  window=window,rules=rules,training={})
    try:
        with np.errstate(over="raise",divide="raise",invalid="raise",under="ignore"):
            train = _ratios(training,len(t))
            held = _ratios(validation,len(t))
            streams = [str(s) for g in (training,validation) for s in g["streams"]]
            if len(set(streams))!=len(streams):
                raise ValueError("duplicate stream within or across chain sets")
            n = len(train)-1
            result.update(n_training=n,n_validation=len(held)-1)
            data = np.concatenate((np.broadcast_to(held[0],train.shape),held[1:]))
            result["baseline"], base = _diagnose(data[:,:,0,0],t,window,n,rules)
            v = _train(train,t0,td,result["training"])
            if v is None:
                result["reason"] = result["training"]["status"]
                return result
            v = np.concatenate((v,np.broadcast_to(v[0],(len(held)-1,2))))
            terms = v.conj()[:,None,:,None]*data*v[:,None,None,:]
            curve = terms.sum(axis=(2,3))
            norm = abs(terms).sum(axis=(2,3))
            fraction = np.divide(abs(curve),norm,out=np.zeros_like(norm),where=norm>0)
            result.update(signal_fraction=fraction[0].tolist(),
                          min_signal_fraction=fraction.min(axis=0).tolist())
            if np.any(fraction[:,window[0]:window[-1]+2]<=_EPS):
                result["reason"] = "CANCELLATION"
                return result
            result["optimized"], opt = _diagnose(curve,t,window,n,rules)
            if opt and base:
                result["optimized_minus_baseline"] = {k:_estimate(opt[k]-base[k],n) for k in opt}
            result["status"] = result["optimized"]["status"]
            if result["status"]=="UNRESOLVED":
                result["reason"] = result["optimized"]["reason"]
    except (FloatingPointError,np.linalg.LinAlgError):
        return dict(status="UNRESOLVED",reason="NUMERICAL_FAILURE")
    return result
