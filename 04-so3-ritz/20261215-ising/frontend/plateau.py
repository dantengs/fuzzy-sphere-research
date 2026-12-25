"""Fixed-window effective gaps from reflection-centred PQMC measurements.

Rows are the pooled estimate, then one deletion per complete chain in STREAM
order. All operators and time pairs share that ordering. A PASS is an empirical
window diagnostic at this projection depth and time step.
"""
import math

import numpy as np

from . import analysis
from .operators import widths
from .statistics import connected, covariance_factor


def series(folders):
    """Read each chain once, using the same archive checks as offline analysis."""
    return from_inputs([analysis._load(f) for f in folders])


def from_inputs(inputs):
    """Consume loaded whole chains, returning the first sorted config and curves."""
    inputs = analysis._checked(inputs)
    cfg = inputs[0][0]["config"]
    last = 0
    for a,b in cfg["pairs"]:
        if a+b != cfg["slices"] or b-a <= last:
            raise ValueError("expected centred pairs with strictly increasing positive separation")
        last = b-a
    if len(inputs)<3:
        raise ValueError("whole-chain errors require at least three chains")
    return cfg, _curves(inputs,cfg)


def _curves(inputs, cfg):
    def sums(key):
        x = np.stack([sum(row[b][key] for b in analysis.BLOCKS) for _,_,row,_ in inputs])
        return np.concatenate((x.sum(axis=0,keepdims=True),analysis._without_each(x)))

    denom = sums("weight")
    ratios = {}
    for key in ("spin","spin_one","singlet_one","singlet_two"):
        x = sums(key)
        ratios[key] = x/denom.reshape((-1,)+(1,)*(x.ndim-1))
    subtracted = connected(ratios,cfg)
    curves = {name:ratios["spin"][...,i] for i,(name,_) in enumerate(widths(cfg["n"]))}
    curves["phi_para"] = subtracted["phi_para"]
    for i,k in enumerate(cfg["relatives"]):
        curves[f"singlet_{k}"] = subtracted["singlet"][...,i,i]
    if any(not np.isfinite(x).all() for x in curves.values()):
        raise ValueError("nonfinite correlator")
    return curves


def _se(x):
    """Norm of the paired jackknife factors, excluding the pooled row."""
    return np.hypot.reduce(covariance_factor(x[1:]),axis=0)


def _flatness(m, floor, z):
    """Most stringent pairwise contrast, with the same deletion on both sides."""
    worst = None
    for i in range(m.shape[1]-1):
        delta = m[:,i,None] - m[:,i+1:]
        se = _se(delta)
        limit = z*se + floor[i] + floor[i+1:]
        excess = abs(delta[0])-limit
        j = int(np.argmax(excess))
        if worst is None or excess[j]>worst["excess"]:
            worst = dict(intervals=[i,i+1+j],delta=float(delta[0,j]),se=float(se[j]),
                         limit=float(limit[j]),excess=float(excess[j]))
    return worst


def window_conflict(windows, z):
    """Return the worst excess among passing windows on the same pilot chains."""
    passed = [(indices,f) for indices,f in windows if f["status"]=="PASS"]
    if len(passed)<2:
        return None
    indices,fits = zip(*passed)
    estimates = np.array([[f["gap"],*f["delete_gaps"]] for f in fits]).T
    floor = np.array([f["roundoff"] for f in fits])
    check = _flatness(estimates,floor,z)
    if check["excess"]>0:
        check["windows"] = [indices[i] for i in check.pop("intervals")]
        return check
    return None


def fit(times, curve, rules):
    """Equal-weight constant fit to adjacent log ratios in one supplied window.

    times are physical separations (b-a)*dt. The slope, fitted mean and every
    slope contrast are recomputed for each paired deletion. No inverse of a
    noisy covariance matrix is needed. z is a pointwise screen, with no global
    confidence level assigned to the collection of contrasts.
    """
    def reject(status):
        return dict(status=status,gap=None,se=None,**details)

    details = {}
    try:
        controls = [rules[k] for k in ("min_snr","z","max_relative_se")]
        if any(type(x) not in (int,float) or not math.isfinite(x) or x<=0 for x in controls):
            return reject("INVALID_RULES")
        min_snr,z,max_relative_se = map(float,controls)
    except (KeyError,TypeError,OverflowError):
        return reject("INVALID_RULES")
    try:
        t = np.asarray(times)
        x = np.asarray(curve)
        if t.ndim!=1 or t.dtype.kind not in "iuf":
            return reject("INVALID_TIMES")
        if x.ndim!=2 or x.shape[1]!=len(t) or x.dtype.kind not in "iufc":
            return reject("INVALID_CURVE")
        t = t.astype(float,copy=False)
        x = x.astype(complex,copy=False)
    except (ValueError,TypeError,OverflowError):
        return reject("INVALID_INPUT")
    if len(t)<3:
        return reject("INSUFFICIENT_TIMES")
    if not np.isfinite(t).all() or np.any(t<=0) or np.any(np.diff(t)<=0):
        return reject("INVALID_TIMES")
    if len(x)<4:
        return reject("INSUFFICIENT_CHAINS")
    if not np.isfinite(x).all():
        return reject("NONFINITE_CURVE")
    details.update(times=t.tolist(),n_chains=len(x)-1,signal=x[0].real.tolist(),imag=x[0].imag.tolist())
    if np.any(x.real<=0):
        return reject("NONPOSITIVE_CORRELATOR")

    # A guard for unresolved binary64 variation, not a statistical error.
    eps = 64*np.finfo(float).eps
    try:
        with np.errstate(over="raise",divide="raise",invalid="raise",under="ignore"):
            real_se,imag_se = _se(x.real),_se(x.imag)
            details.update(signal_se=real_se.tolist(),imag_se=imag_se.tolist())
            if np.any(real_se<=eps*x[0].real):
                return reject("UNRESOLVED_SIGNAL_SE")
            snr = x[0].real/real_se
            details.update(snr=snr.tolist())
            if np.any(snr<min_snr):
                return reject("LOW_SNR")
            if np.any(abs(x[0].imag)>z*imag_se+eps*x[0].real):
                return reject("IMAGINARY_SIGNAL")

            dt = np.diff(t)
            m = np.log1p(-np.diff(x.real,axis=1)/x.real[:,1:])/dt
            m_se = _se(m)
            details.update(effective=m[0].tolist(),effective_se=m_se.tolist())
            if np.any(m<=0):
                return reject("NONPOSITIVE_EFFECTIVE_GAP")
            floor = eps*(1/dt + m.max(axis=0))
            estimates = m.mean(axis=1)
            gap,se = estimates[0],_se(estimates)
            if np.any(m_se<=floor) or se<=floor.mean():
                return reject("UNRESOLVED_GAP_SE")
            contrast = _flatness(m,floor,z)
            details.update(contrast=contrast,relative_se=float(se/gap))
            if contrast["excess"]>0:
                return reject("NONFLAT")
            if gap<=z*se:
                return reject("UNRESOLVED_GAP")
            if se/gap>max_relative_se:
                return reject("LARGE_RELATIVE_SE")
            return dict(status="PASS",gap=float(gap),se=float(se),delete_gaps=estimates[1:].tolist(),
                        roundoff=float(floor.mean()),**details)
    except FloatingPointError:
        return reject("NUMERICAL_FAILURE")
