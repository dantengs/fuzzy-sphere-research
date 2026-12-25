"""Diagnostics for ratios of sums. Samples are in stream, then time order."""
import numpy as np

from .operators import widths


def connected(values, cfg):
    """Use the same cuts for both one-point means, also in each resample.

    The late insertion is already the adjoint for these Hermitian operators.
    Conjugating its complex estimate again would change the finite-sample result.
    """
    pairs = np.asarray(cfg["pairs"])
    early, late = np.searchsorted(np.unique(pairs),pairs).T
    phi = [name for name,_ in widths(cfg["n"])].index("phi_para")
    s = values["singlet_one"]
    p = values["spin_one"][...,phi]
    return dict(singlet=values["singlet_two"] - s[...,late,:,None]*s[...,early,None,:],
                phi_para=values["spin"][...,phi] - p[...,late]*p[...,early])


def covariance_factor(x):
    """First axis indexes the same deleted chains for all targets and blocks."""
    return np.sqrt((len(x)-1)/len(x)) * (x-x.mean(axis=0))


def influence(inputs, combined, top_k):
    """Rank by absolute real influence. Never change the primary estimates."""
    if type(top_k) is not int or top_k < 1:
        raise ValueError("top_k must be a positive integer")
    cfg = inputs[0][0]["config"]
    per_chain = 3*cfg["block_length"]
    w = np.concatenate([series["weight"] for *_,series in inputs])
    report = {}
    for key in ("energy","m2"):
        x = np.concatenate([series[key].real for *_,series in inputs])
        mean = combined[key]["value"]["real"][0]
        h = w*(x-mean)
        magnitude = abs(h)
        # Scaling cancels from the shares and keeps the square representable.
        scaled = magnitude/(magnitude.max() or 1.)
        order = np.argsort(-magnitude,kind="stable")[:max(5,top_k)]
        top = []
        for index in order[:top_k]:
            chain, i = divmod(int(index),per_chain)
            _,source,_,series = inputs[chain]
            field = series.get("field_sha256")
            top.append(dict(run_id=source["run_id"],chain_id=source["chain_id"],
                            measurement=i,sweep=cfg["warmup"]+(i+1)*cfg["measure_every"],
                            weight=float(w[index]),real=float(x[index]),h=float(h[index]),
                            field_sha256=None if field is None else field[i].tobytes().hex()))
        sensitivity = {}
        for k in sorted({1,5,top_k}):
            selected = order[:k]
            keep = np.ones(len(w),dtype=bool)
            keep[selected] = False
            # Sum the remaining terms directly, even for one dominant sample.
            value = float((w[keep]*x[keep]).sum()/w[keep].sum()) if keep.any() else None
            sensitivity[str(k)] = dict(
                count=len(selected),weight_share=float(w[selected].sum()/w.sum()),
                abs_h_share=float(scaled[selected].sum()/scaled.sum()) if scaled.any() else None,
                h2_share=float((scaled[selected]**2).sum()/(scaled**2).sum()) if scaled.any() else None,
                without_top=value,delta=None if value is None else value-mean)
        report[key] = dict(mean=mean,top=top,sensitivity=sensitivity)
    return report
