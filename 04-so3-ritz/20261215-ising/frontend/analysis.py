"""Offline reweighting of independent, complete chains.

Report complex ratios of sums, connected correlators and paired errors.
No spectral fitting is performed. B1/B2/B3
are consecutive segments of a chain, never independent jackknife units.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from .archive import digest, generation, identity, read, write_json
from .config import check_implementation, readable_versions, validate
from .operators import widths
from .statistics import connected, covariance_factor, influence

BLOCKS = ("B1", "B2", "B3")
STREAM = ("root_seed", "task_id", "chain_id")


def _shapes(cfg):
    p = len(cfg["pairs"])
    u = len({t for pair in cfg["pairs"] for t in pair})
    r = len(cfg["relatives"])
    c = len(widths(cfg["n"]))
    return dict(energy=(1,), m2=(1,), structure=(min(3,cfg["n"]),), spin=(p,c),
                spin_one=(u,c), singlet_one=(u,r), singlet_two=(p,r,r))


def _load(folder):
    folder = Path(folder)
    meta = json.loads((folder/"input.json").read_text(encoding="utf8"))
    if not readable_versions(meta["versions"]):
        raise ValueError("incompatible scientific versions")
    cfg = validate(meta["config"])
    receipt, data = generation(folder)
    if (digest(folder/"input.bin") != meta["input_sha256"] or
            any(receipt[k] != meta[k] for k in ("problem_id","run_id","input_sha256")) or
            identity([meta["problem_id"],meta["versions"],cfg,meta["arrays"]]) != meta["run_id"]):
        raise ValueError("incompatible checkpoint or configuration")
    inp = read(folder/"input.bin")
    check_implementation(meta["versions"],receipt,inp)
    if any(inp[name].tobytes() != meta[name].encode("ascii") for name in ("problem_id","run_id")):
        raise ValueError("incorrect input identity")
    length = cfg["block_length"]
    m = 3*length
    if receipt["schema"] != meta["versions"]["schema"] or receipt["mode"]!="full/-1/-1":
        raise ValueError("incompatible checkpoint schema")
    if receipt["sweep"] != cfg["warmup"] + m*cfg["measure_every"] or receipt["measurements"]!=m:
        raise ValueError("incomplete production chain")

    def array(name, dims, dtype):
        x = data[name]
        if x.shape != dims or x.dtype != np.dtype(dtype) or not np.isfinite(x).all():
            raise ValueError(f"invalid {name} layout or values")
        return x

    w = array("weight",(m,),"f8")
    a = array("accept",(m,),"f8")
    if np.any((w<=0) | (w>1) | (a<0) | (a>1)):
        raise ValueError("invalid reweight or acceptance")
    series = {k:array(k,(m,),"c16") for k in ("energy","m2")}
    if meta["versions"]["implementation"]=="cpp17-chain/4" and "field_sha256" not in data:
        raise ValueError("missing field_sha256")
    if "field_sha256" in data:
        series["field_sha256"] = array("field_sha256",(m,32),"u1")
    sums = {}
    for j,b in enumerate(BLOCKS):
        sl = slice(j*length,(j+1)*length)
        if array(b+"_count",(1,),"i4")[0] != length:
            raise ValueError("wrong block count")
        row = {k:array(b+"_"+k,dims,"c16") for k,dims in _shapes(cfg).items()}
        row["weight"] = float(array(b+"_weight",(1,),"f8")[0])
        if row["weight"]<=0 or row["m2"][0]!=row["structure"][0]:
            raise ValueError("invalid block weight or S_0")
        # Require compatibility with the recorded series, allowing the difference
        # between serial C++ summation and pairwise NumPy summation.
        for k,x in (("weight",w[sl]),("energy",w[sl]*series["energy"][sl]),
                    ("m2",w[sl]*series["m2"][sl])):
            difference = abs(row[k]-x.sum())
            if np.any(difference > (8*length*np.finfo(float).eps)*np.sum(abs(x))):
                raise ValueError(f"{b} {k} inconsistent with series")
        sums[b] = row
    source = {k:cfg[k] for k in STREAM}
    source.update(run_id=meta["run_id"],generation=receipt["generation"],
                  checkpoint_sha256=receipt["sha256"],input_sha256=receipt["input_sha256"],
                  attempt=receipt["attempt"],binary_sha256=receipt["binary_sha256"],
                  blas_sha256=receipt["blas_sha256"])
    return meta,source,sums,dict(weight=w,accept=a,**series)


def _complex(x):
    return {"real":x.real.tolist(), "imag":x.imag.tolist()}


def _error(loo):
    if loo is None:
        return None
    def se(x):
        return np.sqrt((len(x)-1)/len(x)*np.sum((x-x.mean(axis=0))**2,axis=0)).tolist()
    return {"real":se(loo.real), "imag":se(loo.imag)}


def _without_each(x):
    """Prefix and suffix sums avoid subtracting a dominant chain from the total."""
    remaining = np.empty_like(x)
    remaining[0] = 0
    np.cumsum(x[:-1],axis=0,out=remaining[1:])
    remaining[:-1] += np.cumsum(x[:0:-1],axis=0)[::-1]
    return remaining


def _ratios(rows, cfg=None):
    """Always recompute both numerator and denominator in each jackknife sample."""
    count = len(rows)
    weights = np.asarray([b["weight"] for b in rows])
    total = float(weights.sum())
    denom = _without_each(weights) if count>=3 else None
    report = {"weight":total}
    values, deletes = {}, {}
    for key in rows[0]:
        if key=="weight":
            continue
        x = np.stack([row[key] for row in rows])
        num = x.sum(axis=0)
        loo = None
        if denom is not None:
            loo = _without_each(x)/denom.reshape((count,)+(1,)*(x.ndim-1))
        values[key] = num/total
        report[key] = dict(numerator=_complex(num),value=_complex(values[key]),se=_error(loo))
        deletes[key] = loo
    if cfg is not None:
        report["connected"] = {}
        samples = connected(deletes,cfg) if denom is not None else {}
        for key,value in connected(values,cfg).items():
            loo = samples.get(key)
            report["connected"][key] = dict(value=_complex(value),se=_error(loo))
            deletes["connected."+key] = loo
        report["covariance_factors"] = None if denom is None else {
            key:_complex(covariance_factor(loo)) for key,loo in deletes.items()}
    return report,{k:deletes[k] for k in ("energy","m2") if k in deletes}


def _autocorrelation(influence):
    """Positive-lag window for one real influence series, in measurement units."""
    n = len(influence)
    if n<12 or np.all(influence==influence[0]):
        return dict(status="SHORT_OR_CONSTANT", tau_int=None, serial_ess=None)
    x = influence/np.max(abs(influence))
    x -= x.mean()
    var = np.dot(x,x)/n
    tau = .5
    reason = "half_series_limit"
    for lag in range(1,n//2):
        rho = np.dot(x[:-lag],x[lag:])/((n-lag)*var)
        if rho<=0:
            reason = "first_nonpositive_lag"
            break
        tau += rho
        if lag>=5*tau:
            reason = "five_tau_window"
            break
    resolved = reason!="half_series_limit" and n>=50*tau
    return dict(status="EMPIRICAL" if resolved else "SHORT_SERIES",
                tau_int=float(tau),serial_ess=float(n/(2*tau)),termination=reason)


def _kish(w):
    z = w/np.max(w)
    return float(z.sum()**2/(z*z).sum())


def _split_rhat(series):
    """Classical, unranked split R-hat for the sampled (bridge) measure."""
    half = len(series[0])//2
    if len(series)<2 or half<4:
        return dict(status="INSUFFICIENT_DATA",value=None)
    x = np.stack([segment for a in series for segment in (a[:half],a[-half:])])
    if np.all(x==x[:,:1]):
        return dict(status="NO_WITHIN_CHAIN_VARIATION",value=None)
    x = x/np.max(abs(x))
    within = x.var(axis=1,ddof=1).mean()
    if within<=0:
        return dict(status="UNRESOLVED_VARIANCE",value=None)
    between = x.mean(axis=1).var(ddof=1)
    return dict(status="EMPIRICAL",value=float(np.sqrt((half-1)/half + between/within)))


def _checked(inputs):
    """Verify one complete, independent ensemble before any resampling."""
    if not inputs:
        raise ValueError("no chains")
    inputs.sort(key=lambda item:tuple(item[1][k] for k in STREAM))
    basis = inputs[0][0]
    config = {k:v for k,v in basis["config"].items() if k not in STREAM}
    static = {k:v for k,v in basis["arrays"].items() if k!="rng_state"}
    streams, states = set(),set()
    for meta,source,_,_ in inputs:
        if any(source[k]!=inputs[0][1][k] for k in ("binary_sha256","blas_sha256")):
            raise ValueError("mixed executable or BLAS versions")
        if (meta["versions"]!=basis["versions"] or meta["problem_id"]!=basis["problem_id"] or
                {k:v for k,v in meta["config"].items() if k not in STREAM} != config or
                {k:v for k,v in meta["arrays"].items() if k!="rng_state"} != static):
            raise ValueError("mixed problems, plans or input tables")
        uid = tuple(source[k] for k in STREAM)
        state_id = meta["arrays"]["rng_state"]
        if uid in streams or state_id in states:
            raise ValueError("duplicate chain stream")
        streams.add(uid)
        states.add(state_id)
    return inputs


def analyze(folders, top_k=10):
    """Analyze a single problem. Each logical PCG64 stream can contribute once."""
    return _analyze([_load(f) for f in folders],top_k)


def _analyze(inputs,top_k=10):
    inputs = _checked(inputs)
    basis = inputs[0][0]
    config = {k:v for k,v in basis["config"].items() if k not in STREAM}
    per_chain = [row for _,_,row,_ in inputs]
    blocks, deletes = {},{}
    for b in BLOCKS:
        blocks[b],deletes[b] = _ratios([row[b] for row in per_chain],config)
    totals = [{k:sum(row[b][k] for b in BLOCKS) for k in row["B1"]} for row in per_chain]
    combined,_ = _ratios(totals,config)
    drift = {}
    for key in ("energy","m2"):
        drift[key] = {}
        for b in ("B1","B2"):
            delta = blocks["B3"][key]["value"]["real"][0]-blocks[b][key]["value"]["real"][0]
            loo = None if len(inputs)<3 else deletes["B3"][key]-deletes[b][key]
            se = None if loo is None else _error(loo)["real"][0]
            status = "INSUFFICIENT_CHAINS" if se is None else ("ZERO_SE" if not se else "EMPIRICAL")
            drift[key]["B3_minus_"+b] = dict(delta=delta,se=se,z=delta/se if se else None,
                                            status=status)
    diagnostics = []
    for _,source,row,series in inputs:
        w = series["weight"]
        autocorr = {}
        for key in ("energy","m2"):
            mean = combined[key]["value"]["real"][0]
            autocorr[key] = _autocorrelation(w*(series[key].real-mean))
        diagnostics.append(dict(**source,mean_acceptance=float(series["accept"].mean()),
                                block_weights=[row[b]["weight"] for b in BLOCKS],
                                kish_weight_ess=_kish(w),autocorrelation=autocorr))
    mixing = {k:_split_rhat([series[k].real for *_,series in inputs])
              for k in ("energy","m2","weight")}
    result = dict(problem_id=basis["problem_id"],versions=basis["versions"],config=config,
                  spin_order=[name for name,_ in widths(config["n"])],
                  times=sorted({t for pair in config["pairs"] for t in pair}),
                  n_chains=len(inputs),measurements=len(inputs)*3*config["block_length"],
                  blocks=blocks,combined=combined,chains=diagnostics,drift=drift,split_rhat=mixing,
                  influence=influence(inputs,combined,top_k),top_k=top_k,
                  influence_scope=("Descending |h| for h=w*(Re X-mean), ties in stream and "
                                   "zero-based measurement order. Sweep counts completed sweeps. "
                                   "Hypothetical exclusions only. Delta is without_top minus mean. "
                                   "Undefined shares and empty remainders are null."),
                  jackknife="WHOLE_CHAIN" if len(inputs)>=3 else "INSUFFICIENT_CHAINS",
                  kish_weight_ess=_kish(np.concatenate([series["weight"] for *_,series in inputs])),
                  status="UNRESOLVED_LONG_PRODUCT_CERTIFICATE",
                  covariance_scope=("Factors F are centered delete-one estimates times sqrt((n-1)/n). "
                                    "First axis follows chains, across all blocks and targets. "
                                    "Cov(X,Y) = sum_i F[i,X] * conj(F[i,Y])."),
                  scope=("Raw ratios of weighted sums and per-pair connected singlet and phi_para. "
                         "Errors require at least three "
                         "chains and delete whole independent chains. Real and imaginary SE "
                         "are separate. B3 minus B1/B2 drift uses "
                         "paired deletions of the same chains. Classical split R-hat refers to "
                         "the unweighted real series under the sampling measure. Autocorrelation is measured in "
                         "recorded samples of w*(Re X - mean), independently of Kish weight ESS. "
                         "Estimates are empirical. These diagnostics do not establish stationarity, adequate projection, "
                         "time-step convergence or a spectral gap."))
    json.dumps(result,allow_nan=False)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folders",nargs="+",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--top-k",type=int,default=10)
    args = parser.parse_args()
    report = analyze(args.folders,args.top_k)
    if args.output:
        if args.output.exists():
            raise FileExistsError(args.output)
        write_json(args.output,report)
    else:
        print(json.dumps(report,allow_nan=False,indent=2))


if __name__=="__main__":
    main()
