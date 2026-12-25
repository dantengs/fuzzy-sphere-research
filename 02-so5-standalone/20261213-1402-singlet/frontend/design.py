"""Choose measurement windows and a common projection depth from pilot chains."""
import math

from .config import validate


_PILOTS = ("pilot","pilot_deep","pilot_deeper")


def _times(cfg):
    length = cfg["slices"]
    if length % 2 or any(a+b!=length for a,b in cfg["pairs"]):
        raise ValueError("expected even slices and individually centered pairs")
    if not math.isfinite(length*cfg["dt"]):
        raise ValueError("nonfinite projection length")
    times = [(b-a)*cfg["dt"] for a,b in cfg["pairs"]]
    if any(t<=prev for prev,t in zip([0]+times,times)):
        raise ValueError("expected positive strictly increasing physical separations")
    return times


def _point(base, name, padding, factor=1, init="gaussian"):
    """Pad both boundaries, then refine the entire grid at fixed physical times."""
    pairs = [[(a+padding)*factor,(b+padding)*factor] for a,b in base["pairs"]]
    cfg = dict(base,task_id=f"{base['task_id']}.{name}",chain_id=0,init_mode=init,
               slices=(base["slices"]+2*padding)*factor,pairs=pairs,relatives=list(base["relatives"]),
               dt=base["dt"] if factor==1 else base["dt"]/factor)
    if _times(validate(cfg))!=_times(base):
        raise ValueError("grid transformation changed physical separations")
    return cfg


def pilot_configs(base, rules):
    times = _times(validate(base))
    if rules["padding"]<=0 or not 3<=rules["window"]<=len(times):
        raise ValueError("expected positive padding and a full pilot window")
    return {name:_point(base,name,d*rules["padding"]) for d,name in enumerate(_PILOTS)}


def compare_gaps(left, right, z):
    """Compare two fits from independent chain sets."""
    if left["status"]!="PASS" or right["status"]!="PASS":
        return dict(status="FIT_FAILED")
    delta = right["gap"]-left["gap"]
    se = math.hypot(left["se"],right["se"])
    return dict(status="PASS" if abs(delta)<=z*se else "GAP_MISMATCH",delta=delta,se=se)


def choose(curves_by_point, configs, rules):
    """Veto inconsistent plateaus, then use the latest passing window per channel."""
    from .plateau import fit, window_conflict

    if set(configs)!=set(_PILOTS) or configs.keys()!=curves_by_point.keys():
        raise ValueError("expected all three pilot points")
    pilot = configs["pilot"]
    times = _times(pilot)
    channels = curves_by_point["pilot"].keys()
    for d,name in enumerate(_PILOTS):
        cfg,curves = configs[name],curves_by_point[name]
        if (any(cfg[k]!=pilot[k] for k in ("n","g","dt","relatives")) or
                cfg["slices"]!=pilot["slices"]+2*d*rules["padding"] or
                _times(cfg)!=times or curves.keys()!=channels):
            raise ValueError("inconsistent pilot configurations or channels")
        if any(c.ndim!=2 or c.shape[1]!=len(times) for c in curves.values()):
            raise ValueError("expected pilot curves with one column per pair")

    width = rules["window"]
    choices = {}
    last = {1:{},2:{}}
    for ch in channels:
        candidates,conflicts = [],[]
        for start in range(len(times)-width+1):
            window = slice(start,start+width)
            indices = list(range(start,start+width))
            fits = {p:fit(times[window],curves_by_point[p][ch][:,window],rules) for p in _PILOTS}
            comparisons = []
            for d in (1,2):
                check = compare_gaps(fits[_PILOTS[d-1]],fits[_PILOTS[d]],rules["z"])
                comparisons.append(dict(depth=d,**check))
            candidates.append(dict(indices=indices,times=times[window],fits=fits,comparisons=comparisons))
        for p in _PILOTS:
            windows = ((c["indices"],c["fits"][p]) for c in candidates)
            conflict = window_conflict(windows,rules["z"])
            if conflict:
                conflicts.append(dict(point=p,**conflict))
        choices[ch] = dict(candidates=candidates,conflicts=conflicts)
        if not conflicts:
            for candidate in candidates:
                for check in candidate["comparisons"]:
                    if check["status"]=="PASS":
                        # Do not prefer a short pair contradicted at the same
                        # window by a resolved, deeper pilot measurement.
                        if check["depth"]==1 and candidate["comparisons"][1]["status"]=="GAP_MISMATCH":
                            check["veto"] = "DEEPER_MISMATCH"
                            continue
                        last[check["depth"]][ch] = candidate["indices"]
    # Use one production depth for all channels. A tie favors the shorter run.
    depth = 2 if len(last[2])>len(last[1]) else 1
    for ch,choice in choices.items():
        choice.update(depth=depth,status="PASS" if ch in last[depth] else "NO_PLATEAU",
                      indices=last[depth].get(ch,[]))
    return choices


def production_configs(base, rules, selection):
    """Retain the registered grid or the union of passing windows on fresh streams."""
    times = _times(validate(base))
    depths = {s["depth"] for s in selection.values()}
    if depths not in ({1},{2}) or any(type(s["depth"])!=int for s in selection.values()):
        raise ValueError("expected one common pilot depth")
    keep = set()
    for result in selection.values():
        indices = result["indices"]
        if result["status"]=="NO_PLATEAU" and not indices:
            continue
        if (result["status"]!="PASS" or len(indices)!=rules["window"] or not indices
                or any(type(i)!=int or not 0<=i<len(times) for i in indices)
                or indices!=list(range(indices[0],indices[0]+len(indices)))):
            raise ValueError("invalid pilot window")
        keep.update(indices)
    if not keep:
        raise ValueError("no passing pilot windows")
    # Retention never grants a fit or changes the registered window.
    indices = range(len(times)) if rules.get("retain_full_grid",False) else sorted(keep)
    prod = dict(base,pairs=[base["pairs"][i] for i in indices],
                warmup=rules["warmup"],block_length=rules["block_length"])
    padding = depths.pop()*rules["padding"]
    grids = (("base",padding,1),("half",padding,2),("deep",padding+rules["padding"],1))
    points = {}
    for grid,pad,factor in grids:
        for label,init in (("hot","gaussian"),("cold","zeros")):
            name = f"{grid}_{label}"
            points[name] = _point(prod,name,pad,factor,init)
    return points
