"""Per-return diagnostics for the existing half-filled SO(5) spectroscopy channels.

Pure functions, without a solver, reference energies, cluster access or automatic
resubmission. A caller supplies rows from ONE validated worker, in input order.
"""
from math import isfinite


# |Lz| and the quadratic Spin(5) Casimir in the production convention.
TARGET = {"pair":(0,0), "current":(1,3), "stress":(2,0)}
DRIFT = 5e-5
LABEL = .01
MATCH = 1e-4


def require(ok,reason):
    if not ok:
        raise ValueError(reason)


def label_errors(role,row):
    spin,c = TARGET[role]
    count = 2 if role=="pair" else 1
    for key in ("energy","slope","L2","C2"):
        values = row[key]
        require(len(values)==count and all(isfinite(v) for v in values),"invalid "+key)
    e = row["energy"]
    require(count==1 or e[1]>e[0],"unordered roots")
    require(type(row["M"]) is int and row["M"]>0 and isfinite(row["g"]) and row["g"]>0,
            "invalid scale")
    require(type(row["sweeps"]) is int and row["sweeps"]>=2 and row["sweeps"]%2==0,
            "incomplete return")
    if "noise" in row:
        require(len(row["noise"])==2 and all(isfinite(v) and v>=0 for v in row["noise"]),
                "invalid noise")
    require(abs(row.get("norm",1.)-1.)<1e-8 and abs(row.get("norm_error",0.))<1e-8 and
            abs(row.get("reconstruction",0.))<1e-8,
            "incorrect normalization or auxiliary reconstruction")
    if "aux" in row and count==1:
        penalty = 8. if role=="stress" else 0.
        require(abs(row["aux"]-e[0]-penalty*row["C2"][0])<1e-8,"wrong physical energy")
    diff = [v-spin*(spin+1) for v in row["L2"]]
    require(min(diff)>-1e-8 and min(row["C2"])>-1e-8,"impossible quantum label")
    return max(map(abs,diff)), max(abs(v-c) for v in row["C2"]), [
        min(1.,max(0.,v)/(2*(spin+1))) for v in diff]


def classify(role,rows,cap):
    """Distinguish cap change, further iteration, and failed target identification.

    The angular weight bounds use fixed Lz and normalized states. They do not
    bound root identity inside a sector, or the errors of energies and gaps.
    """
    require(role in TARGET and rows and type(cap) is int and cap>0,"need one valid channel")
    row = rows[-1]
    prev = rows[-2] if len(rows)>1 else None
    dl,dc,leak = label_errors(role,row)
    require(row["M"]<=cap and row.get("dot",2) in (1,2),"outside schedule")
    if prev is not None:
        label_errors(role,prev)
        require(prev["g"]==row["g"] and prev["M"]<=row["M"],"different coupling or decreasing cap")
    two = row.get("dot",2)==2
    same = bool(prev and row["M"]==prev["M"] and two and prev.get("dot",2)==2)
    if same:
        require(row["sweeps"]==prev["sweeps"]+2,"nonconsecutive full returns")
    delta = max(abs(x-y) for x,y in zip(prev["energy"],row["energy"])) if same else None
    if same and row.get("drift") is not None:
        require(abs(delta-row["drift"])<1e-12,"inconsistent recorded drift")
    labels = dl<LABEL and dc<LABEL
    quiet = bool(delta is not None and delta<=DRIFT)
    # On a capacity increase the outbound sweep of the *previous* return may
    # have noise. Its measured endpoint and the entire last return must be clean.
    clean = not any(row.get("noise",())) and (not prev or prev.get("noise",(0.,0.))[-1]==0.)
    if row["M"]<cap:
        action = "next_cap"
    elif not two or not clean or not same:
        action = "strict_return"
    elif not quiet:
        action = "repeat" if labels else "track_target"
    elif not labels:
        # The tag is a request for a controlled sensitivity test, not a
        # diagnosis that increasing M will necessarily select the right state.
        action = "check_sector" if dc>=LABEL or max(leak)>=1. else "check_cap"
    else:
        action = "eligible"
    return dict(action=action,eligible=action=="eligible",labels=labels,quiet=quiet,
                comparable=same,drift=delta,L2_error=dl,C2_error=dc,leak_limit=leak)


def assemble(tracks,caps):
    """Screen each channel before calculating a physical point. Never select g by S."""
    require(set(TARGET)==set(tracks)==set(caps) and all(tracks.values()),"missing channel")
    require(len({rows[-1]["g"] for rows in tracks.values() if rows})==1,"mixed coupling")
    checks = {role:classify(role,tracks[role],caps[role]) for role in TARGET}
    return checks,all(q["eligible"] for q in checks.values())
