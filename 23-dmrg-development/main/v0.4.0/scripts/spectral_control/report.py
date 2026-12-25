"""Replay calibrated spectra and cap sensitivity using only archived DMRG measurements."""
import argparse
import csv
import io
import json
import sys

from inputs import BASE,OUT,SNAP,RAW,members,snapshot
from decision import TARGET,MATCH,assemble,classify,require
from evidence import spectra

sys.path[:0]=[str(BASE/"scripts"/k) for k in ("cal14","calibration")]
from resolution import ROLES,TARGETS
from response import rows_to_point
from scalar import tangent,validate_point
from budget import contributions,digest,LABELS,read


def point(tracks,caps):
    """No slope-based correction is used to pass the measured matching gate."""
    checks,eligible=assemble(tracks,caps)
    if not eligible or any(t[-1].get("stable") is not True or t[-1].get("action","finish")!="finish"
                           for t in tracks.values()):
        return checks,None
    obs=validate_point(rows_to_point([tracks[role][-1] for role in ROLES]))
    return checks,obs


def projection(p):
    """At one finite g, return two *local* root estimates and the R tangent of Delta_S."""
    p=validate_point(p)
    require(abs(p["dF"])>1e-8,"singular F slope")
    value=tangent(p)
    return dict(g_R=p["g"]-p["R"]/p["dR"],g_F=p["g"]-p["F"]/p["dF"],
                Delta_S_tangent=value,slope_ratio=p["dDelta_S"]/p["dR"])


def decompose(name,low,high):
    """Exact endpoint change of the local estimators, using the lower cap ratio first."""
    a,b=map(projection,(low,high))
    rows=contributions(name,high,low)
    table={r["observable"]:r for r in rows}
    for r in rows:
        r["slope_term"]=0.
    terms={k:table["Delta_S"][k]-a["slope_ratio"]*table["R"][k] for k in LABELS}
    remainder=(a["slope_ratio"]-b["slope_ratio"])*high["R"]
    change=b["Delta_S_tangent"]-a["Delta_S_tangent"]
    require(abs(sum(terms.values())+remainder-change)<2e-13,"inconsistent root displacement")
    rows.append(dict(point=name,g=low["g"],observable="Delta_S_tangent",**terms,
                     signed_error=change,sum_abs=sum(map(abs,terms.values()))+abs(remainder),
                     slope_term=remainder))
    return rows


def run12(name):
    path=BASE/"results_cluster/calibration_n12/dmrg"
    doc=read(path/"reports"/(name+".json"))
    require(doc["N"]==12 and doc["quality"]["matching_screen"] and len(doc["folders"])==3
            and all(digest(path/f)==sha for f,sha in doc["inputs"].items()),"bad N12 input")
    tracks={}
    for folder,role in zip(doc["folders"],ROLES):
        worker=read(path/folder/role/"result.json")
        rows=worker["rows"]
        require(worker["identity"]["job"]==doc["jobs"][role] and
                rows[-1]==doc["rows"][len(tracks)] and rows[-1]["action"]=="finish",
                "N12 worker identity mismatch")
        tracks[role]=rows
    return tracks


def diagnostic(name,n,role,job,rows,cap,closed):
    row=rows[-1]
    check=classify(role,rows,cap)
    return dict(name=name,N=n,g=row["g"],role=role,job=job,closed=closed,
                M=row["M"],cap=cap,actual=row.get("actual"),sweeps=row["sweeps"],
                **{k:v for k,v in check.items() if k!="leak_limit"},
                leakage_upper=check["leak_limit"][0],
                S_leakage_upper=check["leak_limit"][1] if role=="pair" else None)


def handoff16(snap):
    """Snapshot means partial observations remain partial even on later replays."""
    out=[]
    for s in snap["items"][3:]:
        p,role,rows=s["plan"],s["role"],s["rows"]
        require(p["N"]==16 and p["name"]==s["name"] and p["revision"]==snap["revision"] and
                all(r["g"]==p["g"] for r in rows) and p["settings"]["keep_one"] and
                s["ncommit"]==len(rows)*(2 if role=="pair" else 1),"changed N16 snapshot")
        closed=bool(s.get("terminal"))
        if closed:
            require(s["terminal"]==rows[-1] and s["result_identity"]==str(s["job"]) and
                    s["timer"]["returncode"]==0,"missing N16 terminal measurement")
        out.append(diagnostic(s["name"],16,role,str(s["job"]),rows,p["caps"][role][-1],closed))
        require(out[-1]["labels"]==rows[-1]["labels"],"inconsistent angular labels")
    return out


def tables():
    require(tuple(TARGET)==ROLES and tuple((l*(l+1),c) for l,c in TARGET.values())==TARGETS,
            "changed quantum numbers")
    snap=snapshot((OUT/SNAP).read_bytes())
    runs,costs=spectra(members(RAW.read_bytes()),snap)
    diag=handoff16(snap)
    points={}
    fixed=[]
    for n,group in ((12,{k:run12(k) for k in ("final","wider")}), (14,runs)):
        for name,tracks in group.items():
            if n==12:
                caps=(3000,8000) if name=="final" else (4500,12000)
                jobs=read(BASE/f"results_cluster/calibration_n12/dmrg/reports/{name}.json")["jobs"]
            else:
                caps=(8000,24000) if name=="fine" else (6000,16000)
                jobs=dict(zip(ROLES,{"original":("44792","44618","44710"),
                     "a":("44817","44815","44816"),"b":("44817","44815","44816"),
                     "standard":("44792","44618","44816"),"fine":("44827","44825","44826")}[name]))
            limits=dict(zip(ROLES,(*caps,caps[1])))
            for role in ROLES:
                diag.append(diagnostic(name,n,role,jobs[role],tracks[role],limits[role],True))
            checks,p=point(tracks,limits)
            if p is None:
                require(name=="original" and checks["stress"]["action"]=="repeat","unexpected rejection")
                continue
            points[name]=p
            fixed.append(dict(name=name,N=n,pair_M=caps[0],JT_M=caps[1],g=p["g"],**p["energy"],
                              **{"d_"+k:v for k,v in p["slope"].items()},
                              **{k:p[k] for k in ("F","dF","gap_J","gap_T","gap_S","Delta_T","R",
                                                  "dR","Delta_S","dDelta_S")},
                              matched=abs(p["R"])<=MATCH,**projection(p)))
    terms=[]
    for key,a,b in (("N12_raise","final","wider"),("N14_raise","standard","fine"),
                    ("N14_methods","a","b")):
        terms.extend(decompose(key,points[a],points[b]))
    return dict(returns=diag,points=fixed,changes=terms,costs=costs)


def replay(write=False):
    for name,rows in tables().items():
        path=OUT/(name+".csv")
        buf=io.StringIO()
        w=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        data=buf.getvalue().encode()
        if write and not path.exists():
            with path.open("xb") as out:
                out.write(data)
        require(path.read_bytes()==data,"different table "+name)
        print(name,len(rows),digest(path))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    replay(p.parse_args().write)
