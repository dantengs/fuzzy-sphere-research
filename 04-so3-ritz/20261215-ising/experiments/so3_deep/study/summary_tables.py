"""Fixed tabulations. Read only already authorized raw trial/review records."""
from fractions import Fraction
import math

from artifacts import csv_data, need


def table(rows):
    keys=list(rows[0])
    need(all(list(r)==keys for r in rows))
    return csv_data([keys]+[list(r.values()) for r in rows])


def codes(items):
    return "|".join(map(str,items))


def at(values,i):
    return values[i] if values is not None and len(values)>i else None


def boundary_record(n,raw):
    ch=raw["channels"]
    est=raw["estimates"]
    need(est["n"]==n)
    a,j,t=[ch[k]["energy"] for k in "SJT"]
    rec=dict(N=n,series=raw.get("mode") or raw["kind"],depth=raw.get("depth",8),
             cut=raw["cut"],leg=raw.get("leg"),E0=a[0],ES=at(a,1),EJ=j[0],ET=t[0])
    rec.update({k:est[k] for k in ("s","j","t","DeltaS_J","DeltaS_T","ratio")})
    for k in "SJT":
        rec["rank_"+k]=ch[k]["rank"]
        rec["added_"+k]=codes(ch[k]["added"])
    for k,i,l in (("S",0,"0"),("S",1,"S"),("J",0,"J"),("T",0,"T")):
        rec["variance_"+l]=at(ch[k]["variance"],i)
    rec.update(flags=codes(est["flags"]),sensitivity=codes(raw["sensitivity"]))
    return rec


def boundary(sets):
    allrows=[]
    primary=[]
    separate=[]
    cap=[]
    for a in sets:
        n=a["n"]
        rows=[boundary_record(n,r) for r in a["rows"]]
        allrows.extend(rows)
        focus={r["series"]:r for r in rows if r["leg"] in (0,None)
               and r["cut"]==1.e-8 and r["depth"]==8}
        main=dict(N=n)
        for label in ("parent","inside","outside","total","split","common","base","plus2","full"):
            for key in ("s","j","t","DeltaS_J","DeltaS_T","flags"):
                main[label+"_"+key]=focus.get(label,{}).get(key)
        primary.append(main)
        if n<=8:
            for name in ("base","plus2","full"):
                cap.append(focus[name])
        for start,stop in (("parent","inside"),("parent","outside"),("parent","total"),
                           ("parent","split"),("inside","split")):
            before,after=focus[start],focus[stop]
            effect=dict(N=n,before=start,after=stop)
            for key in ("E0","ES","EJ","ET","s","j","t","DeltaS_J","DeltaS_T"):
                x,y=before[key],after[key]
                effect["change_"+key]=y-x if x is not None and y is not None else None
            contributions=[None]*3
            if effect["change_DeltaS_J"] is not None:
                # Exact decomposition at the new denominator.
                d,j=before["DeltaS_J"],after["j"]
                contributions=[2*effect["change_ES"]/j,-d*effect["change_EJ"]/j,
                               (d-2)*effect["change_E0"]/j]
                # The condition number grows when j is small or cancellations
                # occur. Check the algebra from the original roots in Q.
                e0,es,ej=[Fraction(before[k]) for k in ("E0","ES","EJ")]
                f0,fs,fj=[Fraction(after[k]) for k in ("E0","ES","EJ")]
                r=2*(es-e0)/(ej-e0)
                exact=2*(fs-f0)/(fj-f0)-r
                need((2*(fs-es)-r*(fj-ej)+(r-2)*(f0-e0))/(fj-f0)==exact)
                scale=(sum(map(abs,contributions))+abs(d)+abs(after["DeltaS_J"])
                       +(abs(d)+2)*(abs(effect["change_E0"])+abs(effect["change_EJ"])
                                      +abs(before["j"]))/j)
                need(abs(math.fsum(contributions)-effect["change_DeltaS_J"])<=64*math.ulp(1.)*scale)
            for k,v in zip(("ES_term","EJ_term","E0_term"),contributions):
                effect[k]=v
            effect.update(before_flags=before["flags"],after_flags=after["flags"])
            separate.append(effect)
    need(len(allrows)==972 and len(primary)==10 and len(separate)==50 and len(cap)==18)
    return {"all.csv":table(allrows),"main.csv":table(primary),"effects.csv":table(separate),
            "explicit.csv":table(cap)}


def extended64(x):
    """x86 extended precision, 64 significant bits. Physical inputs are normal."""
    if not x:
        return Fraction(0)
    # Use a base-two frexp on the rounded approximation, and correct an
    # exponent carry if an exact quotient lies just below a binade boundary.
    power=math.frexp(float(abs(x)))[1]
    if abs(x)<Fraction(2)**(power-1):
        power-=1
    quantum=Fraction(2)**(power-64)
    return round(x/quantum)*quantum


def coordinates(e0,es,ej):
    def gap(x):
        return None if x is None or e0 is None else extended64(Fraction(x)-Fraction(e0))
    s,j=gap(es),gap(ej)
    ratio=None
    if s is not None and j is not None and min(s,j)>0:
        ratio=float(extended64(2*s/j))
    return [e0,es,ej,None if s is None else float(s),None if j is None else float(j),ratio]


def population(row):
    a,j=[row["channels"][k] for k in ("S","J")]
    e0=at(a["energy"],0)
    es=at(a["energy"],1)
    ej=at(j["energy"],0)
    s,jgap,d=coordinates(e0,es,ej)[3:]
    return dict(pop_E0=e0,pop_ES=es,pop_EJ=ej,pop_s=s,pop_j=jgap,pop_DeltaS_J=d,
                pop_rank_S=a["rank"],pop_rank_J=j["rank"],pop_flags=codes(a["flags"]+j["flags"]))


def paired_record(rep,row,control):
    stats=row["statistics"]
    u=stats["uncertainty"] or {}
    flags=row["flags"]
    main=(row["depth"],row["cut"],row["mode"],row["batch"])==(8,1.e-8,"joint","pooled")
    q=stats["full"]
    w=q["values"]
    a,b=[row["diagnostics"]["channels"][k]["energy"] for k in "SJ"]
    values=coordinates(at(a,0),at(a,1),at(b,0))
    need((w is None and values[-1] is None) or w==values)
    # Preserve any available full-sample roots even for incomplete triples.
    w=values
    rec=dict(N=rep["n"],depth=row["depth"],cut=row["cut"],mode=row["mode"],batch=row["batch"],
             main=int(main),resolved=int(row["resolved"]),flags=codes(flags),
             batch_status=codes(rep["reasons"]) if main else None,
             accepted=int(rep["accepted"]) if main else None,
             reported=(rep["report"] or {}).get("value") if main else None,
             reported_se=(rep["report"] or {}).get("se") if main else None,
             replica_z=rep["replicate_z"] if main else None,
             rank_S=q["ranks"][0],rank_J=q["ranks"][1],
             blocks=len(stats["deletions"]["patterns"]),failed_blocks=len(stats["failures"]))
    for i,k in enumerate(("E0","ES","EJ","s","j","DeltaS_J")):
        rec[k]=at(w,i)
        rec["se_"+k]=at(u.get("se"),i)
        rec["bias_"+k]=at(u.get("bias"),i)
    covariance=u.get("covariance")
    for i,j,name in ((0,0,"00"),(0,1,"0S"),(0,2,"0J"),(1,2,"SJ"),(3,4,"sj")):
        rec["cov_"+name]=covariance[i][j] if covariance else None
    for key in ("gap_correlation","delta_se","separate_sector_se","no_covariance_se"):
        rec[key]=u.get(key)
    c=u.get("fieller",{})
    rec.update(fieller=c.get("kind"),limit1=at(c.get("limits"),0),limit2=at(c.get("limits"),1))
    rec.update(population(control))
    delta=rec["DeltaS_J"]
    d0=rec["pop_DeltaS_J"]
    se=rec["se_DeltaS_J"]
    diff=delta-d0 if None not in (delta,d0) else None
    supported=row["resolved"] and (not main or rep["accepted"])
    rec.update(delta_minus_pop=diff,offset_sigma=diff/se if supported and diff is not None and se else None)
    return rec


def paired(sets):
    rows=[]
    main=[]
    deleted=[]
    for assessment,rep in sets:
        n=assessment["n"]
        need(rep["n"]==n)
        control={(d["depth"],d["cut"]):d for d in assessment["population"]}
        need(len(control)==24)
        for line in rep["rows"]+rep["replicates"]:
            rec=paired_record(rep,line,control[line["depth"],line["cut"]])
            rows.append(rec)
            if rec["main"]:
                main.append(rec)
                for r in line["statistics"]["deletions"]["patterns"]:
                    tab=dict(N=n,group=r["id"],rank_S=r["ranks"][0],rank_J=r["ranks"][1],
                             flags=codes(r["flags"]))
                    for j,k in enumerate(("E0","ES","EJ","s","j","DeltaS_J")):
                        tab[k]=at(r["values"],j)
                    deleted.append(tab)
    need(len(rows)==500 and len(main)==10 and len(deleted)==1280)
    return {"all.csv":table(rows),"main.csv":table(main),"deletions.csv":table(deleted)}
