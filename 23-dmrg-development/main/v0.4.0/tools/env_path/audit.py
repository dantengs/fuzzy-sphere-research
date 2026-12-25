"""Matched sweep checks for the optional path dispatcher. No solver imports."""
import json
import math


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def distance(a,b):
    need(len(a)==len(b)>0 and all(map(math.isfinite,(*a,*b))),"quantity mismatch")
    return max(abs(x-y) for x,y in zip(a,b))


def compare(base,test):
    first,old=base
    current,new=test
    need(len(old)==len(new)==len(first["steps"])==len(current["steps"])==2,"missing sweep")
    delta={k:distance(first["measured"][k],current["measured"][k]) for k in ("energy","slope","L2")}
    for x,y in zip(first["edges"],current["edges"]):
        for k in ("energy","L2"):
            delta[k]=max(delta[k],distance(x[k],y[k]))
    for a,b,x,y in zip(first["steps"],current["steps"],old,new):
        need(all(a[k]==b[k] for k in ("tiles","batches","large","rect_tiles","aux_tiles","physical_tiles")),
             "projection count changed")
        need(x["direction"]==y["direction"] and x["cap"]==y["cap"]
             and len(x["records"])==len(y["records"]),"different sweep")
        for p,q in zip(x["records"],y["records"]):
            need(all(p[k]==q[k] for k in ("k","size","npaths","method","napply")),"local solve changed")
            for k in ("aux","residual","loss"):
                if k!="loss" or k in p or k in q:
                    delta[k]=max(delta.get(k,0.),distance(p[k],q[k]))
    need(max(delta.values())<1e-8,"changed observables")
    return delta
