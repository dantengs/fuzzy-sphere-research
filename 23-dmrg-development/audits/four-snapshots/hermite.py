"""Sensitivity using only published DMRG endpoints. No reads of candidate points."""
import csv
import sys

from points import point


def cubic(a,b,g,i):
    h = b[0]-a[0]
    x = (g-a[0])/h
    return (1-x)**2*(1+2*x)*a[i]+x*x*(3-2*x)*b[i]+h*x*(1-x)*((1-x)*a[i+1]-x*b[i+1])


def endpoints(rows,coarse):
    pts = []
    for i in "13":
        p = "scan"+i
        u,v = (p,p) if coarse else ("ref"+i,"ab"+i)
        triplet = rows[u,"pair"],rows[v,"current"],rows[v,"stress"]
        if len({q["g"] for q in triplet})!=1:
            raise ValueError("different coupling")
        vals = point(*triplet)
        bound = sum(abs(float(rows[phase,r]["energy"])-float(rows[p,r]["energy"]))*w
                    for phase,r,w in [(u,"pair",1),(v,"current",3),(v,"stress",2)])
        print("source",u,v,"g F dF R dR Delta_S dDelta_S",*vals,"B_F",bound)
        pts.append(vals)
    return pts


def interpolate(a,b):
    lo,hi = a[0],b[0]
    if not lo<hi or not a[1]>0>b[1]:
        raise ValueError("need a positive-to-negative bracket")
    secant = (b[1]-a[1])/(hi-lo)
    # Three Bernstein coefficients of the derivative quadratic.
    if max(a[2],3*secant-a[2]-b[2],b[2])>=0:
        raise ValueError("derivative not certified negative")
    for _ in range(60):
        x = (lo+hi)/2.
        if cubic(a,b,x,1)>0:
            lo = x
        else:
            hi = x
    print("prediction only",x,cubic(a,b,x,5),"secant",secant,"average slope",(a[2]+b[2])/2)


if __name__=="__main__":
    with open(sys.argv[1]) as src:
        rows = {(r["phase"],r["role"]):r for r in csv.DictReader(src)}
    for coarse in (True,False):
        interpolate(*endpoints(rows,coarse))
