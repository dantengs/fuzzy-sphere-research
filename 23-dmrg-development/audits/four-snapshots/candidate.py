"""Cross-check a measured N12 candidate and its same-g wider rerun when present."""
from pathlib import Path
import csv
import math
import sys

from hermite import cubic
from points import point


def compare(d):
    states = ("pair","current","stress")
    endpoints = [point(d["ref"+i,"pair"],d["ab"+i,"current"],d["ab"+i,"stress"]) for i in "13"]
    prior = None
    for tag in ("final","wider"):
        keys = [(tag+s,r) for s,r in zip("pjt",states)]
        if not all(k in d for k in keys):
            print(tag,"incomplete")
            continue
        rows = [d[k] for k in keys]
        if len({r["g"] for r in rows})!=1 or not all(r["N"]=="12" for r in rows):
            raise ValueError("mixed endpoints")
        p = point(*rows)
        g,f,df,r,dr,y,dy = p
        energy = [float(rows[0]["energy"]),float(rows[1]["energy"]),
                  float(rows[2]["energy"]),float(rows[0]["energy_S"])]
        label = [max(float(rows[0]["L2"]),0)/2,
                 max(float(rows[1]["L2"])-2,0)/4+max(float(rows[1]["C2"])-3,0)/3,
                 max(float(rows[2]["L2"])-6,0)/6+max(float(rows[2]["C2"]),0)/2,
                 max(float(rows[0]["L2_S"]),0)/2]
        print(tag,[row["job"] for row in rows],"g F dF R dR Delta_S dDelta_S",p)
        print("max weight proxy 0 J T S",label)
        print("fixed M labels+drift+spectral",all(a["labels"]==a["stable"]=="True" for a in rows)
              and abs(r)<=1.e-4)
        print("measured minus endpoint cubics F and Delta_S",f-cubic(*endpoints,g,1),
              y-cubic(*endpoints,g,5))
        print("one-step forecast",g-f/df,y-dy*f/df)
        if prior:
            old,before = prior
            if g!=old[0]:
                raise ValueError("different coupling")
            e = [a-b for a,b in zip(energy,before)]
            d = energy[1]-energy[0]
            ro,yo = old[3],old[5]
            for name,diff,weights in (
                ("F",f-old[1],(1,-3,2,0)),
                ("R",r-ro,((1+ro)/d,-(3+ro)/d,2/d,0)),
                ("Delta_S",y-yo,((yo-2)/d,-yo/d,0,2/d))):
                terms = [a*b for a,b in zip(weights,e)]
                if not abs(math.fsum(terms)-diff)<1.e-12:
                    raise ArithmeticError(name)
                print(name,"delta B contributions",diff,math.fsum(map(abs,terms)),terms)
        prior = p,energy


if __name__=="__main__":
    with Path(sys.argv[1]).open() as src:
        compare({(row["phase"],row["role"]):row for row in csv.DictReader(src)})
