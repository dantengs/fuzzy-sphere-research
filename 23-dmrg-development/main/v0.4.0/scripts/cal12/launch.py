"""N=12 from the three smaller public couplings. No input from any N=12 run."""
import csv
from decimal import Decimal
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"cal14"))
from fit import fit


def forecast():
    with Path(__file__).with_name("lower.csv").open(encoding="utf-8") as f:
        raw = list(csv.DictReader(f))
    g = {int(i["N"]):Decimal(i["g"]) for i in raw}
    if len(raw)!=3 or list(g)!=[6,8,10]:
        raise ValueError("fit requires only N=6,8,10")
    p = fit(g,12)
    x = p["prediction"]
    # Equal-weight least squares on an evenly spaced grid.
    if abs(x-float((-2*g[6]+g[8]+4*g[10])/3))>1e-14:
        raise ValueError("wrong affine extrapolation")
    back = fit({i:v for i,v in g.items() if i<10},10)
    grid = {f"scan{i}":x+0.015*i for i in range(4)}
    return dict(p,public=raw,grid=grid,miss10=float(g[10])-back["prediction"])


def launch(tag):
    from plans import create, initial
    from policy import need, read, save

    p = forecast()
    if tag=="fit":
        save("fit.json",p)
        print(json.dumps(p,indent=2))
        return
    need(read("fit.json")==p,"changed fit")
    if tag in ("small","warm"):
        create(tag,*initial(tag),parent="small" if tag=="warm" else None,
               sectors_only=True,edge=True,proof="fit.json")
    else:
        create(tag,12,p["grid"][tag],single=[1000,2000,4000],pair=[1600,3000],
               first=960,extra=1300,sectors_only=True,edge=True,proof="fit.json")


if __name__=="__main__":
    if len(sys.argv)>1:
        launch(sys.argv[1])
    else:
        print(json.dumps(forecast(),indent=2))
