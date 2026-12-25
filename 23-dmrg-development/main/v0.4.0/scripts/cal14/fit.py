"""Equal-weight affine fit in N, using just the four published coupling coefficients."""
import csv
from decimal import Decimal
import json
from pathlib import Path
import sys


def fit(x, target):
    n = Decimal(len(x))
    centre = sum(x)/n
    mean = sum(x.values())/n
    slope = sum((i-centre)*(y-mean) for i,y in x.items())/sum((i-centre)**2 for i in x)
    a = mean-slope*centre
    return dict(intercept=float(a),slope=float(slope),prediction=float(a+target*slope),
                residuals={str(i):float(y-a-slope*i) for i,y in x.items()})


def predict():
    with Path(__file__).with_name("public.csv").open(encoding="utf-8") as f:
        data = list(csv.DictReader(f))
    g = {int(d["N"]):Decimal(d["g"]) for d in data}
    if len(data)!=4 or list(g)!=[6,8,10,12]:
        raise ValueError("need exactly the public N=6,8,10,12 inputs")
    r = fit(g,14)
    r["leave_future_out"] = []
    for k in (10,12):
        q = fit({n:y for n,y in g.items() if n<k},k)
        r["leave_future_out"].append(dict(N=k,prediction=q["prediction"],
            published=float(g[k]),miss=float(g[k])-q["prediction"]))
    r.update(centre=r["prediction"],upper=r["prediction"]+.04,lower=r["prediction"]-.04,
             public=data)
    return r


if __name__=="__main__":
    result = predict()
    print(json.dumps(result,indent=2))
    if len(sys.argv)>1:
        with Path(sys.argv[1]).open("x",encoding="utf-8",newline="\n") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
