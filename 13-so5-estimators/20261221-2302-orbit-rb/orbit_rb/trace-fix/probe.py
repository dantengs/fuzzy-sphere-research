"""Check the replacement process wrapper on only the first approved input."""
from pathlib import Path
import os
import sys

import numpy as np
from frontend import archive
from orbit import evaluate,require
from trace import source,PLAN

data,inp=source()
b=data["layers"][:1]
(original,_),f,_=evaluate(Path(__file__).with_name("measure"),inp,sys.argv[2],b)
rss=int(Path(os.environ["ORBIT_RSS"]).read_text().strip())
require(rss>0 and np.all(f>0),"first-row RSS or weight")
checks={}
for k,v in dict(one=data["singlet_one"][0,11::-1],late=data["singlet_one"][0,11:],
                two=data["singlet_two"][0],jm=data["components"][0,:,9:12],
                j=data["spin"][0,:,3],energy=data["energy"][0],ratio=data["weight"][0]).items():
    x=original[k][0]
    require(x.shape==v.shape,"first-row layout")
    checks[k]=float(np.max(np.abs(x-v)/np.maximum(1.,np.abs(v))))
    require(checks[k]<PLAN["strict"],"first-row agreement")
archive.write_json(Path(sys.argv[1])/"probe.json",dict(index=0,peak_kib=rss,errors=checks,passed=True))
print("PASS WRAPPER FIRST ROW",flush=True)
