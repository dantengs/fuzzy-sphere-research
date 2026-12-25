import json,os
from pathlib import Path
from validation import physical_audit as audit
import numpy as np
d=Path(os.environ['D'])/"results"
for n in (8,12):
 with np.load(d/f"n{n}_blocks.npz") as z:
  w=z["weight"].sum(1)
  for ch in ('dJ','tensor_T'):
   x=z[ch].sum(1).real
   x=(x+x.swapaxes(2,3))*.5
   names=json.loads((d/f"n{n}_{ch}.json").read_bytes())['order']
   with np.load(d/f"n{n}_{ch}.npz") as raw: v=raw["v"]
   print(n,ch,'invalid',dict(zip(names,np.isnan(v).any(-1).sum(0).tolist())),flush=True)
   vals=np.array([audit._directions(x[left],w[left],names) for left,right in audit._draws(n,128,256,8192)])
   bad=~np.isclose(v,vals,equal_nan=True,rtol=1e-7,atol=1e-9)
   print("different entries",bad.sum(),"replicates",bad.any((1,2)).sum())
   for j,key in enumerate(names):
    miss=bad[:,j].any(1)
    if not miss.any():continue
    i=np.flatnonzero(miss)[0]
    indices=[int(r) for r in key if r.isdigit()]
    print(key,'mismatched rows',int(miss.sum()),'active coordinates',int(bad[:,j,indices].sum()),'all mismatches NaN vs zero',np.all(np.isnan(vals[:,j][bad[:,j]])&(v[:,j][bad[:,j]]==0.)),'example',i,v[i,j],vals[i,j],flush=True)

