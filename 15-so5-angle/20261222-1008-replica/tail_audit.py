"""Post-unblinding spot check of most influential measurement pairs, with no sample removal."""
import sys
from pathlib import Path
import numpy as np
from paths import archive,old,save,verify,require
sys.path[:0]=list(map(str,[old/'p03',old/'p07/audit',old/'scalar_pairs/v1']))
from audit import direct
from sampler import log_prob
from validation.path import bridges
out=Path(sys.argv[1]); part=int(sys.argv[2])
idx=[(12,147),(10,234),(10,271)]
checks=[]
for k in range(part,12,5):
    i,t=idx[k//4]; swap=k%4>=2; s=k%2
    b=[]
    for j in (s,s^int(swap)):
        data=archive.generation(Path('sample1/chains')/str(i+32*j))[1]
        b.append(data['layers'][t].copy());del data
    x=np.concatenate([b[0][:100],b[1][100:]])
    physical=x[:,None,:,:]
    allbranches=np.broadcast_to(physical,(200,3,10,10)).copy()
    allbranches[99]=np.asarray(bridges(5,.9))@x[99]
    l,w=log_prob(allbranches)
    offsets=list(range(7))
    truth=direct(x,offsets)
    kind='swap' if swap else 'paths'
    with np.load(f'{kind}{i%5}/p{i:02}/{kind}.npz') as f:
        err={key:verify(truth[label],f[key][s,t,offsets],key) for label,key in [('one','a'),('late','b'),('two','M')]}
        err['log']=verify(l,f['log'][s,t],'W');err['r']=verify(w,f['w'][s,t],'r')
    checks.append(dict(i=i,measurement=t,swapped=swap,member=s,error=err,bridge_fraction=float(w)))
save(out/'audit.json',dict(passed=True,checks=checks))
