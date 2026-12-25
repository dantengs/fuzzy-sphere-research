"""Extend the 20:57 cut for the newly complete N12 group. Keep the original snapshot."""
from pathlib import Path
import csv,json,numpy as np
d=Path(__file__).parent
name='pilot_N12_g0p9_theta18p40_zeros'
prev=json.loads((d.parent/'chains.json').read_bytes())
new=json.loads((d/'chains.json').read_bytes())
assert len(new)==16 and all(x['group']==name for x in new)
assert {x['chain'] for x in new}==set(range(16))
overlap=[x for x in prev if x['group']==name]
assert len(overlap)==7 and all(x in new for x in overlap)
allrows=[x for x in prev if x['group']!=name]+new
assert len(allrows)==1536
for k in ('run_id','input_sha256','attempt','job','checkpoint','rng','final_field','field_sequence','decisions_sha','energy_sha','m2_sha'):
    assert len({x[k] for x in allrows})==len(allrows)
with (d/'chain_index.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(new[0]))
    writer.writeheader()
    writer.writerows(allrows)
with np.load(d.parent/(name+'.npz')) as old,np.load(d/(name+'.npz')) as curr:
    assert curr['ids'].tolist()==list(range(16))
    for k in old.files:assert np.array_equal(old[k],curr[k][old['ids']])
def sums(x):
    return np.stack([x.sum(axis=0)]+[np.delete(x,i,axis=0).sum(axis=0) for i in range(16)])
def jk(x):
    return float(x[0]),float(np.sqrt(15)*np.std(x[1:]))
def estimates(group,path):
    with np.load(path/(group+'.npz')) as z:
        assert z['ids'].tolist()==list(range(16))
        def total(k):return sums(sum(z['B%d_'%j+k] for j in (1,2,3)).real)
        w=total('weight')
        out={k:jk(total(k)[:,0]/w) for k in ['energy','m2']}
        cfg=json.loads((d.parent/'snapshot.json').read_bytes())['groups'][group]['cfg']
        delta=np.diff(cfg['pairs'],axis=1).ravel()
        t=np.unique(delta)*cfg['dt']
        for j,k in [(0,'phi_perp'),(3,'current_J'),(6,'tensor_T')]:
            y=total('spin')[:,:,j]/w[:,None]
            avg=np.stack([y[:,delta==i].mean(axis=1) for i in np.unique(delta)],axis=1)
            for tag,lo,hi in [('a',.48,.80),('b',.60,1.)]:
                idx=(t>=lo-1e-10)&(t<=hi+1e-10)
                x=t[idx]-t[idx].mean()
                obs=avg[:,idx]
                out[k+'_'+tag]=jk(-np.log(obs)@x/(x@x)) if np.all(obs>0) else (None,None)
        return out
hot=estimates(name.replace('zeros','gaussian'),d.parent)
cold=estimates(name,d)
with (d/'N12_g0p9_18p40.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['quantity','gaussian','se_hot','zeros','se_cold','cold_minus_hot','se_diff'])
    for k,(x,sx) in hot.items():
        y,sy=cold[k]
        delta=(y-x,np.hypot(sx,sy)) if None not in (x,y) else (None,None)
        writer.writerow([k,x,sx,y,sy,*delta])
        print(k,x,sx,y,sy,*delta)
