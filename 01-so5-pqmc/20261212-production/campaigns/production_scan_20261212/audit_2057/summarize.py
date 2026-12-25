"""Offline analysis of independently regenerated weighted sums. ED is never an input."""
from pathlib import Path
import json, csv, math, hashlib, tarfile, collections
import numpy as np
here=Path(__file__).resolve().parent
def read(name):
    return json.loads((here/name).read_bytes())
def put(name,rows):
    with (here/name).open('w',encoding='utf-8-sig',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)
def H(b):
    return hashlib.sha256(b).hexdigest()
def jk(x):
    if x is None: return None,None
    return float(x[0]),float(x[1:].std(ddof=0)*np.sqrt(len(x)-2))
def sums(x):
    return np.stack([x.sum(axis=0)]+[np.delete(x,i,axis=0).sum(axis=0) for i in range(16)])
def calc(cfg,d,blocks):
    def total(key):
        return sums(sum(d['B%d_'%b+key] for b in blocks).real)
    w=total('weight')
    out={k:total(k)[:,0]/w for k in ('energy','m2')}
    struct=total('structure')
    out['S1/S0']=struct[:,1]/struct[:,0]
    intervals=np.diff(np.array(cfg['pairs']),axis=1)[:,0]
    lags,counts=np.unique(intervals,return_counts=True)
    assert len(lags)==36 and np.all(counts==4)
    t=lags*cfg['dt']
    corr=total('spin')/w[:,None,None]
    channels=['phi_perp','dphi','ddphi','current_J','dJ','phi_para','tensor_T','dT']
    for j,k in enumerate(channels):
        if k=='phi_para':continue
        y=np.stack([corr[:,intervals==lag,j].mean(axis=1) for lag in lags],axis=1)
        for window,start,end in [('a',.48,.8),('b',.60,1.0)]:
            use=(t>=start-1.e-10)&(t<=end+1.e-10)
            piece=y[:,use]
            dx=t[use]-t[use].mean()
            out[k+'_'+window]=-(np.log(piece)@dx)/np.dot(dx,dx) if (piece>0).all() else None
    return out
def diff(x,y):
    return None if x is None or y is None else x-y
def put_est(row,k,x):
    row[k],row[k+'_se']=jk(x)
snap=read('snapshot.json')
G=snap['groups']
src=read('chains.json')
expected={(name,int(i)) for name,g in G.items() for i,st in g['states'].items() if st=='COMPLETE'}
assert {(x['group'],x['chain']) for x in src}==expected and len(src)==len(expected)
for key in ['run_id','input_sha256','attempt','job','checkpoint','rng','final_field','field_sequence','decisions_sha','energy_sha','m2_sha']:
    assert len({x[key] for x in src})==len(src)
manifest=(here/'nas_runtime_manifest_20261212.json').read_bytes()
assert H(manifest)=='256a806d0e00be78795bfad29c76a5ec54b96191ddb1be90368aa56382d984f0'
pins={Path(x['path']).stem:x['sha256'] for x in json.loads(manifest)['files'] if '/configs/pilot' in x['path']}
assert len(pins)==320 and all(G[k]['config_sha256']==v for k,v in pins.items())
with tarfile.open(here/'receipts_20261212.tar.gz') as t:
    receipts={Path(p).parts[-3]:H(t.extractfile(p).read()) for p in t.getnames() if '/audit/' in p and p.endswith('.json')}
    assert set(receipts)==set(pins) and all(G[k]['receipt_sha256']==v for k,v in receipts.items())
    plans=json.load(t.extractfile('pilot_remaining_batches/sha256.json'))
    assert len(plans)==19 and all(H(t.extractfile('pilot_remaining_batches/'+k).read())==v for k,v in plans.items())
put('chain_index.csv',src)
summary=[]
index={}
incomplete=[]
for name,g in G.items():
    cfg=g['cfg']
    n=cfg['n']
    theta=round(cfg['dt']*cfg['slices'],2)
    ids=sorted(int(i) for i,st in g['states'].items() if st=='COMPLETE')
    incomplete.append(dict(group=name,N=n,g=cfg['g'],theta=theta,dt=cfg['dt'],init=cfg['init_mode'],warmup=cfg['warmup'],verified=len(ids),planned=16,complete_ids=' '.join(map(str,ids))))
    if len(ids)!=16:continue
    with np.load(here/(name+'.npz'),allow_pickle=False) as data:
        assert data['ids'].tolist()==ids
        agg=calc(cfg,data,[1,2,3])
        early,late=[calc(cfg,data,[i]) for i in [1,3]]
    row=dict(group=name,N=n,g=cfg['g'],theta=theta,dt=cfg['dt'],init=cfg['init_mode'],warmup=cfg['warmup'],chains=len(ids))
    for k,x in agg.items():
        put_est(row,k,x)
        put_est(row,k+'_B3_B1',diff(late[k],early[k]))
        if k.endswith('_b'):put_est(row,k[:-2]+'_b_a',diff(x,agg[k[:-2]+'_a']))
    index[(n,cfg['g'],theta,cfg['dt'],cfg['init_mode'],cfg['warmup'])]=row
    summary.append(row)
summary.sort(key=lambda r: (r['warmup'],r['N'],r['g'],r['theta'],-r['dt'],r['init']))
put('groups.csv',summary)
put('coverage.csv',incomplete)
rows=[]
for (n,g,th,dt,init,warm),base in index.items():
    cases=[]
    if init=='gaussian':cases.append(('cold-hot',(n,g,th,dt,'zeros',warm)))
    if dt==.04 and th!=23.04:cases.append(('deeper-base',(n,g,18.4 if th==13.76 else 23.04,dt,init,warm)))
    if dt==.04 and th==18.4:cases.append(('halfdt-base',(n,g,th,.02,init,warm)))
    if warm==1600:cases.append(('warm3200-1600',(n,g,th,dt,init,3200)))
    for typ,target in cases:
        if target not in index:continue
        b=index[target]
        for k in agg:
            delta=se=z=None
            if base[k] is not None and b[k] is not None:
                delta=b[k]-base[k]
                se=math.hypot(b[k+'_se'],base[k+'_se'])
                z=delta/se if se>0 else None
            rows.append(dict(N=n,g=g,contrast=typ,quantity=k,base=base['group'],other=b['group'],delta=delta,se=se,z=z))
put('contrasts.csv',rows)
print(snap['stamp'],len(src),len(summary),len(rows))
print('job lines',collections.Counter(x['job_lines'] for x in src),'resumed',collections.Counter(x['resumed'] for x in src))
print('max qr, projector, condition',*[max(x[k] for x in src) for k in ('qr','projector','condition')])
for row in summary:
    if row['theta']==23.04 or row['g']==1 and row['dt']==.04:
        print(row['group'],*(('%8.5f +/- %.5f'%(row[k],row[k+'_se'])) if row[k]!=None else '-' for k in ('energy','m2','phi_perp_a','current_J_a','current_J_b','tensor_T_a')))
