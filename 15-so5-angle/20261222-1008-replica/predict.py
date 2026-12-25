"""No access to ED, old predictions, or truth. One frozen operator, no adaptation."""
from pathlib import Path
from datetime import datetime,timezone
import sys,time
from paths import save,read,archive,require,spec,verify
from estimate import *
start=time.perf_counter()
out=Path(sys.argv[1]); base=Path(sys.argv[2]); fitfile=Path(sys.argv[3])/'trained.npz'
with np.load(fitfile) as tr:
    c=float(tr['c']); F=basis(c)
    require(np.array_equal(tr['vec'],operators()),'operator changed')
    training=set(tr['fields'])
    c_se=float(se(tr['c_loo']))
reg=read(base/'inputs.json')
jobs=[];seen=set(); resources=[];pairs=[];times=[];original=[];sample_ids=[]
for k in range(5):
    part=read(base/f'part{k}.json')
    require(part['ids']==list(range(k,64,5)) and part['workers']==len(part['ids']) and
            part['node'].split('.')[0]==f'example-node-384-{k}','invalid launch')
    jobs.append(part['job'])
require(len(set(jobs))==5,'distinct jobs')
def load_pair(mode,i):
    folder=Path(mode+str(i%5)); p=folder/f'p{i:02d}'
    j=read(folder/'complete.json'); check=read(p/'checked.json')
    require(j['mode']==mode and j['pairs']==list(range(i%5,32,5)) and
            check['passed'] and check['max_error']<2.e-8 and check['ids']==[i,i+32],'path check')
    if mode=='paths':
        for ch,r in zip((i,i+32),check['provenance']):
            require(r['run_id']==reg[str(ch)]['run_id'] and r['slurm']['JOB_ID']==jobs[ch%5],'worker identity')
            resources.append({k:r[k] for k in ('wall_s','user_s','sys_s','max_rss_kib','node')})
    with np.load(p/(mode+'.npz')) as f:
        require(np.array_equal(f['ids'],[i,i+32]) and f['M'].shape==(2,288,12,8,8),'per pair shape')
        if mode=='paths':
            ids=[x.tobytes().hex() for x in f['fields'].reshape(-1,32)]
            require(not seen.intersection(ids) and not training.intersection(ids),'collision')
            seen.update(ids)
            sample_ids.extend(ids)
            times.append(f['accept'])
        return {k:f[k] for k in ['a','b','M','w','log']}
def sub(d,sl):
    return {k:t[:,sl] for k,t in d.items()}
def sliced(d,sl):
    return {k:t[sl] for k,t in d.items()}
sums=[]; blocks=[[],[],[]]; costs=np.zeros(5)
def raw_sums(d):
    w=d['w']
    return dict(w=w.sum(1),a=np.einsum('ct,ctij->cij',w,d['a']),
        b=np.einsum('ct,ctij->cij',w,d['b']),M=np.einsum('ct,ctijk->cijk',w,d['M']))
def shrink(d):
    return {k:(v[...,2:6,:,:] if k in ('M','P','R') else v[...,2:6,:] if k in ('a','b') else v)
            for k,v in d.items()}
for i in range(32):
    t=time.perf_counter()
    d=load_pair('paths',i); original.append(raw_sums(d))
    t1=time.perf_counter(); x=transform(d,F)
    t2=time.perf_counter(); y=transform(load_pair('swap',i),F)
    t3=time.perf_counter(); p=conditional(x,y)
    t4=time.perf_counter()
    sums.append(summary(x,p))
    for j in range(3):
        sl=slice(j*96,(j+1)*96)
        blocks[j].append(summary(sub(x,sl),sliced(p,sl)))
    pairs.append((shrink(x),shrink(p)))
    costs+=np.diff([t,t1,t2,t3,t4,time.perf_counter()])
    del d,x,y,p
require(len(sample_ids)==64*288 and len(resources)==64,'partial ensemble')
s=stack(sums)
q=pool(s); qc=pool(s,False); t=totals(q); central=curves(t)
full=pool(stack(original),False); org=curves(totals(full))['']
verify(F@org@F.T,central[''],'linearity')
# Same V2,V4 result as unmodified E (V0 excluded) on original V moments.
anchor=E._singlet(org[:,:3,:3])
results,_=fit(q)
require(anchor['reasons']==[v for v in results['A']['reasons'] if v in anchor['reasons']],'anchor mismatch')
if anchor['candidate_gap'] is not None:
    verify(anchor['candidate_gap'],results['A']['candidate_gap'],'reproduction')
more,_=fit(qc)
compare=comparisons(q)
thirds=[extract(curves(totals(pool(stack(group))))) for group in blocks]
for key,v in results.items():
    v['thirds']=[d[key]['candidate_gap'] for d in thirds]
    v['thirds_frozen_M2']=[float(wt@project(curves(totals(pool(stack(group)))),results)[key][2:6])
                            for group in blocks] if key in project(central,results) else None
def kish(r):
    a=np.asarray(r)
    return float(a.sum()**2/np.sum(a*a))
w=np.stack([x['w'] for x,p in pairs]); mix=np.stack([p['mix'] for x,p in pairs])
obs=dict(mean_r=float(w.mean()),kish=kish(w),chain_kish=kish(w.sum(-1)),n_distinct=len(seen),
         acceptance=float(np.mean(times)),mean_swap_probability=float(mix.mean()),
         prob_ambiguous=float(np.mean((mix>.1)&(mix<.9))),
         P_kish=kish([p['p'] for x,p in pairs]),R_kish=kish([p['r'] for x,p in pairs]))
wa=t['w']; am,bm=t['a'][2:6]/wa,t['b'][2:6]/wa
def m2(z,v):
    return (v@z.real@v)@wt
direction=results['A']['anchor']['direction']
directions={'B':np.array([1.,0.,0.])}
if direction is not None: directions['A']=np.r_[0.,direction]
for tag,v in directions.items():
    u=[]; V={'P':[],'R':[]}
    m=m2(central[''][2:6],v)
    for x,p in pairs:
        z=x['M']-outer(x['b'],am)-outer(bm,x['a'])+outer(bm,am)
        u.extend((m2(z,v)-m)*x['w'])
        for k in V:
            V[k].append(m2(p[k],v)-p[k.lower()]*m2(central[k][2:6],v))
    results[tag]['influence']=chain_noise(u)
    for k in V: results[tag+k]['influence']=chain_noise(V[k])
# Full 8x8 connected history for comparisons with independent finite-projection controls.
tab=totals(full)
origdel=np.array([curves(omit(tab,full,i))[''] for i in range(64)])
np.savez(out/'vectors.npz',F=F,c=c,C=org,Cdelete=origdel,one=tab['a']/tab['w'],late=tab['b']/tab['w'],
         **{'op_'+k:v for k,v in directions.items()})
seal=dict(status='predicted',n_pairs=32,n_chains=len(resources),n_rows=len(sample_ids),n_attempts=len(resources),
          methods=sorted(results),pair_deletions={k:len(d['deletion_gap']) for k,d in results.items()},
          checks_passed=True,calibration_sha256=archive.digest(fitfile),registered=archive.digest(base/'inputs.json'))
save(out/'predictions.json',dict(c=c,c_se=c_se,methods=results,comparisons=compare,
     chains64=more,weights=obs,locked_at=datetime.now(timezone.utc).isoformat()))
save(out/'resources.json',dict(workers=resources,postphase_s=costs.tolist(),elapsed_s=time.perf_counter()-start))
save(out/'quality.json',seal)
