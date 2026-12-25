"""Read-only post-lock verification and offline timing. Publish boolean checks only."""
import sys,hashlib
from pathlib import Path
import numpy as np
from paths import read,save,archive,require,verify
import moments as E
out=Path(sys.argv[1]); group=sys.argv[2]
d=read('lock1/predictions.json')['methods']
with np.load('fit1/trained.npz') as x:
    c=float(x['c']); q=x['vec']
a=q[1]-c*q[0]; H=np.vstack((a[:8],np.eye(8)[1:3]))
rows=[]; fields=set(); ids=set(); roster={}; error=[]
def close(x,y):
    if x is None or y is None:
        require(x is None and y is None,'missing output');return
    error.append(verify(np.asarray(x),np.asarray(y),'locked prediction'))
def state(i):
    g=Path('sample1/chains')/str(i)/'checkpoints'
    s=archive.read(g/'2/state.bin')
    key=s['_trace_head'].tobytes().decode()
    seg=g/'segments'/(key+'.bin')
    require(seg.is_file() and len(list((g/'segments').glob('*.bin')))==1,'trace')
    roster[str(seg)]=key
    for stage in (1,2):
        path=g/str(stage)
        m=read(path/'manifest.json')
        require(archive.digest(path/'manifest.json')==(path/'COMPLETE').read_text().strip(),'bad link')
        require(m['sha256']==archive.digest(path/'state.bin'),'bad checkpoint')
        roster[str(path/'state.bin')]=m['sha256']
    current={x.tobytes() for x in s['field_sha256']}
    require(not fields.intersection(current),'overlap in a different chain')
    fields.update(current)
    require(s['field_sha256'].shape==(288,32) and not i in ids,'partial')
    ids.add(i)
    def total(name): return sum(s['B%d_%s'%(b,name)] for b in [1,2,3])
    x=total('singlet_one')
    return total('weight')[0],x[11-np.arange(12)],x[11+np.arange(12)],total('singlet_two')
def measure(i,tag):
    with np.load(f'{tag}{i%5}/p{i:02}/{tag}.npz') as z:
        require(z['ids'].tolist()==[i,i+32],'pairing')
        return z['w'],z['log'],z['a']@H.T,z['b']@H.T,H@z['M']@H.T
def split(data):
    w,l,x,y,T=data
    return [(w[j].sum(),*(np.tensordot(w[j],v[j],axes=1) for v in [x,y,T])) for j in range(2)]
def pair(data):
    w,l,x,y,T=data
    prod=w[0]*w[1]
    left=T[0]-np.einsum('tki,tkj->tkij',y[0],x[1])
    right=T[1]-np.einsum('tki,tkj->tkij',y[1],x[0])
    return prod,prod[:,None,None,None]*(left+right)*.5,l[0]+l[1]
def mix(s,t):
    w1,y1,p=pair(s);w2,y2,r=pair(t)
    h=np.exp(-np.abs(p-r));p1=np.where(p>=r,1.,h)/(1+h);p2=np.where(p<r,1.,h)/(1+h)
    return (w1.sum(),y1.sum(0),np.dot(p1,w1)+np.dot(p2,w2),
           np.tensordot(p1,y1,axes=1)+np.tensordot(p2,y2,axes=1))
if group=='A':
    for i in range(32): rows.append((state(i),state(i+32)))
    with (out/'archive.lock').open('x') as f:
        for k,v in roster.items(): print(v+'  '+k,file=f)
else:
    p=[]
    for i in range(32):
        xy=measure(i,'paths');rows.append(split(xy))
        if group=='R': p.append(mix(xy,measure(i,'swap')))
def main(t):
    active=[i for i in range(32) if i!=t]
    w,x,y,T=[np.sum([rows[i][j][k] for i in active for j in range(2)],axis=0) for k in range(4)]
    C=(T/w-np.einsum('ki,kj->kij',y/w,x/w)).real
    r=E._singlet(C); v=r['anchor']['direction']
    curves={'':C}
    if group=='R':
        pw,P,rw,R=[np.sum([p[i][h] for i in active],axis=0) for h in range(4)]
        curves.update(P=P.real/pw,R=R.real/rw)
    ret={}
    for s,z in curves.items():
        for key,h in [('A',None if v is None else np.r_[0.,v]),('B',np.array([1.,0.,0.]))]:
            if key=='B' and group=='A': continue
            row=d[key+s]
            gap=None
            if h is not None:
                c=np.einsum('a,jab,b->j',h,z,h)
                if t<0: close(c,row['curve'])
                r0=np.average(c[:4],weights=[12,6,4,3]);r2=np.average(c[2:6],weights=[12,6,4,3])
                if 0<r2<r0:gap=float(np.log(r0/r2)/.16)
            if key+s=='A':close(gap,r['candidate_gap'])
            close(gap,row['candidate_gap'] if t<0 else row['deletion_gap'][t])
            ret[key+s]=gap
    return ret
full=main(-1)
loo=[main(t) for t in range(32)]
for name in full:
    z=[r[name] for r in loo]
    close(None if None in z else np.std(z,ddof=1)*31/np.sqrt(32),d[name]['mc']['gap_se'])
save(out/'quality.json',dict(passed=True,group=group,keys=list(full),deletions=len(loo),
                 chains_verified=len(ids),independent_chain_overlap=False if len(ids)==64 else None))
