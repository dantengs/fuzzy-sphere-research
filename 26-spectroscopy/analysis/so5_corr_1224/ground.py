"""Local read-only postprocessing of Fig3 ED ground states. No eigensolver.
Source /archive/researcher/fuzzy_sphere/SO5DQCP/fig3_m2_20261024
Use: python ground.py <folder containing the two .tar files>
Block lengths adapted from ope_route/n11_dimensions.py and N13_N14_vst_resource_estimate_20261023/count_dimensions.py.
Ordering from Tcc v027 segment_setup and FuzzifiED CompSpace; basis-internal rotations drop out.
"""
from pathlib import Path
from collections import Counter
from functools import lru_cache
from math import comb
import csv, sys, tarfile, struct, hashlib, tempfile
import numpy as np
D=Path(__file__).resolve().parent
cache=Path(sys.argv[1]) if len(sys.argv)>1 else Path(tempfile.gettempdir())/'corr_ED_fig3_1224'
def save(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def hashes(path):
    return {s:h for h,s in [r.split() for r in path.read_text().splitlines()]}
@lru_cache(None)
def sectors(n):
    counts=[Counter() for _ in range(n+1)]
    counts[0][0]=1
    for m in range(1-n,n,2):
        for k in range(n,0,-1):
            for z,times in counts[k-1].items():counts[k][z+m]+=times
    assert all(sum(a.values())==comb(n,k) for k,a in enumerate(counts))
    def W(a,b,L):
        if a>n or b<0:return 0
        return sum(v*counts[b][2*L-z] for z,v in counts[a].items())
    def d(k,L):
        def F(l):return W(k,k,l)-W(k+1,k-1,l)
        return F(L)-F(L+1)
    blocks=[]
    for k in range(n+1):
        for L in range(n*n//4+1):
            mult=d(k,L)
            assert mult==d(n-k,L) and mult>=0
            if mult:blocks.append((mult**2,4*k-2*n,L))
    return np.array(blocks,dtype=np.int64).T
def measure(r,data):
    n,g=int(r['N']),float(r['g'])
    lengths,q,L=sectors(n)
    dim=int(r['dim'])
    assert sum(lengths)==dim and r['status']=='ok' and abs(float(r['ground_C2']))<1e-6
    assert r['basis_sha'].encode() in data[:8192] and r['ground_vec_sha'].encode() in data[:8192]
    # Julia Float64 vector. Locate header in metadata then require independent exact digest.
    marker=b'ok\x15\x00\x0e1'+struct.pack('<i',dim)
    pos=data.find(marker,0,8192)
    assert pos>=0,(n,g)
    v=np.frombuffer(data,dtype='<f8',count=dim,offset=pos+len(marker))
    assert hashlib.sha256(v).hexdigest()==r['ground_vec_sha']
    prob=np.add.reduceat(v*v,np.cumsum(np.r_[0,lengths[:-1]]))
    norm=prob.sum()
    assert abs(norm-1)<1e-9 and abs(prob@q)<1e-7
    s0=prob@(q*q)/(n*n)
    l2=prob@(L*(L+1))
    s=(n-1)/2
    s1=4*l2/((s+1)*n)**2
    err=abs(s0-float(r['m2_component']))
    assert err<1e-9 and abs(s0-4*np.pi*float(r['Gamma0_norm2']))<1e-9
    return dict(N=n,g=g,S0=s0,S1=s1,R=1-s1/s0,R_no_form=1-(s+1)/s*s1/s0,
                LA2=l2,S0_error=err,norm=norm,dim=dim,is_gstar=r['is_gstar'],basis=r['basis_sha'],sha=r['ground_vec_sha'])
def process(prefix):
    expected=hashes(D/(prefix+'.sha256'))
    out=[]
    with tarfile.open(cache/(prefix+'.tar'),'r:') as ar:
        def get(m):
            data=ar.extractfile(m).read()
            assert hashlib.sha256(data).hexdigest()==expected[m.name]
            return data
        lookup={}
        for m in ar.getmembers():
            if m.name.endswith('/results.csv'):
                for r in csv.DictReader(get(m).decode('utf-8-sig').splitlines()):
                    lookup[int(r['N']),r['g_bits']]=r
        for m in ar.getmembers():
            if not m.name.endswith('result.ckpt/payload.jls'):continue
            parts=m.name.split('/')
            n=int(parts[-5][1:])
            row=lookup.pop((n,parts[-3]))
            out.append(dict(**measure(row,get(m)),archive=prefix))
    assert not lookup
    out.sort(key=lambda x:(x['N'],x['g']))
    save(prefix+'_derived.csv',out)
    print(prefix,len(out),max(x['S0_error'] for x in out))
    return out
if __name__=='__main__':
    table={}
    for p in ('results_fig3_m2_20261023','results_fig3_m2_wide_20261024'):
        if len(sys.argv)>2 and p!=sys.argv[2]:continue
        for r in process(p):
            k=r['N'],r['g']
            if k in table:
                assert abs(r['R']-table[k]['R'])<1e-8
            table[k]=r
    if len(sys.argv)<=2:
        assert len(table)==211
        save('ED.csv',[table[k] for k in sorted(table)])
