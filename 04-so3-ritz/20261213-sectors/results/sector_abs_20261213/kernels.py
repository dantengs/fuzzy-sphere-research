"""Shared kernels. Bare parameters, no energy input to the weight contraction."""
from pathlib import Path
import sys,itertools
import numpy as np
import scipy.linalg
from numba import njit
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'sector_sign_20261213'))
from audit import ed,QuadratureStrang2,reference,project,REF

KEYS=('S','J','stress','vacuum')
TIMES=(.16,.32,.48,.64,.8,.96,1.28,1.60,1.92,2.56,3.84)
ROOT=2026121361
G=1.

def make(n):
    if n<5:
        basis,v,meta=reference(n,G)
        vectors={k:v[k] for k in KEYS}
    else:
        # Diagonalize in the neutral charge M=0 block. Rotate degenerate spaces before classification.
        basis,h=ed.hamiltonian(n,G)
        l2=ed.angular_momentum_squared(basis,n).real
        c2=ed.so5_casimir(basis,n).real
        par=ed.particle_hole_parity(basis,basis,n).real
        e,v=scipy.linalg.eigh(h.toarray(),subset_by_index=(0,63))
        sign=round(v[:,0]@(par@v[:,0]))
        vectors={};meta={}
        for key,l,c,ps,skip in [('vacuum',0,0,1,0),('S',0,0,1,1),('J',1,3,1,0),('stress',2,0,1,0)]:
            ids=np.split(np.arange(len(e)),np.where(np.diff(e)>1e-8)[0]+1)
            for idx in ids[:-1]:
                space=v[:,idx]
                diff=np.vstack([l2@space-l*(l+1)*space,c2@space-c*space,par@space-sign*ps*(-1)**l*space])
                _,d,vt=np.linalg.svd(diff,full_matrices=False)
                w=space@vt[d<1.e-8].T
                if not w.shape[1]:continue
                if skip: skip-=1;continue
                en=e[idx[0]]
                assert np.linalg.norm(h@w-w*en)<1.e-8
                vectors[key]=w
                meta[key]=dict(ell=l,C2=c,P=ps,E=float(en),multiplicity=w.shape[1])
                break
    assert [vectors[k].shape[1] for k in KEYS]==[1,2,1,1]
    np.savez(OUT/f'boundary_{n}.npz',basis=np.array(basis),**vectors)
    return {k:meta[k] for k in KEYS}

def indices(n):
    ids=[list(itertools.combinations(range(2*n),k)) for k in range(n+1)]
    a=[];b=[];c=[]
    for k in range(1,n+1):
        sub={s:i for i,s in enumerate(ids[k-1])}
        a.append(np.array(ids[k],np.int32))
        b.append(np.array([sub[s[1:]] for s in ids[k]],np.int32))
        c.append(np.array([[sub[s[:j]+s[j+1:]] for j in range(k)] for s in ids[k]],np.int32))
    return tuple(a),tuple(b),tuple(c)

@njit(cache=True)
def exterior(u,maps):
    # Laplace expansion of all k-by-k minors. Row and column order is lexicographic.
    rows,rest,sub=maps
    prev=np.ones((1,1),np.complex128)
    for k in range(len(rows)):
        sz=len(rest[k])
        curr=np.empty((sz,sz),np.complex128)
        for i in range(sz):
            first=rows[k][i,0]
            y=rest[k][i]
            for j in range(sz):
                s=0j
                for t in range(k+1):
                    d=u[first,rows[k][j,t]]*prev[y,sub[k][j,t]]
                    if t%2:s-=d
                    else:s+=d
                curr[i,j]=s
        prev=curr
    return prev

def representation(n):
    inputs=np.load(OUT/f'boundary_{n}.npz')
    ids={k:i for i,k in enumerate(itertools.combinations(range(2*n),n))}
    rc=[]
    for st in inputs['basis']:
        occupied=[j for j in range(4*n) if int(st)>>j&1]
        up=tuple(2*(j//4)+j%2 for j in occupied if j%4<2)
        dn={2*(j//4)+j%2 for j in occupied if j%4>=2}
        inv=tuple(j for j in range(2*n) if j not in dn)
        sig=(-1)**sum(i<j and i%4>=2 and j%4<2 for i in occupied for j in occupied)
        rc.append((ids[up],ids[inv],sig))
    r,c,s=np.array(rc).T
    mats=[]
    for key in KEYS:
        for v in inputs[key].T:
            a=np.zeros((len(ids),len(ids)))
            a[r,c]=s*v
            assert abs(np.linalg.norm(a)-1)<1e-10
            mats.append(a[r,c])
    return (indices(n),np.ascontiguousarray(r),np.ascontiguousarray(c),np.stack(mats))

@njit(cache=True)
def weights(u,rep):
    maps,r,c,values=rep
    out=np.empty((len(u),4),np.complex128)
    d=len(maps[0][-1])
    a=np.empty((d,d),np.complex128)
    b=np.empty((d,d),np.complex128)
    norms=np.empty(5,np.complex128)
    for k in range(len(u)):
        m=exterior(u[k],maps)
        mt=m.T.copy()
        for q in range(5):
            a[:]=0
            b[:]=0
            # V^T M and V M^T. Particle-hole relation cancels the centered determinant.
            for p in range(len(r)):
                v=values[q,p]
                if v==0.: continue
                i=r[p];j=c[p]
                for l in range(d):
                    a[j,l]+=v*m[i,l]
                    b[i,l]+=v*mt[j,l]
            x=0j
            for i in range(d):
                for j in range(d): x+=a[i,j]*b[j,i].conjugate()
            norms[q]=x
        out[k,0]=norms[0]
        out[k,1]=(norms[1]+norms[2])*.5
        out[k,2]=norms[3]
        out[k,3]=norms[4]
    return out

def bench():
    import json,time
    meta={}
    for n in [3,4,5]:
        t=time.perf_counter()
        meta[n]=make(n)
        p=QuadratureStrang2(n,G,.04,backend='numba')
        r=representation(n)
        rng=np.random.default_rng(11+n)
        u=np.broadcast_to(np.eye(2*n,dtype=complex),(8,2*n,2*n)).copy()
        assert np.max(abs(weights(u,r)-1))<1e-10
        for _ in range(20): u=p.layer(rng.normal(size=(len(u),p.n_fields)))@u
        t1=time.perf_counter()
        w=weights(u,r)
        print('N',n,'init',t1-t,'per endpoint', (time.perf_counter()-t1)/len(u),flush=True)
        data=np.load(OUT/f'boundary_{n}.npz')
        # Compare against direct Fock minors without particle-hole reduction.
        v={k:data[k] for k in KEYS}
        from audit import minors
        mats=minors([int(b) for b in data['basis']],n,u[:(1 if n==5 else 4)])
        expected=np.stack([np.einsum('bi,abc,ci->a',v[k],mats,v[k])/v[k].shape[1] for k in KEYS],axis=1)
        err=np.max(abs(w[:len(expected)]-expected)/np.maximum(1,abs(expected)))
        assert err<1.e-8,err
        meta[n]['full_check']=float(err)
        print(meta[n],flush=True)
    (OUT/'boundaries.json').write_text(json.dumps(meta,indent=1),encoding='utf8')

if __name__=='__main__':bench()
