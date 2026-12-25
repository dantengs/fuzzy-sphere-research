"""Compare Casimir estimators to finite-projection ED, outside the sampler."""
from flavor import flavor
from direct import OUT, QuadratureStrang2, np, estimate, REF
from dqcp_v2 import ed
import json,hashlib

def test(n):
    source=OUT/f'flavor_n{n}.json'
    data=json.loads(source.read_text())
    b,h=ed.hamiltonian(n,data['g'])
    c=ed.so5_casimir(b,n)
    e,v=np.linalg.eigh(h.toarray())
    st=np.zeros((len(b),2))
    st[b.index(sum(9<<(4*j) for j in range(n)))]=[1,1]
    st[b.index(sum(6<<(4*j) for j in range(n)))]=[1,-1]
    p=QuadratureStrang2(n,data['g'],data['dt'],backend='numba')
    rng=np.random.default_rng(23341+n)
    u=np.repeat(np.eye(2*n,dtype=complex)[None],10,axis=0)
    for _ in range(6):
        u=p.layer(rng.standard_normal((10,p.n_fields)))@u
    x=u[:,::2,::2]
    z=u[:,1::2,::2]@np.linalg.inv(x)
    amps=np.empty((len(u),len(b)),complex)
    for j,num in enumerate(b):
        up=[2*m+k for m in range(n) for k in (0,1) if num>>(4*m+k)&1]
        dn=[2*m+k for m in range(n) for k in (0,1) if num>>(4*m+2+k)&1]
        occ=[i for i in range(4*n) if num>>i&1]
        sign=(-1)**(sum((i%4>=2 and l%4<2) for i in occ for l in occ if i<l)+n*(n-1)//2)
        amps[:,j]=sign*np.linalg.det(u[:,up,::2])*np.linalg.det(u[:,dn,1::2])/np.linalg.det(u)
    actual=flavor(p,z)*abs(np.linalg.det(x)[:,None])**2
    target=np.stack([amps@st[:,0],amps@(c@st[:,0]),amps@st[:,1],amps@(c@st[:,1])],axis=1)
    rel=np.max(abs(actual-target))/max(1.,np.max(abs(target)))
    assert rel<1e-9
    ref=[]
    for theta in data['theta']:
        y=v@(np.exp(-theta*e[:,None])*(v.T@st))
        ref.append(((st*(c@y)).sum(axis=0)/(st*y).sum(axis=0)).real)
    values,se=estimate(np.array(data['raw']))
    delta=(values[:,:2]-ref)/se[:,:2]
    print(n,rel,'exact',np.array(ref),'standardized residual',delta)
    out=dict(fock_error=float(rel),finite_projection=np.array(ref).tolist(),resid_se=delta.tolist(),
             sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (source,OUT/'verify_flavor.py',REF/'dqcp_v2'/'ed.py')})
    (OUT/f'check_flavor_n{n}.json').write_text(json.dumps(out,allow_nan=False,indent=1),encoding='utf-8')
if __name__=='__main__':
    for n in (3,4):
        test(n)
