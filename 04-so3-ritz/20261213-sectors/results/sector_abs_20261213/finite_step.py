"""Independent small N transfer benchmark. No sampled data, no inputs to sample.py."""
from kernels import OUT,np,ed,QuadratureStrang2,G,TIMES,itertools
from dqcp_v2.propagator import PAULI
import json

def calc(dt):
    n=3
    p=QuadratureStrang2(n,G,dt,backend='numpy')
    b=[sum(1<<i for i in c) for c in itertools.combinations(range(2*n),n)]
    data=np.load(OUT/'boundary_3.npz')
    # Columns are S, J0, J1, stress and vacuum.
    states=np.hstack([data[name] for name in ['S','J','stress','vacuum']])
    x=np.zeros((5,len(b),len(b)),complex)
    for st,v in zip(data['basis'],states):
        occ=[i for i in range(4*n) if int(st)>>i&1]
        up,dn=[sum(1<<(2*(i//4)+i%2) for i in occ if (i%4)//2==s) for s in [0,1]]
        sg=(-1)**sum(i<j and i%4>=2 and j%4<2 for i in occ for j in occ)
        x[:,b.index(up),b.index(dn)]=v*sg
    ops=[]
    for u,rho in zip(p.u_hat,p.rho):
        for c,m in enumerate(PAULI):
            d=ed.one_body_matrix(b,b,np.kron(np.outer(u,u.conj()),m)).toarray()
            if c==0:d-=np.eye(len(b))
            assert np.max(abs(d@d@d-d))<1.e-12
            a=-.5*dt*p.couplings[c]*rho**2
            ops.append((d,np.expm1(a),(np.expm1(4*a)-4*np.expm1(a))/12))
    # D acts by dX+Xd^T. Only squared eigenvalues 0,1,4 occur for a single point.
    # Even L permits the norm of the half evolution, avoiding cancellation in a long product.
    times=[round(t/(2*dt)) for t in TIMES]
    results=[]
    for k in range(1,times[-1]+1):
        for d,a,b4 in ops+ops[::-1]:
            y=d@x+x@d.T
            y=d@y+y@d.T
            z=d@y+y@d.T
            z=d@z+z@d.T
            x=x+(a-b4)*y+b4*z
        if k in times:
            norm=(abs(x)**2).sum(axis=(1,2))
            results.append([norm[0],(norm[1]+norm[2])/2,norm[3],norm[4]])
    return np.array(results)
if __name__=='__main__':
    result={}
    for dt in [.04,.02]:
        y=calc(dt)
        result[str(dt)]=y.tolist()
        print(dt,y/y[:,3:4],flush=True)
    (OUT/'finite.json').write_text(json.dumps(result,indent=1),encoding='utf8')
