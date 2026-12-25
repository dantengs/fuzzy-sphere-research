"""Fixed-field sign tests for the SO(5) contact model. No production data inputs."""
from pathlib import Path
import sys, json, hashlib, platform
from itertools import combinations
import numpy as np
import scipy
from scipy.linalg import expm

OUT=Path(__file__).resolve().parent
REF=OUT.parents[1]/'dqcp_standalone'/'reference'
sys.path.insert(0,str(REF))
from dqcp_v2 import ed
from dqcp_v2.propagator import QuadratureStrang2
from dqcp_v2.operators import orbital_generators

DT=.04
L=576
COUPLINGS=(.5,.7,.9,1.,1.1,1.2,1.5,3.)
NS=(3,4,8,12,16,20,24)
SEED=2026121341

def rotations(n,g,beta):
    p=QuadratureStrang2(n,g,DT,backend='numpy')
    q=p.quad
    lp=orbital_generators(n)[1]
    ly=(lp-lp.T.conj())/(2j)
    y=np.sqrt(1-q['z_cos']**2)*np.sin(q['phi'])
    b=beta*n*((n+1)/2)*q['weights']*y/(4*np.pi)
    sq=(p.u_hat.T*b)@p.u_hat.conj()
    assert np.linalg.norm(sq+beta*ly)<1.e-10 and abs(b.sum())<1.e-11
    # Only c=0 fields. Include both halves of the symmetric layer.
    x=np.zeros((1,p.n_fields))
    m=4*p.n_points
    x[0,:m:4]=b/(2*L*p.rho*np.sqrt(DT*p.couplings[0]))
    x[0,m:]=x[0,:m][::-1]
    u=p.layer(x)[0]
    assert np.max(abs(u[::2,1::2]))<1e-13 and np.max(abs(u[::2,::2]-u[1::2,1::2]))<1e-13
    a=np.linalg.matrix_power(u[::2,::2],L)
    err=np.linalg.norm(a-expm(-1j*beta*ly),2)
    # Weyl's telescoping product estimate on the unitary many-fermion action.
    return dict(n=n,g=g,angle=beta,peak_field=float(np.max(abs(x))),
                one_body_error=float(err),many_body_bound=float(2*n*err+2*abs(b.sum())))

def reference(n,g):
    b,h=ed.hamiltonian(n,g)
    ls=ed.angular_momentum_squared(b,n).toarray().real
    cs=ed.so5_casimir(b,n).toarray().real
    ph=ed.particle_hole_parity(b,b,n).toarray().real
    vac=np.linalg.eigh(h.toarray())[1][:,0]
    p0=round(vac@ph@vac)
    groups={}
    meta={}
    # Use a null space to separate symmetry blocks before finding energies.
    for name,ell,c,parity in [('singlet',0,0,1),('vector',0,2,-1),('J',1,3,1),('stress',2,0,1)]:
        mats=[op-t*np.eye(len(b)) for op,t in [(ls,ell*(ell+1)),(cs,c),(ph,p0*parity*(-1)**ell)]]
        span=scipy.linalg.null_space(np.vstack(mats),rcond=1e-10)
        energies,axes=np.linalg.eigh(span.T@(h@span))
        v=span@axes
        assert np.linalg.norm(h@v-v*energies)<1.e-8
        assert max(np.linalg.norm(x@v) for x in mats)<1.e-8
        if name in ('singlet','vector'):
            assert len(energies)>=2
            ids=([('vacuum',[0]),('S',[1])] if name=='singlet' else [('phi',[0]),('higher_vector',[1])])
        else:
            ids=[(name,np.where(abs(energies-energies.min())<1.e-8)[0])]
        for op,ix in ids:
            groups[op]=v[:,ix]
            meta[op]=dict(ell=ell,C2=c,P=parity,E=float(energies[ix[0]]),multiplicity=len(ix),
                          sym_block=len(energies))
    a=np.zeros(len(b));a[b.index(sum(9<<(4*j) for j in range(n)))]=1.
    r=np.zeros(len(b));r[b.index(sum(6<<(4*j) for j in range(n)))]=1.
    for key,w in [('plus',a+r),('minus',a-r)]:
        groups[key]=w[:,None]/np.sqrt(2)
    assert np.linalg.norm(groups['vacuum'].T@groups['S'])<1e-10
    return b,groups,meta

def minors(b,n,u):
    """Centered Fock action between Lz=0 neutral basis states. Only N=3 in this audit."""
    occ=list(combinations(range(2*n),n))
    ind={x:i for i,x in enumerate(occ)}
    up=[];dn=[];sign=[]
    for st in b:
        filled=[i for i in range(4*n) if (st>>i)&1]
        for off,ix in [(0,up),(1,dn)]:
            ix.append(ind[tuple(2*(i//4)+i%2 for i in filled if (i%4)//2==off)])
        sign.append((-1)**sum(i<j and i%4>=2 and j%4<2 for i in filled for j in filled))
    k=np.asarray(occ)
    m=np.linalg.det(u[:,k[:,None,:,None],k[None,:,None,:]])
    w=m[:,np.asarray(up)[:,None],up]*m[:,np.asarray(dn)[:,None],dn]
    return w*np.outer(sign,sign)/np.linalg.det(u)[:,None,None]

def project(b,n,groups,u):
    w=minors(b,n,u)
    z={name:np.einsum('bij,ij->b',w,v@v.T/v.shape[1]) for name,v in groups.items()}
    # Independent check of the complementary pair signs from the two subdeterminants.
    x=abs(np.linalg.det(u[:,::2,::2]))**2
    y=abs(np.linalg.det(u[:,1::2,::2]))**2
    for k,val in [('minus',x-y),('plus',x+y)]:
        assert np.max(abs(z[k]-val)/np.maximum(1,x))<1e-8
    return z

def pulse(g):
    n=3
    b,v,meta=reference(n,g)
    p=QuadratureStrang2(n,g,DT,backend='numpy')
    f=np.zeros((1,p.n_fields))
    f[0,0]=np.pi/(L*p.rho[0]*np.sqrt(DT*p.couplings[0]))
    u=np.linalg.matrix_power(p.layer(f)[0],L)
    z=project(b,n,v,u[None,:,:])
    signs=np.array([(-1)**((i&15).bit_count()) for i in b])
    compare={}
    for name in ['vacuum','S','phi','higher_vector','minus','plus']:
        # A rotation of this spin-coherent orbital to the pole has no effect on l=0.
        w=v[name][:,0]**2@signs
        compare[name]=float(w)
        assert abs(w-z[name][0])<1.e-10
    assert compare['S']<0 and compare['higher_vector']<0
    return dict(g=g,HS_pulse=float(f[0,0]),weights=compare,states=meta)

def random_check():
    # Gaussian prior only. No interpretation as frequency in an importance-sampled ensemble.
    n=3
    b,v,meta=reference(n,1.)
    p=QuadratureStrang2(n,1.,DT,backend='numba')
    records=[]
    for k in range(32):
        rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([SEED,k])))
        u=np.broadcast_to(np.eye(2*n),(64,2*n,2*n))
        for step in range(1,49):
            u=p.layer(rng.standard_normal((64,p.n_fields)))@u
            if step in (16,32,48):
                z=project(b,n,v,u)
                for j in range(len(u)):
                    records.append([step,k,j]+[z[key][j] for key in v])
    a=np.asarray(records,complex)
    keys=list(v)
    np.savez_compressed(OUT/'prior_weights.npz',data=a,columns=['steps','batch','row',*keys])
    counts={}
    for step in (16,32,48):
        w=a[a[:,0].real==step,3:]
        counts[step]={}
        for j,key in enumerate(keys):
            s=w[:,j]
            r=s/w[:,keys.index('plus')]
            counts[step][key]=dict(count=len(s),negative_real=int((r.real< -1.e-9).sum()),
                sizable_imaginary=int((abs(r.imag)>1.e-9).sum()),min_scaled_real=float(r.real.min()),
                max_scaled_imag=float(np.max(abs(r.imag))))
    return counts

def main():
    rotations_raw=[rotations(n,g,beta) for n in NS for g in COUPLINGS for beta in (np.pi,np.pi/2)]
    assert max(r['many_body_bound'] for r in rotations_raw)<.1
    pulses=[pulse(g) for g in COUPLINGS]
    assert abs(pulses[3]['weights']['S']-(7/15-4/(3*np.sqrt(7))))<1.e-10
    prior=random_check()
    src=[Path(__file__),OUT/'prior_weights.npz']+[REF/'dqcp_v2'/name for name in ('ed.py','model.py','propagator.py','operators.py')]
    summary=dict(dt=DT,L=L,seed=SEED,rng='PCG64DXSM',versions=[platform.platform(),sys.version,np.__version__,scipy.__version__],
        sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in src},rotations=rotations_raw,pulses=pulses,prior=prior)
    (OUT/'audit.json').write_text(json.dumps(summary,indent=1,allow_nan=False),encoding='utf-8')
    print('Max rotation weight error bound',max(x['many_body_bound'] for x in rotations_raw))
    print('S pulse',[(r['g'],r['weights']['S']) for r in pulses])
    print('Random Gaussian negative/complex counts')
    for t,d in prior.items():
        print(t,{k:(r['negative_real'],r['sizable_imaginary']) for k,r in d.items()})
if __name__=='__main__':
    main()
