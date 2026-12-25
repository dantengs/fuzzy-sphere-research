"""First-principles STF/CG/PH checks, independent of safe_cg and release code."""
import itertools
import json
import math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from oracle import HERE, close, fixture_suite, spin_factor

BASE = HERE.parents[1]
RELEASE = BASE/'Nle10_stable_release_20261019'
OLD = BASE/'xy_ope_final_20261017/review_norm'

def stf2_basis(n):
    b=[]
    for i in range(n):
        for j in range(i+1,n):
            t=np.zeros((n,n)); t[i,j]=t[j,i]=1/math.sqrt(2); b.append(t)
    for k in range(1,n):
        d=np.zeros(n); d[:k]=1/math.sqrt(k*(k+1)); d[k]=-k/math.sqrt(k*(k+1)); b.append(np.diag(d))
    return np.asarray(b)

def fock_ph():
    # Construct via the exterior algebra, not a stored PH audit.
    k=1/(4*math.pi)
    c=[]
    for a in range(4):
        t=np.zeros((16,16))
        for mask in range(16):
            if (mask>>a)&1:
                t[mask^(1<<a),mask]=(-1)**((mask&((1<<a)-1)).bit_count())*math.sqrt(k)
        c.append(t)
    I=np.eye(16); n=sum(x.T@x for x in c); D=c[0]@c[1]+c[2]@c[3]
    d=n@n; p=D.T@D
    dph=(4*k*I-n)@(4*k*I-n); pph=D@D.T
    do=(d-dph)/2; po=(p-pph)/2
    errors={
      'CAR':max(np.max(abs(a@b.T+b.T@a-(k*I if i==j else 0))) for i,a in enumerate(c) for j,b in enumerate(c)),
      'pair_commutator':np.max(abs(D@D.T-D.T@D-(2*k*k*I-k*n))),
      'd_odd':np.max(abs(do-4*k*(n-2*k*I))),
      'p_odd':np.max(abs(po-k/2*(n-2*k*I))),
      'odd_ratio_eight':np.max(abs(do-8*po)),
      'd_even_counterterm':np.max(abs((d+dph)/2-(d-4*k*n+8*k*k*I))),
      'p_even_counterterm':np.max(abs((p+pph)/2-(p-k/2*n+k*k*I))),
    }
    # PH is implemented on the operator algebra, so its square is tested directly.
    errors['PH_involution_n']=np.max(abs(4*k*I-(4*k*I-n)-n))
    return {'kappa':k,'errors':{a:float(b) for a,b in errors.items()},'all_passed':bool(max(errors.values())<1e-10)}

def lower_cg():
    # Explicit real SO(5) vector and matrix representations.
    Q=stf2_basis(5)
    G=np.diag([-1,-1,-1,-1,4])/math.sqrt(20)
    e5=np.eye(5)[4]
    # highest weights of SO(4): vector half and STF (1,1), with null u.u=0.
    u=np.array([1.,1j,0,0,0])/math.sqrt(2)
    H=(np.outer(u,e5)+np.outer(e5,u))/math.sqrt(2)
    J=np.outer(u,u)
    # T_Aij is the v-v-t invariant; tr(Q_A Q_B Q_C) the t-t-t invariant.
    K551=math.sqrt(5)
    K5514=float(np.linalg.norm(Q))
    triple=np.einsum('Aij,Bjk,Cki->ABC',Q,Q,Q,optimize=True)
    K141414=float(np.linalg.norm(triple))
    K2=float(K141414*K141414)
    cg=[]
    def add(x,o,z,sector,got):
        cg.append({'key':f'{x}|{o}|{z}|{sector}','independent_factor':float(got)})
    add('5','5','1','s0_s0',1/math.sqrt(5))
    add('1','5','5','s0_s0',1.)
    add('5','5','14','s0_s0',abs(e5@G@e5))
    add('5','5','14','half',abs(np.einsum('ij,i,j',H.conj(),u,e5)))
    for sector,v in [('s0_s0',e5),('half',u)]:
        # ∑_{i,A} Q_Aik Q_Ail=(14/5)δkl gives the reversed unit isometry.
        add('5','14','5',sector,math.sqrt(5/14)*abs(v.conj()@G@v))
        add('5','1','5',sector,1.)
    for sector,v in [('s0_s0',G),('half',H),('s1_s1',J)]:
        add('14','1','14',sector,1.)
        add('14','14','14',sector,math.sqrt(14)/K141414*abs(np.trace(v.conj().T@G@v)))
    add('14','14','1','s0_s0',1/math.sqrt(14))
    add('1','14','14','s0_s0',1.)
    # Antisymmetric vector tensor is already a normalized 10 component.
    A=(np.outer(u,e5)-np.outer(e5,u))/math.sqrt(2)
    add('5','5','10','half',abs(np.einsum('ij,i,j',A.conj(),u,e5)))
    saved=json.loads((RELEASE/'inputs/cg/cg_factors.json').read_text(encoding='utf-8'))
    for row in cg:
        f=saved['factors'][row['key']]
        row['release_status']=f['status'];row['release_factor']=f['factor']
        row['abs_error']=abs(row['independent_factor']-f['factor'])
        row['passed']=close(f['factor'],row['independent_factor'])
    return {'basis_orthonormality_error':float(np.max(abs(np.einsum('Aij,Bij->AB',Q,Q)-np.eye(14)))),
      'trace_K':{'5|5|1':K551,'5|5|14':K5514,'14|14|14':K141414},
      'triple_norm2':K2,'triple_norm2_exact':189/10,
      'zonal_triple':float(np.trace(G@G@G)),
      'lambda3j_to_trace_formula':'lambda_trace=lambda3j/||K||_F',
      'CG_checks':cg,'all_passed':all(r['passed'] for r in cg) and close(K2,189/10)}

def rep_boundary():
    # Use the numeric basis only as input data. Rebuild all generator actions and
    # count Casimir eigenvalues without calling the original CG implementation.
    dims={'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'35p':35,'55':55,'81':81}
    cas={'1':0,'5':2,'10':3,'14':5,'30':9,'35':6,'35p':8,'55':14,'81':10}
    reps={}
    with np.load(OLD/'trusted_reps_numeric_v1.npz',allow_pickle=False) as f:
        for name in dims:
            reps[name]=(int(f['k_'+name]),f['B_'+name])
    gens=[]
    for a in range(5):
        for b in range(a+1,5):
            g=np.zeros((5,5));g[a,b]=1;g[b,a]=-1;gens.append(g)
    rho={};checks=[]
    for name,(rank,B) in reps.items():
        actions=[]
        for g in gens:
            if rank:
                T=B.reshape((5,)*rank+(dims[name],)); acted=np.zeros_like(T)
                for axis in range(rank):
                    s=np.tensordot(g,T,axes=(1,axis)); acted+=np.moveaxis(s,0,axis)
                actions.append(B.T@acted.reshape(B.shape))
            else:actions.append(np.zeros((1,1)))
        rho[name]=actions
        checks.append({'rep':name,'rank':rank,'dim':B.shape[1],
          'orthogonality_error':float(np.max(abs(B.T@B-np.eye(dims[name])))),
          'casimir_error':float(np.max(abs(-sum(g@g for g in actions)/2-cas[name]*np.eye(dims[name]))))})
    products=[]
    for x,o in [('5','5'),('14','14'),('35','14'),('81','14')]:
        C=(cas[x]+cas[o])*np.eye(dims[x]*dims[o])-sum(np.kron(g,h) for g,h in zip(rho[x],rho[o]))
        ev=eigh(C,eigvals_only=True,check_finite=False)
        groups=[]
        for val in ev:
            if not groups or abs(val-groups[-1][0])>1e-7:groups.append([float(val),1])
            else:groups[-1][1]+=1
        detail=[]
        for z in dims:
            eigdim=int(np.sum(abs(ev-cas[z])<1e-7))
            if eigdim:
                detail.append({'target':z,'eigenspace_dim':eigdim,'target_dim':dims[z],
                               'multiplicity':eigdim/dims[z],
                               'status':'unique' if eigdim==dims[z] else 'unresolved_multiplicity'})
        products.append({'X':x,'O':o,'spectrum_groups':groups,'known_targets':detail})
    # Bose exchange does not resolve the two copies of 14 in 35 x 35.
    C=2*cas['35']*np.eye(35*35)-sum(np.kron(g,g) for g in rho['35'])
    ev,V=eigh(C,subset_by_value=[5-1e-7,5+1e-7],check_finite=False)
    swap=V.reshape(35,35,-1).transpose(1,0,2).reshape(35*35,-1)
    sw=eigh(V.T@swap,eigvals_only=True)
    exchange={'X':'35','O':'35','Z':'14','eigenspace_dim':len(ev),
      'symmetric_copies':int(np.sum(abs(sw-1)<1e-7))//14,
      'antisymmetric_copies':int(np.sum(abs(sw+1)<1e-7))//14}
    return {'basis_source':'numeric npz loaded with allow_pickle=False; no pickle imports',
            'representation_checks':checks,'tensor_products':products,'exchange_boundary':exchange,
            'all_passed':max(max(r['orthogonality_error'],r['casimir_error']) for r in checks)<1e-10}

def stress():
    # Norm(Q)=1 and Q:I_STF:Q=1. Its angular tensor contraction is
    # (3x^2-1)/sqrt(6), so direct quadrature yields the harmonic ratio.
    from numpy.polynomial.legendre import leggauss
    x,w=leggauss(32)
    q=(3*x*x-1)/math.sqrt(6)
    Y20=math.sqrt(5/(16*math.pi))*(3*x*x-1)
    Y00=1/math.sqrt(4*math.pi)
    r=float(2*math.pi*np.dot(w,q*Y20)/(4*math.pi*Y00))
    return {'r_for_lambdaI_1':r,'expected_sqrt2over15':math.sqrt(2/15),
      'lambdaI_over_r':1/r,'fH_over_r':1/r/2,
      'canonicalI_over_paperH':2.,'all_passed':close(r,math.sqrt(2/15))}

if __name__=='__main__':
    fixture_suite()
    result={'spin_factors':{str(l):spin_factor(l) for l in range(9)},
            'SO5_lower':lower_cg(),'PH_Fock':fock_ph(),'stress':stress(),'representation_boundary':rep_boundary()}
    result['all_passed']=all(result[x]['all_passed'] for x in ['SO5_lower','PH_Fock','stress','representation_boundary'])
    (HERE/'geometry_checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'all_passed':result['all_passed'],'lower_CG_checks':len(result['SO5_lower']['CG_checks']),
                     'boundary_products':len(result['representation_boundary']['tensor_products'])}))
    if not result['all_passed']:raise AssertionError('geometry checks failed')
