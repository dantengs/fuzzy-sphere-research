"""SO(5) tensor-representation CG magnitudes, reconstructed without pickle.

Generators are real antisymmetric L_ab with fundamental C2=2 under
C2=-sum(L_ab**2)/2. Unit CG columns imply lambda_3j=sqrt(dim Z)*lambda_iso.
This module never opens reps.pkl. Cache files contain only numeric arrays.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
os.environ.setdefault('OMP_NUM_THREADS', '2')
import functools, itertools, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, svd

HERE=Path(__file__).resolve().parent
DIM={'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'35p':35,'55':55,'81':81}
C2={'1':0,'5':2,'10':3,'14':5,'30':9,'35':6,'35p':8,'55':14,'81':10}
KS={'1':0,'5':1,'14':2,'30':3,'55':4}
SECTORS={'s0_s0':(0,0),'half':(.5,.5),'s1_s1':(1,1),'s2_s2':(2,2)}
def L(a,b):
    x=np.zeros((5,5)); x[a,b]=1; x[b,a]=-1; return x
GEN=[L(a,b) for a in range(5) for b in range(a+1,5)]
def tensor_sum(g,k):
    ans=np.zeros((5**k,5**k))
    for p in range(k):
        a=np.ones((1,1))
        for q in range(k): a=np.kron(a,g if q==p else np.eye(5))
        ans+=a
    return ans
@functools.lru_cache(None)
def tensor_generators(k): return [tensor_sum(g,k) for g in GEN]
@functools.lru_cache(None)
def tensor_casimir(k): return -.5*sum(g@g for g in tensor_generators(k))
def permutation(k,p):
    cols=np.arange(5**k); rows=np.ravel_multi_index(np.array(np.unravel_index(cols,(5,)*k))[list(p)],(5,)*k)
    a=np.zeros((5**k,5**k)); a[rows,cols]=1; return a
def symmetrizer(k,positions,antisymmetric=False):
    out=np.zeros((5**k,5**k)); count=0
    for p in itertools.permutations(positions):
        perm=list(range(k))
        for a,b in zip(positions,p): perm[a]=b
        inv=sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
        out+=((-1)**inv if antisymmetric else 1)*permutation(k,perm); count+=1
    return out/count
def extract(k,c2,projector):
    u,s,_=svd(projector,full_matrices=False); b=u[:,s>1e-9]
    c=b.T@tensor_casimir(k)@b; w,v=eigh((c+c.T)/2)
    return b@v[:,abs(w-c2)<1e-7]
def build_reps():
    specs={'10':(2,symmetrizer(2,[0,1],True)), '14':(2,symmetrizer(2,[0,1])),
           '30':(3,symmetrizer(3,[0,1,2])), '35':(3,symmetrizer(3,[0,1])),
           '55':(4,symmetrizer(4,[0,1,2,3])), '81':(4,symmetrizer(4,[0,1,2]))}
    a=symmetrizer(4,[0,1],True)@symmetrizer(4,[2,3],True)
    specs['35p']=(4,a@((np.eye(625)+permutation(4,[2,3,0,1]))/2)@a)
    reps={'1':(0,np.ones((1,1))), '5':(1,np.eye(5))}
    for key,(k,p) in specs.items():
        reps[key]=(k,extract(k,C2[key],p)); assert reps[key][1].shape[1]==DIM[key]
    return reps
def load_reps():
    path=HERE/'trusted_reps_numeric_v1.npz'
    if path.exists():
        with np.load(path,allow_pickle=False) as f: return {key:(int(f['k_'+key]),f['B_'+key]) for key in DIM}
    reps=build_reps()
    np.savez_compressed(path,**{field+'_'+key:value for key,(k,b) in reps.items() for field,value in [('k',np.array(k)),('B',b)]})
    return reps

class Calculator:
    def __init__(self):
        self.reps=load_reps(); self.rho={}; self.so4={}; self.zonal={}; self.rep_checks={}
        A=[.5*(L(1,2)+L(0,3)),.5*(L(2,0)+L(1,3)),.5*(L(0,1)+L(2,3))]
        B=[.5*(L(1,2)-L(0,3)),.5*(L(2,0)-L(1,3)),.5*(L(0,1)-L(2,3))]
        for key,(k,b) in self.reps.items():
            gs=[np.zeros((1,1))]*10 if not k else [b.T@g@b for g in tensor_generators(k)]
            self.rho[key]=gs
            self.so4[key]=tuple([np.zeros((1,1))]*3 if not k else [b.T@tensor_sum(g,k)@b for g in group] for group in [A,B])
            self.rep_checks[key]={'dimension':b.shape[1], 'orthogonality_max':float(np.max(abs(b.T@b-np.eye(DIM[key])))),
                 'casimir_max':float(np.max(abs(-.5*sum(g@g for g in gs)-C2[key]*np.eye(DIM[key]))))}
            if key in KS:
                v=b[-1].copy(); self.zonal[key]=v/np.linalg.norm(v)
    @staticmethod
    def pick(ops,V,targets):
        V=V.astype(complex)
        for O,t in zip(ops,targets):
            if V.shape[1]==0: break
            a=V.conj().T@O@V; w,v=eigh((a+a.conj().T)/2); V=V@v[:,abs(w-t)<1e-7]
        return V
    @staticmethod
    def ops(A,B): return [-sum(a@a for a in A),-sum(b@b for b in B),1j*A[2],1j*B[2]]
    @functools.lru_cache(None)
    def component(self,key,sector):
        s=SECTORS[sector]; m=.5 if sector=='half' else 0
        return self.pick(self.ops(*self.so4[key]),np.eye(DIM[key]),[s[0]*(s[0]+1),s[1]*(s[1]+1),m,m])
    @functools.lru_cache(None)
    def product(self,X,O):
        # The cross-term identity avoids ten large dense G@G products.
        nx,no=DIM[X],DIM[O]
        c=(C2[X]+C2[O])*np.eye(nx*no)-sum(np.kron(a,b) for a,b in zip(self.rho[X],self.rho[O]))
        w,v=eigh(c)
        def prod(group): return [np.kron(a,np.eye(no))+np.kron(np.eye(nx),b) for a,b in zip(self.so4[X][group],self.so4[O][group])]
        return w,v,self.ops(prod(0),prod(1))
    def factor(self,X,O,Z,sector):
        x=self.component(X,sector); zown=self.component(Z,sector)
        if x.shape[1]!=1 or zown.shape[1]!=1:
            return {'status':'sector_component_absent_or_nonunique','factor':None,'source_component_dim':x.shape[1],'target_component_dim':zown.shape[1]}
        if O=='1': return {'status':'supported' if X==Z else 'representation_forbidden','factor':1. if X==Z else 0.}
        if O not in self.zonal: return {'status':'insertion_has_no_SO4_singlet','factor':None}
        w,v,ops=self.product(X,O); E=v[:,abs(w-C2[Z])<1e-7]
        if E.shape[1]==0: return {'status':'representation_forbidden','factor':0.}
        if E.shape[1]!=DIM[Z]:
            return {'status':'irrep_multiplicity_unresolved','factor':None,'casimir_eigenspace_dim':E.shape[1],'expected_dim':DIM[Z]}
        s=SECTORS[sector]; m=.5 if sector=='half' else 0
        z=self.pick(ops,E,[s[0]*(s[0]+1),s[1]*(s[1]+1),m,m])
        if z.shape[1]!=1: return {'status':'coupled_component_nonunique','factor':None}
        value=float(abs(z[:,0].conj()@np.kron(x[:,0],self.zonal[O])))
        return {'status':'supported' if value>1e-10 else 'component_zero','factor':value}
    def trace_tensor(self,a,b,c):
        ranks=[KS[t] for t in [a,b,c]]; ka,kb,kc=ranks
        if (ka+kb+kc)%2 or min(ka+kb-kc,ka+kc-kb,kb+kc-ka)<0: return None
        nab=(ka+kb-kc)//2; nac=ka-nab; nbc=kb-nab
        ab=list(range(nab)); ac=list(range(nab,nab+nac)); bc=list(range(nab+nac,nab+nac+nbc))
        n=nab+nac+nbc
        ts=[self.reps[t][1].reshape((5,)*KS[t]+(DIM[t],)) for t in [a,b,c]]
        return np.einsum(ts[0],ab+ac+[n],ts[1],ab+bc+[n+1],ts[2],ac+bc+[n+2],[n,n+1,n+2],optimize=True)
    def trace(self,a,b,c):
        if not all(t in KS for t in [a,b,c]): return None
        t=self.trace_tensor(a,b,c)
        if t is None: return None
        return {'K':float(np.linalg.norm(t)), 'zonal_contraction':float(np.einsum('ijk,i,j,k',t,self.zonal[a],self.zonal[b],self.zonal[c]))}
    def exchange(self,a,c):
        n=DIM[a]
        cas=2*C2[a]*np.eye(n*n)-sum(np.kron(g,g) for g in self.rho[a])
        _,v=eigh(cas,subset_by_value=[C2[c]-1e-7,C2[c]+1e-7])
        if not v.shape[1]: return {'status':'representation_forbidden','sign':None,'symmetric_copies':0,'antisymmetric_copies':0}
        swap=v.reshape(n,n,-1).transpose(1,0,2).reshape(n*n,-1)
        w=eigh(v.T@swap,eigvals_only=True)
        plus=int(np.sum(abs(w-1)<1e-7))//DIM[c]; minus=int(np.sum(abs(w+1)<1e-7))//DIM[c]
        assert (plus+minus)*DIM[c]==len(w)
        return {'status':'supported' if plus+minus==1 else 'multiplicity_resolved_by_exchange' if plus==minus==1 else 'multiplicity_not_resolved_by_exchange',
                'sign':1 if plus and not minus else -1 if minus and not plus else None,
                'symmetric_copies':plus,'antisymmetric_copies':minus}

def generate(path=None):
    calc=Calculator(); result={'rep_dims':DIM,'factors':{},'tensor_products':{},'trace_K':{},'checks':{'representations':calc.rep_checks}}
    for x,o in itertools.product(DIM,['1','5','14']):
        for z in DIM:
            eigdim=(DIM[z] if x==z else 0) if o=='1' else int(np.sum(abs(calc.product(x,o)[0]-C2[z])<1e-7))
            assert eigdim%DIM[z]==0
            mult=eigdim//DIM[z]
            result['tensor_products']['|'.join([x,o,z])]={'status':'representation_forbidden' if mult==0 else 'supported' if mult==1 else 'irrep_multiplicity_unresolved',
                'multiplicity':mult,'casimir_eigenspace_dim':eigdim,'target_dimension':DIM[z]}
        for z,sector in itertools.product(DIM,SECTORS):
            result['factors']['|'.join([x,o,z,sector])]=calc.factor(x,o,z,sector)
        print('CG',x,o,flush=True)
    trace_checks=[]
    for a,b,c in itertools.combinations_with_replacement(KS,3):
        if not any(t in ['1','5','14'] for t in [a,b,c]): continue
        t=calc.trace(a,b,c)
        if not t: continue
        maxerr=0.
        for x,o,z in set(itertools.permutations([a,b,c])):
            result['trace_K']['|'.join([x,o,z])]=t['K']
            if o in ['1','5','14']:
                entry=result['factors']['|'.join([x,o,z,'s0_s0'])]
                if entry['status']=='supported':
                    predicted=t['K']*entry['factor']/math.sqrt(DIM[z]); maxerr=max(maxerr,abs(predicted-abs(t['zonal_contraction'])))
        trace_checks.append({'reps':[a,b,c],**t,'max_CG_trace_permutation_residual':maxerr})
    result['checks']['trace']=trace_checks
    result['checks']['max_trace_residual']=max(t['max_CG_trace_permutation_residual'] for t in trace_checks)
    result['checks']['spin_factor']={str(l):math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l)) for l in range(5)}
    result['exchange_parity']={'|'.join([a,a,c]):calc.exchange(a,c) for a in ['1','5','14'] for c in DIM}
    result['exchange_parity']['35|35|14']=calc.exchange('35','14')
    output=Path(path) if path else HERE/'cg_factors.json'
    output.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('Saved',output,'max trace residual',result['checks']['max_trace_residual'],flush=True)
if __name__=='__main__': generate()
