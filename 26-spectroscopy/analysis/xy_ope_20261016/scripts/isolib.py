import numpy as np, pickle, functools
R,RHO,SO4=pickle.load(open("/tmp/claude-0/-home-claude/c5748245-5074-54e5-a3b8-272a341a9b0b/scratchpad/reps.pkl","rb"))
DIM={k:R[k][1].shape[1] for k in R}; C2={k:R[k][2] for k in R}
REPC2={0:'1',2:'5',3:'10',5:'14',6:'35',8:'35p',9:'30',10:'81',14:'55'}
def _pick(ops,sub,s,m):
    V=sub.astype(complex)
    for O,t in zip(ops,[s[0]*(s[0]+1),s[1]*(s[1]+1),m[0],m[1]]):
        if V.shape[1]==0: return V
        Os=V.conj().T@O@V; w,v=np.linalg.eigh((Os+Os.conj().T)/2); V=V@v[:,np.abs(w-t)<1e-7]
    return V
def _ops(A,B): return (-sum(a@a for a in A),-sum(b@b for b in B),1j*A[2],1j*B[2])
def _ovec(O):
    """unit SO(4)-singlet (e5-zonal) vector of a symmetric traceless rep, in that rep's basis"""
    if O=='1': return np.ones(1)
    k,B,_=R[O]; e=np.zeros(5); e[4]=1; E=e
    for _ in range(k-1): E=np.multiply.outer(E,e)
    v=B.T@E.reshape(-1); return v/np.linalg.norm(v)
@functools.lru_cache(None)
def cg_iso(X,O,Z,block):
    s={'s0_s0':(0,0),'s1_s1':(1,1),'s2_s2':(2,2),'half':(0.5,0.5)}[block]; m=(0.5,0.5) if block=='half' else (0,0)
    if O=='1': return 1.0 if X==Z else 0.0
    nX,nO=DIM[X],DIM[O]
    G=[np.kron(a,np.eye(nO))+np.kron(np.eye(nX),b) for a,b in zip(RHO[X],RHO[O])]
    C=-0.5*sum(g@g for g in G); w,v=np.linalg.eigh((C+C.T)/2); E=v[:,np.abs(w-C2[Z])<1e-7]
    if E.shape[1]!=DIM[Z]: return np.nan if E.shape[1]==0 else -1.0   # absent / multiplicity>1
    A=[np.kron(a,np.eye(nO))+np.kron(np.eye(nX),b) for a,b in zip(SO4[X][0],SO4[O][0])]
    B=[np.kron(a,np.eye(nO))+np.kron(np.eye(nX),b) for a,b in zip(SO4[X][1],SO4[O][1])]
    z=_pick(_ops(A,B),E,s,m); x=_pick(_ops(*SO4[X]),np.eye(nX),s,m)
    if x.shape[1]!=1 or z.shape[1]!=1: return np.nan
    return float(abs(z[:,0].conj()@np.kron(x[:,0],_ovec(O))))
