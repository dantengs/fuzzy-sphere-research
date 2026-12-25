import numpy as np, itertools, math, pickle
d=5
def L(a,b):
    M=np.zeros((5,5)); M[a,b]=1; M[b,a]=-1; return M
GEN=[L(a,b) for a in range(5) for b in range(a+1,5)]
def kron_sum(M,k):
    I=np.eye(d); out=np.zeros((d**k,d**k))
    for p in range(k):
        T=np.array([[1.0]])
        for q in range(k): T=np.kron(T, M if q==p else I)
        out+=T
    return out
def perm_op(k,perm):
    n=d**k; P=np.zeros((n,n))
    for t in itertools.product(range(d),repeat=k):
        u=tuple(t[perm[i]] for i in range(k))
        P[np.ravel_multi_index(u,(d,)*k),np.ravel_multi_index(t,(d,)*k)]=1
    return P
def symmetrizer(k,group,sign=1):
    n=d**k; S=np.zeros((n,n)); cnt=0
    for p in itertools.permutations(group):
        perm=list(range(k))
        for a,b in zip(group,p): perm[a]=b
        sg=1
        if sign<0:
            inv=sum(1 for i in range(len(p)) for j in range(i+1,len(p)) if p[i]>p[j]); sg=(-1)**inv
        S+=sg*perm_op(k,perm); cnt+=1
    return S/cnt
def rangeof(P):
    u,s,vt=np.linalg.svd(P); return u[:,s>1e-9]
def eigsp(Cmat,sub,val):
    Cs=sub.T@Cmat@sub; w,v=np.linalg.eigh((Cs+Cs.T)/2); return sub@v[:,np.abs(w-val)<1e-7]
def build(k,C2,sub):
    C=-0.5*sum(kron_sum(M,k)@kron_sum(M,k) for M in GEN); return eigsp(C,sub,C2)
R={}
R['1']=(0,np.ones((1,1)),0)
R['5']=(1,np.eye(5),2)
R['10']=(2,build(2,3,rangeof(symmetrizer(2,[0,1],-1))),3)
R['14']=(2,build(2,5,rangeof(symmetrizer(2,[0,1]))),5)
R['30']=(3,build(3,9,rangeof(symmetrizer(3,[0,1,2]))),9)
R['35']=(3,build(3,6,rangeof(symmetrizer(3,[0,1]))),6)
R['55']=(4,build(4,14,rangeof(symmetrizer(4,[0,1,2,3]))),14)
R['81']=(4,build(4,10,rangeof(symmetrizer(4,[0,1,2]))),10)
A=symmetrizer(4,[0,1],-1)@symmetrizer(4,[2,3],-1); S=(np.eye(625)+perm_op(4,[2,3,0,1]))/2
R['35p']=(4,build(4,8,rangeof(A@S@A)),8)
for k,v in R.items(): assert v[1].shape[1]==int({'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'55':55,'81':81,'35p':35}[k]),(k,v[1].shape)
print("dims ok")
def rho(key,M):
    k,B,_=R[key]
    return np.zeros((1,1)) if k==0 else B.T@kron_sum(M,k)@B
RHO={key:[rho(key,M) for M in GEN] for key in R}
Aop=[0.5*(L(1,2)+L(0,3)),0.5*(L(2,0)+L(1,3)),0.5*(L(0,1)+L(2,3))]
Bop=[0.5*(L(1,2)-L(0,3)),0.5*(L(2,0)-L(1,3)),0.5*(L(0,1)-L(2,3))]
SO4={key:([rho(key,M) for M in Aop],[rho(key,M) for M in Bop]) for key in R}
pickle.dump((R,RHO,SO4),open("/tmp/claude-0/-home-claude/c5748245-5074-54e5-a3b8-272a341a9b0b/scratchpad/reps.pkl","wb"))
print("saved")
