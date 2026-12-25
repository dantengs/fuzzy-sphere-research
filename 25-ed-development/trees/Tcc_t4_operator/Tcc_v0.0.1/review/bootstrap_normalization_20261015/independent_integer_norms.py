import itertools, math, functools
from fractions import Fraction
import numpy as np
import sympy as sp

def basis(r,n=5):
    ix=list(itertools.combinations_with_replacement(range(n),r))
    E=np.zeros((len(ix),)+(n,)*r,dtype=np.int64)
    for a,tup in enumerate(ix):
        for p in set(itertools.permutations(tup)):
            E[(a,)+p]=1
    mult=E.reshape(len(ix),-1).sum(axis=1)
    T=np.array([E[(slice(None),)+(tup)+(slice(None),slice(None))].trace(axis1=-2,axis2=-1) for tup in itertools.combinations_with_replacement(range(n),r-2)])
    Di=sp.diag(*[sp.Rational(1,int(m)) for m in mult])
    T=sp.Matrix(T)
    C=Di-Di*T.T*(T*Di*T.T).inv()*T*Di
    L=sp.ilcm(*[q.q for q in C])
    Q=np.array(C*L,dtype=np.int64)
    print('basis',r,'dim',len(ix),'rank',C.rank(),'scale',L,'Q max',abs(Q).max(),'nonzero',np.count_nonzero(Q),flush=True)
    return ix,E,C,int(L),Q

b2,E2,C2,L2,Q2=basis(2)
b4,E4,C4,L4,Q4=basis(4)
M4=E4.reshape(70,25,25)
K444=np.einsum('aij,bjk,cki->abc',M4,M4,M4,optimize=True)
K442=np.einsum('aijkd,bijke,cde->abc',E4,E4,E2,optimize=True)
K222=np.einsum('aij,bjk,cki->abc',E2,E2,E2,optimize=True)
K224=np.einsum('aij,bkl,cijkl->abc',E2,E2,E4,optimize=True)

def norm(K,Qs,Ls):
    V=K
    for axis,Q in enumerate(Qs):
        V=np.moveaxis(np.tensordot(Q,V,axes=(1,axis)),0,axis)
        print('max partial',abs(V).max(),flush=True)
    numerator=sum(int(a)*int(b) for a,b in zip(K.flat,V.flat))
    return Fraction(numerator, math.prod(Ls))

for name,K,Qs,Ls in [('K222',K222,[Q2]*3,[L2]*3),('K224',K224,[Q2,Q2,Q4],[L2,L2,L4]),('K442',K442,[Q4,Q4,Q2],[L4,L4,L2]),('K444',K444,[Q4]*3,[L4]*3)]:
    print(name,'max',K.max(),'norm2',norm(K,Qs,Ls),flush=True)
