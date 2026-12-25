"""N=4,6 whole-space cross-check, *only* at the central M=0 cut.

Diagonalizing the compressed L² at eigenvalue 6 is valid here only because
all compatible sector copies are present. A truncated frame can have a
spurious Ritz value of 6. This check does not implement a T sweep.
"""
import sys
import numpy as np
from spin_dmrg.sweep import Sweeps,reachable,peak
from spin_dmrg.environment import Block,layout,partner
from spin_dmrg.fastenv import grow
from spin_dmrg.action import prepare
from spin_dmrg.joint import gram_blocks


def check(N):
    if N not in (4,6):
        raise ValueError(N)
    g,k = .957361,N//2
    a = Sweeps(N,g,2,1200702+N*10000,1024,0,joint=True,joint_full=True)
    left,right = reachable(N)
    def count(M):
        return sum(n*right[k].get((*partner(q,N)[:3],2*M-q[3]),0) for q,n in left[k].items())

    pairs = []
    for index,h in enumerate(a.models):
        L = Block()
        for site in range(k):
            feasible = {q for q in left[site+1] if partner(q,N) in right[site+1]}
            L = grow(L,h,site,False,*layout(L.dims,site,N,feasible))
        R = a.blocks[k+1][index]
        R = grow(R,h,k,True,*layout(R.dims,k,N,{partner(q,N) for q in feasible}))
        pairs.append((L,R))
    angular,physical = a.models
    op,_ = prepare(physical,k,*pairs[1],2)
    ref,_ = prepare(angular,k,*pairs[0],2)
    if op.size!=count(0) or op._offset!=ref._offset:
        raise ArithmeticError("basis incomplete")
    diag,edge,starts,_ = gram_blocks(angular,k,*pairs[0],op)
    def layer(n):
        return slice(starts[n],starts[n]+len(diag[n]))
    K = np.zeros((op.size,op.size))
    for n,B in diag.items():
        K[layer(n),layer(n)] = B
    for n,B in edge.items():
        K[layer(n),layer(n-1)] = B
        K[layer(n-1),layer(n)] = B.T
    if np.max(abs(K-K.T))>1e-10:
        raise ArithmeticError("non-Hermitian L²")
    w,z = np.linalg.eigh(K)
    S,T = (z[:,abs(w-ell*(ell+1))<1e-9] for ell in (0,2))
    counts = [count(i) for i in range(4)]
    if (S.shape[1],T.shape[1])!=(counts[0]-counts[1],counts[2]-counts[3]):
        raise ArithmeticError((S.shape,T.shape,counts))
    def H(v):
        return op.apply(v)+physical.shift*v
    HT = np.column_stack([H(v) for v in T.T])
    cross = np.linalg.norm(S.T@HT)
    e,u = np.linalg.eigh(T.T@HT)
    x = T@u[:,0]
    hres = np.linalg.norm(H(x)-e[0]*x)
    lres = np.linalg.norm(ref.apply(x)+(angular.shift-6)*x)
    print("full-space",N,"M multiplicities",counts,"S",S.shape[1],"T",T.shape[1],
          "S.T H T Frobenius",cross,"lowest T",e[0],"physical H residual",hres,
          "L²-6 residual",lres,"peak KiB",peak(),flush=True)
    if not max(cross,hres,lres)<1e-9:
        raise ArithmeticError("unresolved spin or energy")


if __name__=="__main__":
    for arg in sys.argv[1:]:
        check(int(arg))
