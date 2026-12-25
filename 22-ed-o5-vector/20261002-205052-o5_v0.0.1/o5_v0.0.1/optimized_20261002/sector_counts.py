"""Exact target multiplicities at fixed vector-flavour particle number Nv.

Used only to stop generating an already-complete orthogonal Gram sector.
The Hamiltonian is still allowed to couple Nv and Nv +/- 2.
"""
from collections import defaultdict
from count_irreps import DEN
from direct_basis import CHANNELS,_counted_multiplicities


def _weights_by_flavour(n):
    vector=[defaultdict(int) for _ in range(n+1)]
    scalar=[defaultdict(int) for _ in range(n+1)]
    vector[0][0,0,0]=1;scalar[0][0]=1
    used=0
    for m in range(1-n,n,2):
        for x,y in ((1,0),(-1,0),(0,1),(0,-1),(0,0)):
            for k in range(min(used,n-1),-1,-1):
                for (mz,q1,q2),count in vector[k].items():
                    vector[k+1][mz+m,q1+x,q2+y]+=count
            used+=1
    used=0
    for m in range(1-n,n,2):
        for k in range(min(used,n-1),-1,-1):
            for mz,count in scalar[k].items():scalar[k+1][mz+m]+=count
        used+=1
    return vector,scalar


def sector_multiplicities(n,ell,channel):
    a,b,p=CHANNELS[channel]
    vector,scalar=_weights_by_flavour(n)
    result={}
    for k in range(n+1):
        if (-1)**k!=p:continue
        def w(m,q1,q2):
            return sum(count*vector[k].get((m-ms,q1,q2),0)
                       for ms,count in scalar[n-k].items())
        value=sum(sign*(w(2*ell,a+x,b+y)-w(2*ell+2,a+x,b+y))
                  for (x,y),sign in DEN.items())
        if value<0:raise ArithmeticError('negative fixed-Nv multiplicity')
        result[k]=value
    expected=_counted_multiplicities(n).get((ell,a,b,p),0)
    if sum(result.values())!=expected:raise ArithmeticError('fixed-Nv counts fail parity-summed character count')
    return result


def build_optimized_basis(n,ell,channel,**kwargs):
    from contractions.coupled_basis import build_contracted_basis
    from .fast_kernel import FastPairKernel
    return build_contracted_basis(n,ell,channel,kernel_factory=FastPairKernel,
            sector_multiplicities=sector_multiplicities(n,ell,channel),**kwargs)
