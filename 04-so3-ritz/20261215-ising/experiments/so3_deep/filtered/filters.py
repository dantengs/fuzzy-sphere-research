"""Symmetry projectors for the independent finite-shell convergence test.

The spectral grids follow from angular momentum addition and highest weights
only. No Hamiltonian eigenvalue, eigenvector, or fitted parameter is an input.
"""
from functools import lru_cache

import numpy as np


LABELS = {"S":(0,0,1),"J":(2,3,-1),"T":(6,0,1)}


def grids(n):
    if type(n) is not int or n<3:
        raise ValueError("shell")
    orbital = tuple(j*(j+1) for j in range(n*n//2+1))
    internal = tuple(sorted({(a*(a+3)+b*(b+1))//2
                             for a in range(n+1) for b in range(a+1)}))
    return orbital,internal


@lru_cache(None)
def coefficients(grid, target):
    """q gives a cardinal polynomial 1-(X-target)q(2X/max(X)-1)."""
    if not (len(grid)>1 and tuple(sorted(set(grid)))==grid and grid[0]==0 and target in grid):
        raise ValueError("grid")
    nodes = 2.*np.asarray(grid)/grid[-1]-1.
    distance = np.asarray(grid,dtype=float)-target
    desired = np.divide(1.,distance,out=np.zeros_like(distance),where=distance!=0)
    mask = distance!=0
    for k in (1,2,3,4,6,8,12):
        matrix = np.polynomial.chebyshev.chebvander(nodes,k*len(grid))
        coeff,_,rank,sigma = np.linalg.lstsq(matrix,desired,rcond=1.e-12)
        if (rank==len(grid) and sigma[0]<=1.e6*sigma[-1] and
                np.linalg.norm(coeff,1)<=8 and
                np.max(np.abs(distance*(matrix@coeff)-mask))<1.e-10):
            # Separate evaluation of the selected polynomial at exact grid ratios.
            long_nodes = 2*np.asarray(grid,np.longdouble)/grid[-1]-1
            values = np.polynomial.chebyshev.chebval(long_nodes,coeff.astype(np.longdouble))
            if np.max(np.abs(distance*values-mask))<1.e-10:
                coeff.flags.writeable = False
                return coeff
    raise ArithmeticError("no stable polynomial for this grid")


def apply(series,scaled,x):
    """Chebyshev recurrence. The operator supplied has spectrum in [-1,1]."""
    t0,t1 = x,scaled(x)
    y = series[0]*t0+series[1]*t1
    for weight in series[2:]:
        t0,t1 = t1,2*scaled(t1)-t0
        y += weight*t1
    if not np.all(np.isfinite(y)):
        raise ArithmeticError("nonfinite polynomial")
    return y


class Projector:
    def __init__(self,shell,channel):
        self.shell = shell
        self.sign = LABELS[channel][2]
        self.filters = []
        for grid,target,modes in zip(grids(shell.n),LABELS[channel][:2],
                                     (shell.angular,shell.spin)):
            self.filters.append((coefficients(grid,target),2./grid[-1],modes,target))

    def __call__(self,x):
        def ph(v):
            return (v+self.sign*v[self.shell.parity])*.5
        y = ph(x)
        for series,scale,modes,target in self.filters:
            # Filter the defect to avoid subtracting nearly equal large terms
            # in p(X)y when y is already in the desired representation.
            defect = self.shell.squared(modes,y)-target*y
            y = y-apply(series,lambda v: scale*self.shell.squared(modes,v)-v,defect)
        return ph(y)
