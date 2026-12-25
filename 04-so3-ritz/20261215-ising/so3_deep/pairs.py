"""Pair projectors in a spin-(N-1)/2 shell. No lookup tables or energies."""
from fractions import Fraction
from math import comb


def symmetric(n):
    """Return (r, L, degeneracy) for all symmetric orbital pairs."""
    if type(n) is not int or n < 2:
        raise ValueError("expected an integer orbital count N >= 2")
    return [(r, n-1-r, 2*(n-1-r)+1) for r in range(0,n,2)]


def projector_rows(n):
    """Yield t, first orbital, binomial weights, and rational (wave, norm²) pairs.

    At fixed i+j=t, factor out sqrt(binomial(n-1,i) binomial(n-1,j)).
    The remaining part of L^2 is a self-adjoint second-order difference
    operator preserving the filtration by polynomial degree. Orthogonalize
    even monomials in i-j in exact rational arithmetic and explicitly check
    their spin eigenvalues in the binomial gauge.
    """
    families = symmetric(n)
    m = n-1
    b = [comb(m,i) for i in range(n)]
    for t in range(2*m+1):
        low,high = max(0,t-m),min(m,t)
        nodes = list(range(low,high+1))
        w = [b[i]*b[t-i] for i in nodes]
        if sum(w)!=comb(2*m,t):
            raise ArithmeticError("contact normalization")
        table = []
        for r,spin,_ in families:
            if r>=len(nodes):
                break
            q = [Fraction((2*i-t)**r) for i in nodes]
            for p,z in table:
                c = sum(a*x*y for a,x,y in zip(w,p,q))/z
                q = [x-c*y for x,y in zip(q,p)]
            z = sum(a*x*x for a,x in zip(w,q))
            if not z>0 or q != q[::-1]:
                raise ArithmeticError("pair metric")
            for k,i in enumerate(nodes):
                j = t-i
                lo = i*(m-j)
                hi = (m-i)*j
                image = (m*(m+1)-lo-hi)*q[k]
                if lo:
                    image += lo*q[k-1]
                if hi:
                    image += hi*q[k+1]
                if image != spin*(spin+1)*q[k]:
                    raise ArithmeticError("pair spin")
            table.append((q,z))
        yield t, low, w, table


def columns(n):
    names = ["A"]+["X"+str(r) for r,_,_ in symmetric(n)]+["T"]
    return names+["D"+s for s in names]


def quadrupole(n,t):
    """Normalized contact quadrupole, zero trace in total pair spin n-1."""
    return Fraction(3*(t-n+1)**2,n*(n-1))-1


def trace_weights(n, mode="pole"):
    """Exact integration for ranks 0 and 2. A full trace is also available."""
    m = n-1
    if mode == "all":
        return {t:Fraction(1) for t in range(2*m+1)}
    if mode not in ("pole","shifted"):
        raise ValueError("trace mode")
    if mode=="shifted" and n<4:
        raise ValueError("alternate trace needs at least four orbitals")
    nodes = {t:(t-m)**2 for t in ((0,1,3) if mode=="shifted" else range(min(3,n)))}
    result = {}
    for t,x in nodes.items():
        total = Fraction(0)
        for a in range(-m,m+1):
            c = Fraction(1)
            for y in nodes.values():
                if x!=y:
                    c *= Fraction(a*a-y,x-y)
            total += c
        result[t] = total
    for k in (0,2,4):
        if sum(v*(t-m)**k for t,v in result.items()) != sum(a**k for a in range(-m,m+1)):
            raise ArithmeticError("quadrature")
    return result
