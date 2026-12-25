"""Independent SO(5) symmetric-traceless diagonal CG via harmonic polynomials.
No production numeric basis, Casimir eigensolver or tensor-slot action imported.
"""
import math,itertools,json

def compositions(n,k):
    if k==1:yield (n,);return
    for a in range(n+1):
        for rest in compositions(n-a,k-1):yield (a,)+rest

def branch_value(k,l):
    # H_l=(x1+i*x2)^l; harmonic completion sum a_j z^(k-l-2j) r4^(2j) H_l.
    coefficients={};a=1.
    for j in range((k-l)//2+1):
        nz=k-l-2*j
        for p in range(l+1):
            for q in compositions(j,4):
                powers=(l-p+2*q[0],p+2*q[1],2*q[2],2*q[3],nz)
                c=a*math.comb(l,p)*(1j**p)*math.factorial(j)/math.prod(math.factorial(t) for t in q)
                coefficients[powers]=coefficients.get(powers,0)+c
        a *= -(nz*(nz-1))/(4*(j+1)*(l+j+2))
    weights={m:abs(c)**2*math.prod(math.factorial(x) for x in m)/math.factorial(k) for m,c in coefficients.items()}
    norm=sum(weights.values())
    return sum(w*(5*m[4]-k)/math.sqrt(20) for m,w in weights.items())/norm

def factors(k):
    dim=(k+1)*(k+2)*(2*k+3)//6
    b=[branch_value(k,l) for l in range(k+1)]
    schur=math.sqrt(14/dim*sum((l+1)**2*v*v for l,v in enumerate(b)))
    return [v/schur for v in b]

def fixtures():
    assert abs(factors(1)[0]-math.sqrt(5/14)*4/math.sqrt(20))<1e-12
    assert abs(factors(1)[1]+math.sqrt(5/14)/math.sqrt(20))<1e-12
    assert abs(factors(2)[0]-1/math.sqrt(3))<1e-12
    assert abs(factors(2)[1]-1/(2*math.sqrt(3)))<1e-12
    assert abs(factors(2)[2]+1/math.sqrt(27))<1e-12
    assert factors(3)[0]>0 and factors(3)[3]<0
    assert factors(4)[0]>0 and factors(4)[4]<0
    return True

if __name__=='__main__':
    fixtures();print(json.dumps({k:factors(k) for k in [1,2,3,4]},indent=2))
