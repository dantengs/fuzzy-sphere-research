from math import sqrt
import numpy as np
def require(ok,msg):
    if not ok:
        raise RuntimeError(msg)


def ladder(k):
    # Highest weight annihilated by L_+, then descend with total L_-.
    # Unlike the kernel this never evaluates a Hahn polynomial.
    ell=4-k
    s=4+ell
    v=np.zeros((5,5))
    v[ell,4]=1.
    def raise_at(i):
        return sqrt((i+1)*(4-i))
    for i in range(ell+1,5):
        v[i,s-i]=-v[i-1,s-i+1]*raise_at(i-1)/raise_at(s-i)
    v/=np.linalg.norm(v)
    lower=np.diag([raise_at(i) for i in range(4)],1)
    for m in range(ell,-ell-1,-1):
        require(abs(np.linalg.norm(v)-1)<1e-12 and np.max(abs(v-(-1)**k*v.T))<1e-12,"reference CG")
        yield [(float(v[i,j]),int(i),int(j)) for i,j in zip(*v.nonzero())]
        if m>-ell:
            v=(lower@v+v@lower.T)/sqrt((ell+m)*(ell-m+1))


