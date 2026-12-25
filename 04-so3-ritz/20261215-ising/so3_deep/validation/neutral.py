"""Small-shell convergence check. Exponential validation cost, never a solver input."""
from itertools import combinations
from math import comb, factorial

import numpy as np
from scipy.sparse import csr_matrix


def neutral_basis(n):
    """Fixed (n_0-n_3,n_1-n_2,M)=(0,0,0) and 2n particles."""
    if not (type(n) is int and 2<=n<=15):
        raise ValueError("the validation basis uses signed 64-bit words")
    def paired(k,a,b):
        orbital = []
        for occupied in combinations(range(n),k):
            orbital.append((sum(occupied),sum(1<<(4*i) for i in occupied)))
        groups = {}
        for x,u in orbital:
            for y,v in orbital:
                groups.setdefault(x+y,[]).append((u<<a)|(v<<b))
        return groups

    vectors = []
    for k in range(n+1):
        q = paired(k,1,2)
        for w,states in paired(n-k,0,3).items():
            other = q.get(n*(n-1)-w)
            if other:
                vectors.append(np.bitwise_or.outer(np.array(states,dtype=np.int64),
                                                   np.array(other,dtype=np.int64)).ravel())
    result = np.sort(np.concatenate(vectors))
    if np.any(np.diff(result)<=0) or len(result)>=2**31:
        raise ArithmeticError("invalid determinant index")
    return result


def _parity(x):
    y = x^(x>>32)
    y ^= y>>16
    y ^= y>>8
    y ^= y>>4
    y &= 15
    return 1-2*((0x6996>>y)&1)


def _incidence(basis,terms,remove_pair,weighted=False):
    """Rows are full intermediate bit patterns, including all changed charges.

    Pair removal fixes the pair orbital sum t by the M of the remaining state.
    For one-body action the target sector need not coincide with the source.
    """
    targets, indices, values, weights = [],[],[],[]
    for a,b,c,t in terms:
        if a==b:
            raise ValueError("distinct sites expected")
        if not c:
            continue
        mask = (1<<a)|(1<<b)
        src = np.flatnonzero((basis&mask)==(mask if remove_pair else (1<<a)))
        if not len(src):
            continue
        x = basis[src]
        # Both CAR signs combined. Sites are toggled in a,b order.
        lo,hi = min(a,b),max(a,b)
        sign = _parity(x&((1<<hi)-(2<<lo)))
        if remove_pair and b<a:
            sign = -sign
        targets.append(x^mask)
        indices.append(src.astype(np.int32))
        values.append(sign*c)
        if weighted:
            weights.append(np.full(len(x),t,dtype=np.int16))
    if not targets:
        raise ArithmeticError("empty image")
    y = np.concatenate(targets)
    col = np.concatenate(indices)
    amplitude = np.concatenate(values).astype(float)
    del targets,indices,values
    order = np.argsort(y,kind="stable")
    y = y[order]
    starts = np.r_[0,np.flatnonzero(y[1:]!=y[:-1])+1,len(y)]
    mat = csr_matrix((amplitude[order],col[order],starts),shape=(len(starts)-1,len(basis)))
    if not weighted:
        return mat
    pieces = np.concatenate(weights)[order]
    if np.any((pieces[1:]!=pieces[:-1])&(y[1:]==y[:-1])):
        raise ArithmeticError("inconsistent pair sum")
    return mat,pieces[starts[:-1]]


def _contact(n,flavor):
    for i in range(n):
        for j in range(n):
            coeff = (comb(n-1,i)*comb(n-1,j)/comb(2*n-2,i+j))**.5
            for a,b,scale in flavor:
                yield 4*i+a,4*j+b,scale*coeff,i+j


def angular(n,states):
    return _incidence(states,((4*i+a,4*(i+1)+a,((i+1)*(n-1-i))**.5,None)
                              for i in range(n-1) for a in range(4)),False)


def spin(n,states):
    # Root operators in the fundamental spinor. Cartan vanishes on the
    # neutral subspace, so a raising operator suffices for each positive root.
    for weight,changes in ((1.,[(0,3,1)]),(1.,[(1,2,1)]),
                           (.5,[(0,1,1),(2,3,-1)]),(.5,[(0,2,1),(1,3,1)])):
        yield _incidence(states,((4*i+b,4*i+a,weight**.5*coefficient,None)
                                 for i in range(n) for a,b,coefficient in changes),False)


def particle_hole(n,states):
    """The conventional raw phase is +1 at zero Cartan, M=0 and half filling."""
    partners = np.zeros(len(states),dtype=np.int64)
    for i in range(4*n):
        partners = 2*partners + (1-((states>>i)&1))
    indices = np.searchsorted(states,partners)
    if not np.array_equal(states[indices],partners) or not np.array_equal(indices[indices],np.arange(len(states))):
        raise ArithmeticError("particle-hole map")
    return indices


def shell(n,states):
    """Spin(5) average in local pair coordinates, before normalization."""
    a = np.zeros(len(states))
    j = np.zeros(len(states))
    x = states.copy()
    counts = {}
    for code in (3,5,9,6,10,12):
        counts[code] = np.zeros(len(states),dtype=np.int16)
    for i in range(n):
        four = x&15
        for code,array in counts.items():
            array += (four==code)
        j += (i-(n-1)/2)*((four&1)+((four>>1)&1)-((four>>2)&1)-((four>>3)&1))
        x >>= 4
    mask = (sum(counts.values())==n)&(counts[3]==counts[12])&(counts[5]==counts[10])
    fact = factorial
    for idx in np.flatnonzero(mask):
        k,l,p,q = [int(counts[key][idx]) for key in (3,5,9,6)]
        h = k+l
        a[idx] = 6*(-1)**k*fact(k)*fact(l)*fact(p+h+1)*fact(q+h+1)/(fact(h+1)*fact(n+3))
    return a,j


def _orbitals(n,r):
    """Two-body spin algebra only. No many-body eigensystem."""
    m = n-1
    for t in range(r,2*m-r+1):
        inds = np.arange(max(0,t-m),min(t,m)+1)
        i,j = inds,t-inds
        diag = m*(m+1)-i*(m-j)-(m-i)*j
        off = np.sqrt(((m-i)*(i+1)*j*(m-j+1))[:-1])
        ev,rot = np.linalg.eigh(np.diag(diag)+np.diag(off,1)+np.diag(off,-1))
        if abs(ev[-1-r]-(m-r)*(m-r+1))>1.e-10:
            raise ArithmeticError("pair projector")
        for i,v in zip(inds,rot[:,-1-r]):
            for a,b in ((0,3),(1,2)):
                yield 4*int(i)+a,4*(t-int(i))+b,float(v),t


class Shell:
    """Represent H by charge-changing pair-removal maps and their adjoints."""
    def __init__(self,n):
        self.n = n
        s = self.states = neutral_basis(n)
        self.a,self.current = shell(n,s)
        self.parity = particle_hole(n,s)
        self.angular = [angular(n,s)]
        self.spin = list(spin(n,s))
        self.plus,self.t = _incidence(s,_contact(n,[(0,3,1),(1,2,1)]),True,True)
        self.q = 3.*(self.t.astype(float)-n+1)**2/(n*(n-1))-1
        signed_modes = [[(0,3,1),(1,2,-1)]]
        signed_modes.extend([[(f,g,2.**.5)] for f,g in ((0,1),(0,2),(1,3),(2,3))])
        self.energy,self.weights = [],[]
        for mode in signed_modes:
            energy,t = _incidence(s,_contact(n,mode),True,True)
            self.energy.append(energy)
            self.weights.append((t.astype(float)-n+1)/(n-1))

    @staticmethod
    def squared(modes,x):
        out = np.zeros_like(x)
        if x.ndim==2 and x.shape[1]>8:
            for i in range(0,x.shape[1],8):
                out[:,i:i+8] = Shell.squared(modes,x[:,i:i+8])
            return out
        for a in modes:
            out += a.T@(a@x)
        return out

    def h(self,x):
        return self.squared(self.energy,x)

    def dipole(self,x):
        """Particle-hole odd energy moment in positive-channel variables."""
        def act(u):
            return sum(a.T@(w*(a@u)) for a,w in zip(self.energy,self.weights))
        return .5*(act(x)-act(x[self.parity])[self.parity])

    def potential(self,x):
        return self.plus.T@(self.plus@x)

    def quadrupole(self,x):
        """PH-even second moment of the full H in its five positive channels."""
        def act(v):
            y = np.zeros_like(v)
            for m,w in zip(self.energy,self.weights):
                # w is (t-N+1)/(N-1) for each pair annihilation row.
                coeff = 3.*(self.n-1)/self.n*w*w-1.
                y += m.T@(coeff*(m@v))
            return y
        return .5*(act(x)+act(x[self.parity])[self.parity])

    def stress(self,x):
        # The original PH-even pairing quadrupole. It gives minus the
        # full energy quadrupole on A. Do not extend this relation to psi.
        def q(v):
            scale = self.q if v.ndim==1 else self.q[:,None]
            return self.plus.T@(scale*(self.plus@v))
        return (q(x)+q(x[self.parity])[self.parity])*.5

    def seeds(self):
        a,n = self.a,self.n
        va = self.potential(a)
        seeds = [a]
        # Span the original contact-orthogonal directions by projecting
        # independent pair kernels off the whole {A,H A} metric plane.
        if n>=5:
            plane = np.column_stack([a,va])
            frame,_ = np.linalg.qr(plane)
            for r in range(2,2*((n+1)//2-1),2):
                mode = _incidence(self.states,_orbitals(n,r),True)
                x = mode.T@(mode@a)
                seeds.append(x-frame@(frame.T@x))
        return {"S":np.column_stack(seeds),"J":(a*self.current)[:,None],
                "T":self.stress(a)[:,None]}

    def differences(self,x,channel):
        ell,c,p = {"S":(0,0,1),"T":(2,0,1),"J":(1,3,-1)}[channel]
        yield self.squared(self.angular,x)-ell*(ell+1)*x
        yield self.squared(self.spin,x)-c*x
        yield x[self.parity]-p*x
