"""Independent neutral-spectrum control. Validation only, exponential cost.

Construct the basis by paired charge counting. Assemble H with the original
density and singlet channels in orbital pair sums. No Ritz seeds or outputs
are supplied here. The random-start control never passes states to the solver.
"""
from itertools import combinations
from math import comb, sqrt

import numpy as np
from scipy.sparse import coo_matrix, vstack
from scipy.sparse.linalg import LinearOperator, eigsh


def states(n):
    def half(a,b):
        choices = {}
        for filled in combinations([(i,f) for i in range(n) for f in (a,b)],n):
            charge = sum(f<2 for i,f in filled)
            total = sum(i for i,f in filled)
            key = (charge,total)
            choices.setdefault(key,[]).append(sum(1<<(4*i+f) for i,f in filled))
        return choices
    right = half(1,3)
    elements = []
    for (c,m),v in half(0,2).items():
        peers = right.get((n-c,n*(n-1)-m))
        if peers:
            elements.extend(i+j for i in v for j in peers)
    basis = np.array(sorted(elements),dtype=np.int64)
    if not np.all(basis[1:]>basis[:-1]):
        raise ArithmeticError("duplicate")
    return basis


def phases(x,n):
    """Prefix parity for each orbital-flavor site, checked with standard PH."""
    signs = np.empty((4*n,len(x)),dtype=np.int8)
    value = np.ones(len(x),dtype=np.int8)
    partner = np.zeros_like(x)
    phase = value.copy()
    for a in range(4*n):
        signs[a] = value
        occupied = (x>>a)&1
        value *= (1-2*occupied).astype(np.int8)
        dest = 4*n-1-a
        sector = (-1)**(dest+n-1-a//4)*(1 if a%4<2 else -1)
        if sector<0:
            phase[occupied.astype(bool)] *= -1
        partner |= (1-occupied)<<dest
    index = np.searchsorted(x,partner)
    if not (np.array_equal(x[index],partner) and np.all(phase==1)):
        raise ArithmeticError("particle-hole sign")
    return signs,index


def incidence(basis,signs,rules,removal):
    y,cols,data = [],[],[]
    for a,b,scale in rules:
        if not scale:
            continue
        keep = ((basis>>a)&1).astype(bool)
        if a==b:
            if removal:
                raise ArithmeticError("Pauli exclusion")
            index = np.nonzero(keep)[0]
            target = basis[index]
            factor = np.ones(len(index))
        else:
            keep &= ((basis>>b)&1)==int(removal)
            index = np.nonzero(keep)[0]
            target = basis[index]^(1<<a)^(1<<b)
            factor = signs[a,index]*signs[b,index]*(-1 if a<b else 1)
        if len(index):
            y.append(target)
            cols.append(index)
            data.append(factor*scale)
    if not y:
        raise ArithmeticError("empty transition")
    unique,ix = np.unique(np.concatenate(y),return_inverse=True)
    return coo_matrix((np.concatenate(data),(ix,np.concatenate(cols))),
                      shape=(len(unique),len(basis))).tocsr()


def _multiply(mats,x):
    result = np.zeros_like(x)
    if x.ndim==2 and x.shape[1]>4:
        for i in range(0,x.shape[1],4):
            result[:,i:i+4] = _multiply(mats,x[:,i:i+4])
        return result
    for weight,a in mats:
        result += weight*(a.T@(a@x))
    return result


def _sp4():
    # All Pauli products preserving the antisymmetric tensor. Every
    # nonzero imaginary generator may be multiplied by -i inside T†T.
    sigma = [np.eye(2),np.array([[0,1],[1,0]]),
             np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    omega = np.zeros((4,4))
    omega[0,3] = omega[1,2] = 1
    omega -= omega.T.copy()
    ans = []
    for u in sigma:
        for v in sigma:
            t = np.kron(u,v)
            if np.any(t@omega+omega@t.T):
                continue
            if np.any(t.imag):
                if np.any(t.real):
                    raise ArithmeticError("not real up to phase")
                t = t.imag
            ans.append(t.real/np.sqrt(8.))
    if len(ans)!=10 or not np.allclose(sum(x.T@x for x in ans),np.eye(4)*1.25):
        raise ArithmeticError("spinor representation")
    return ans


class Check:
    def __init__(self,n):
        basis = states(n)
        self.n,self.basis = n,basis
        signs,self.ph = phases(basis,n)
        self.l = incidence(basis,signs,
                    [(4*i+a,4*i+4+a,sqrt((i+1)*(n-1-i)))
                     for a in range(4) for i in range(n-1)],False)
        self.casimir = []
        for t in _sp4():
            if not np.any(t-np.diag(np.diag(t))):
                if not np.allclose(sum(((basis>>(4*i+a))&1)*t[a,a]
                                       for i in range(n) for a in range(4)),0.,atol=1.e-13):
                    raise ArithmeticError("nonzero Cartan")
                continue
            rules = [(i*4+a,i*4+b,t[b,a]) for a,b in zip(*np.nonzero(t.T)) for i in range(n)]
            self.casimir.append((1.,incidence(basis,signs,rules,False)))
        self.modes = []
        for t in range(2*n-1):
            pieces = {}
            for a,b in combinations(range(4),2):
                pieces[a,b] = [(4*i+a,4*(t-i)+b,
                                  sqrt(comb(n-1,i)*comb(n-1,t-i))/sqrt(comb(2*n-2,t)))
                                 for i in range(n) if 0<=t-i<n]
            each = [(2.,incidence(basis,signs,rules,True)) for rules in pieces.values()]
            each.append((-1.,incidence(basis,signs,pieces[0,3]+pieces[1,2],True)))
            self.modes.append(each)
        # Combine rows with the same coefficient; each row remains a distinct
        # intermediate pair mode. Keep the individual modes for local probes.
        self.hamiltonian = [(weight,vstack([m for part in self.modes for w,m in part if w==weight],
                                           format="csr")) for weight in (2.,-1.)]

    def h(self,x):
        return _multiply(self.hamiltonian,x)

    def dipole(self,x):
        """Odd particle-hole part of the contact energy dipole, on M=0."""
        def raw(v):
            return sum((t-self.n+1)/(self.n-1)*_multiply(modes,v)
                       for t,modes in enumerate(self.modes) if t!=self.n-1)
        return .5*(raw(x)-raw(x[self.ph])[self.ph])

    def actions(self,x):
        yield _multiply([(1.,self.l)],x)
        yield _multiply(self.casimir,x)
        yield x[self.ph]

    def probe(self,vac,label):
        n = self.n
        if label=="J":
            op = sum((i-(n-1)/2)*(1 if f<2 else -1)*((self.basis>>(4*i+f))&1)
                     for f in range(4) for i in range(n))
            return op*vac
        if label not in ("S","T","Tpair","Tdensity"):
            raise ValueError("generator")
        weights = [1 if label=="S" else 3*(t-n+1)**2/(n*(n-1))-1 for t in range(2*n-1)]
        def act(v):
            if label=="T":
                return sum(w*_multiply(m,v) for w,m in zip(weights,self.modes))
            if label=="Tdensity":
                return sum(w*_multiply(m[:-1],v) for w,m in zip(weights,self.modes))
            return sum(w*(m[-1][1].T@(m[-1][1]@v)) for w,m in zip(weights,self.modes))
        if label=="S":
            return act(vac)
        return (act(vac)+act(vac[self.ph])[self.ph])*.5

    def low(self,seed):
        d = len(self.basis)
        if d<=1024:
            ham = self.h(np.eye(d))
            if np.max(abs(ham-ham.T))>1.e-11:
                raise ArithmeticError("dense symmetry")
            return np.linalg.eigh(ham)
        op = LinearOperator((d,d),matvec=self.h,dtype=np.float64)
        start = np.random.Generator(np.random.PCG64(seed)).normal(size=d)
        return eigsh(op,k=48,which="SA",tol=1.e-12,ncv=108,v0=start,maxiter=3000)

    def resolve(self,seed):
        e,u = self.low(seed)
        perm = np.argsort(e)
        e,u = e[perm],u[:,perm]
        # Within each unresolved energy cluster simultaneously diagonalize
        # a linear combination of commuting labels. Check each label again
        # using the full action; a cutoff cluster is never used for matching.
        small = np.empty((len(e),len(e)))
        for i in range(0,len(e),4):
            part = slice(i,i+4)
            l,c,p = self.actions(u[:,part])
            small[:,part] = u.T@(l+np.sqrt(2.)*c+np.sqrt(3.)*p)
            del l,c,p
        groups = np.split(np.arange(len(e)),np.flatnonzero(np.diff(e)>1.e-8)+1)
        cluster = np.zeros(len(e),dtype=np.int32)
        for number,group in enumerate(groups):
            cluster[group] = number
            _,r = np.linalg.eigh(small[np.ix_(group,group)])
            u[:,group] = u[:,group]@r
        h = self.h(u)
        energies = (u*h).sum(axis=0)
        errors = dict(H=np.linalg.norm(h-u*energies,axis=0))
        del h
        labels = {}
        for name,value in zip(("L2","C2","PH"),self.actions(u)):
            labels[name] = np.sum(u*value,axis=0)
            errors[name] = np.linalg.norm(value-u*labels[name],axis=0)
        if np.linalg.norm(u.T@u-np.eye(len(e)))>1.e-7:
            raise ArithmeticError("control orthogonality")
        complete = len(e)==len(self.basis)
        used = len(e) if complete else groups[-1][0]
        modes = []
        for i,value in enumerate(energies):
            modes.append(dict(E=float(value),cluster=int(cluster[i]),cut=bool(i>=used),
                   labels={k:float(v[i]) for k,v in labels.items()},
                   errors={k:float(v[i]) for k,v in errors.items()}))
        return modes,u,e.tolist()



def resolve_neutral(n,seed):
    check = Check(n)
    modes,u,pre_rotation = check.resolve(seed)
    targets = {"S":(0,0,1),"J":(2,3,-1),"T":(6,0,1),"L1":(2,0,-1)}
    indices = {}
    for key,wanted in targets.items():
        indices[key] = [j for j,item in enumerate(modes) if not item["cut"] and
                        max(item["errors"].values())<1.e-7 and all(
                        abs(item["labels"][t]-v)<1.e-7
                        for t,v in zip(("L2","C2","PH"),wanted))]
    probes = {}
    if indices["S"]:
        vac = u[:,indices["S"][0]]
        for key in ("S","J","T","Tpair","Tdensity"):
            x = check.probe(vac,key)
            x -= vac*(vac@x)
            norm = np.linalg.norm(x)
            weights = ((u.T@x/norm)**2).tolist() if norm>1.e-12 else None
            probes[key] = dict(norm=float(norm),weights=weights)
        for j,name in enumerate(("vacuum_dipole","scalar_dipole")):
            if len(indices["S"])<=j:
                continue
            x = check.dipole(u[:,indices["S"][j]])
            norm = np.linalg.norm(x)
            weights = ((u.T@x/norm)**2).tolist() if norm>1.e-12 else None
            probes[name] = dict(norm=float(norm),weights=weights)
    return (dict(n=n,dim=len(check.basis),seed=seed,modes=modes,pre_rotation=pre_rotation,indices=indices,probes=probes),
            dict(basis=check.basis,modes=u))
