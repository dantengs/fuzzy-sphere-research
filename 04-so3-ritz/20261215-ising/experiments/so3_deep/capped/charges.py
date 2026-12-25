"""Minimal charge, pair and generator checks from so3_deep/validation/independent.py."""
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix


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
