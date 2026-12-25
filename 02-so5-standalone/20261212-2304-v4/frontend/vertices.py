"""Two-operator SO(5) probes, independent of the sampler and spectral data.

Orbitals are ordered up then down. An exterior-space entry (ij,kl) denotes
c_i^+ c_j^+ c_l c_k for i<j, k<l. No factors of 1/2 enter in this basis.
"""
from copy import deepcopy
from functools import lru_cache
from math import sqrt

import numpy as np
from scipy import sparse

from .operators import _harmonic, _pair_tables


def _lift(a):
    """dGamma(a) on the antisymmetric two-particle sector."""
    dim = len(a)
    i, j = np.triu_indices(dim, 1)
    # Change either occupied orbital, then canonicalize the resulting pair.
    rank = np.zeros((dim, dim), dtype=int)
    rank[i,j] = np.arange(len(i))
    x,y = np.nonzero(a)
    other = np.arange(dim)
    p,q = np.broadcast_arrays(x[:,None], other)
    r = np.broadcast_to(y[:,None], p.shape)
    rows = rank[np.minimum(p,q),np.maximum(p,q)]
    cols = rank[np.minimum(r,q),np.maximum(r,q)]
    values = a[x,y,None]*np.sign(q-p)*np.sign(q-r)
    keep = values!=0
    return sparse.csr_matrix((values[keep],(rows[keep],cols[keep])),shape=(len(i),)*2)


def _interaction(n, g):
    """Pair factors H = U V^T. At each total m, the 03 and 12 pairs mix."""
    w = _pair_tables(n,(0,))[1]
    d = 2*n
    i,j = np.triu_indices(2*d,1)
    f = lambda k: 2*(k//d)+k%2
    a,b = (i%d)//2,(j%d)//2
    x,y = f(i),f(j)
    select = x!=y
    lo,hi = np.minimum(x,y),np.maximum(x,y)
    kind = (lo*(7-lo)//2+hi-lo-1)[select]
    cols = 6*(a+b)[select]+kind
    u = sparse.csr_matrix(((w[a+b,a]*np.sign(y-x))[select],
                           (np.flatnonzero(select),cols)),shape=(len(i),6*(2*n-1)))
    mix = 2*np.eye(6)
    mix[2:4,2:4] -= g
    return u, u @ sparse.kron(sparse.eye(2*n-1),mix,format="csr")


def _coupling(ell, m):
    # C(1,q;1+ell,m-q | ell,m) in Condon-Shortley convention.
    for q in (-1,0,1):
        if ell==0:
            c = (-1)**(1-q)/sqrt(3)
        elif q==0:
            c = -sqrt((4-m*m)/10)
        else:
            c = sqrt((2-q*m)*(3-q*m)/20)
        yield q, m-q, c


@lru_cache(maxsize=2)
def _operators(n, g):
    if type(n) is not int or n<3 or not 0<=g<=4:
        raise ValueError("the four probes require N >= 3 and 0 <= g <= 4")
    d = 2*n
    full_u,full_v = _interaction(n,g)
    # H = 2 U U^T - g P P^T, P = U_03 + U_12 at each total m.
    # U U^T sums all six flavor pairs with the same orbital projector,
    # so it commutes with the global flavor generator Q_00. Form
    # [H,Q_00] = -g [P P^T,Q_00] directly to avoid cancellation at small g.
    pair = full_u[:,2::6] + full_u[:,3::6]
    coupled = -g*pair
    coupled.eliminate_zeros()

    @lru_cache(None)
    def spin(l,m,current=False):
        x = np.zeros((2*d,2*d))
        x[:d,d:] = np.kron(_harmonic(n,l,m).real,np.eye(2) if current else np.diag([1.,-1.]))
        return x, _lift(x)

    ops, factors = {}, {}
    for name,ell,u,v in (("phi_perp",0,pair,coupled),("dJ",2,full_u,full_v)):
        ops[name],factors[name] = [],[]
        for m in range(-ell,ell+1):
            x,a = spin(ell,m,name=="dJ")
            # [H,dGamma(x)] has only a two-body vertex. Keep its low-rank
            # factors to avoid expanding a dense four-line exchange sum.
            left = sparse.hstack([u,-a@u],format="csr")
            right = sparse.hstack([a.T@v,v],format="csr")
            active = (left.getnnz(axis=0)>0) & (right.getnnz(axis=0)>0)
            left,right = left[:,active],right[:,active]
            k = left @ right.T
            ops[name].append(((x,sparse.csr_matrix(k.shape)),(np.zeros_like(x),k)))
            factors[name].append((left,right))

    for name,ell in (("tensor_T",0),("dT",1)):
        ops[name] = []
        for m in range(-ell,ell+1):
            # Products of spin raises have no one-body contraction.
            old = spin(0,0)[1] @ spin(ell,m)[1]
            new = sum(c*(spin(1,q)[1] @ spin(1+ell,r)[1])
                      for q,r,c in _coupling(ell,m))
            ops[name].append(tuple((np.zeros((2*d,2*d)),z) for z in (old,new)))
    return ops,factors


def basis(n,g):
    """Independent operator tables, with M increasing and original probe first."""
    return deepcopy(_operators(n,g)[0])


def _spectator(two, i, j, dim):
    """Map a same-end density D to the surviving one-body vertex."""
    z = two.tocoo()
    a,b,c,d = i[z.row], j[z.row], i[z.col], j[z.col]
    # D[d,b] a+ c - D[c,b] a+ d - D[d,a] b+ c + D[c,a] b+ d.
    rows = np.r_[a*dim+c,a*dim+d,b*dim+c,b*dim+d]
    cols = np.r_[d*dim+b,c*dim+b,d*dim+a,c*dim+a]
    return sparse.csr_matrix((np.r_[z.data,-z.data,-z.data,z.data],(rows,cols)),
                             shape=(dim**2,dim**2))


def _exterior(f, i, j, d):
    """Split contact factors by spin. Each column has a definite particle count."""
    result = {}
    for a,b in ((0,0),(0,1),(1,1)):
        mask = (i//d==a) & (j//d==b)
        part = f[mask]
        cols = np.flatnonzero(part.getnnz(axis=0))
        if not len(cols):
            continue
        z = part[:,cols].tocoo()
        r,c = i[mask][z.row]%d,j[mask][z.row]%d
        x = np.zeros((len(cols),d,d))
        x[z.col,r,c] = z.data
        if a==b:
            x[z.col,c,r] = -z.data
        project = sparse.csr_matrix((z.data,(z.col,r*d+c)),shape=(len(cols),d*d))
        result[a,b] = (cols,project,x)
    return result


def _transport(forms, lines):
    cols,project,x = forms
    # (wedge^2 G)_{ij,kl} = G_ik G_jl - G_il G_jk. No conjugation on G.
    y = lines[0] @ x @ lines[1].T
    return project @ y.reshape(len(cols),-1).T


@lru_cache(maxsize=2)
def _compiled(n,g):
    ops,factors = _operators(n,g)
    d,dim = 2*n,4*n
    i,j = np.triu_indices(dim,1)
    singles, doubles = {}, {}
    for name,parts in ops.items():
        if name in factors:
            singles[name] = [(a[:d,d:],_spectator(k,i,j,dim),
                              _exterior(u,i,j,d),_exterior(v,i,j,d))
                             for ((a,_),(_,k)),(u,v) in zip(parts,factors[name])]
        else:
            doubles[name] = [[z[j<d][:,i>=d].tocsr() for _,z in part] for part in parts]
    return singles,doubles


def _minors(x):
    i,j = np.triu_indices(len(x),1)
    return x[np.ix_(i,i)]*x[np.ix_(j,j)]-x[np.ix_(i,j)]*x[np.ix_(j,i)]


def _block(up,down):
    x = np.zeros((2*len(up),)*2,complex)
    x[:len(up),:len(up)] = up
    x[len(up):,len(up):] = down
    return x


def measure(n,g,packed):
    """Return [pair,M,late,early] without averaging, reweighting or symmetrizing."""
    packed = np.asarray(packed)
    d = 2*n
    if (packed.ndim!=4 or packed.shape[1:]!=(4,d,d) or not len(packed)
            or not np.isfinite(packed).all()):
        raise ValueError("invalid [pair,4,2N,2N] Green blocks")
    singles,doubles = _compiled(n,g)
    out = {name:np.empty((len(packed),len(parts),2,2),complex)
           for name,parts in {**singles,**doubles}.items()}
    signs = np.tile([1.,-1.],n)
    metric = signs[:,None]*signs
    for p,(b,a,gu,hu) in enumerate(packed):
        db = _block(b,np.eye(d)-metric*b.conj().T)
        da = _block(a,np.eye(d)-metric*a.conj().T)
        hd = metric*gu.conj().T
        gd = metric*hu.conj().T
        for name,parts in singles.items():
            for m,(o,s,u,v) in enumerate(parts):
                # At the late end contract K^dagger with D_b, equivalently
                # contract K with D_b^dagger and take the adjoint afterwards.
                early = (s @ da.ravel()).reshape(2*d,2*d)[:d,d:]
                late = (s @ db.conj().T.ravel()).reshape(2*d,2*d)[:d,d:]
                lines = gu @ np.stack([o,early]) @ hd
                c = np.stack([o,late]).reshape(2,-1).conj() @ lines.reshape(2,-1).T
                # Only ud -> uu and dd -> ud survive for a spin raise.
                for src,dest,particles,holes in (((0,1),(0,0),(gu,gu),(hu,hd)),
                                                  ((1,1),(0,1),(gu,gd),(hd,hd))):
                    if src in v:
                        if not np.array_equal(u[dest][0],v[src][0]):
                            raise ArithmeticError("inconsistent spin sectors")
                        c[1,1] += np.einsum("ij,ji",_transport(u[dest],particles),
                                            _transport(v[src],holes))
                out[name][p,m] = c

        # Two spin raises cannot contract at one endpoint. Exchange both
        # like-spin lines using minors and the two sparse coupled vertices.
        gg,hh = _minors(gu),_minors(hd)
        for name,parts in doubles.items():
            for m,ops in enumerate(parts):
                x = np.stack([z.T @ gg for z in ops])
                y = np.stack([z @ hh for z in ops])
                out[name][p,m] = np.einsum("aij,bji->ab",x,y)
    if any(not np.isfinite(c).all() for c in out.values()):
        raise ArithmeticError("nonfinite variational contraction")
    return out
