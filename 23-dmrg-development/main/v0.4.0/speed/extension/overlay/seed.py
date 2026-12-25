"""An optional exact L=0 direction from a filled pair of flavors.

Take local |0,2> in the 0..3 bit convention, where it has nonzero scalar
and vector components. Filling the same pair of flavors on every orbital
is killed by both angular ladders by Pauli exclusion. Its Spin(5) singlet
projection is still killed since the actions commute. Only cg maps for
one orbital are required. This is a basis direction, not a target root.
"""
import numpy as np
from .environment import VAC
from .fusion import dim, fuse


class Filled:
    def __init__(self, N):
        self.N = N
        self.components = {VAC:np.ones(1)}

    def labels(self, k):
        m = self.N-k
        return [(2*m,j,j,2*m*k) for j in range(min(k,m)+1)]

    def add(self, k, paths, sizes):
        """Retain the rotated determinant's direction in each copy space.

        The symmetric powers of 1+5 give only traceless symmetric tensors
        (j,j). For a fixed vector, traces give proportional vectors at a
        given j. Check the rank explicitly rather than discarding a tail.
        """
        first, nxt = {}, {}
        for q in self.labels(k):
            v = np.zeros((sizes[q],dim(q[1:3])))
            for (p,n,c),sl in paths[q].items():
                if p in self.components and n==2:
                    v[sl.start] = self.components[p] @ fuse(p[1:3],n)[q[1:3]][c][:,1,:]
            i = np.argmax(np.linalg.norm(v,axis=0))
            u = v[:,i]
            if np.linalg.norm(u)<1e-14:
                raise ArithmeticError(f"missing filled pair at {q}")
            first[q] = u = u/np.linalg.norm(u)
            nxt[q] = u@v
            if np.linalg.norm(v-u[:,None]*nxt[q])>1e-12:
                raise ArithmeticError(f"higher multiplicity for {q}")
        self.components = nxt
        return first


def insert(frame, direction):
    """Map the first orthonormal column to direction, including its sign."""
    u = frame[:,0] - direction
    norm = np.linalg.norm(u)
    if norm > 1e-13:
        u = u/norm
        frame = frame-2*np.outer(u,u@frame)
    return frame

def complete(basis,sizes,k,N,cap,reachable,rng):
    """Complete the Krylov span with accessible charge sectors, then extra copies."""
    from .environment import partner
    count = {q:f.shape[1] for q,f in basis.items()}
    room = cap-sum(count.values())
    limits = {q:min(s,2*reachable[k][partner(q,N)]) for q,s in sizes.items()}
    order = sorted(limits,key=lambda q:(abs(q[0]-2*(N-k)),-limits[q],q))
    while room:
        before = room
        for q in order:
            if count.get(q,0)<limits[q]:
                count[q] = count.get(q,0)+1
                room -= 1
                if not room:
                    break
        if room==before:
            break
    for q,r in count.items():
        prior = basis.get(q,np.empty((sizes[q],0)))
        if r==prior.shape[1]:
            continue
        w = np.linalg.qr(np.hstack((prior,rng.standard_normal((sizes[q],r-prior.shape[1])))))[0]
        if prior.shape[1] and w[:,0]@prior[:,0]<0:
            w[:,0] *= -1.
        basis[q] = w


def response(h,cap,reachable,seed=None,*,skip_last=False):
    """Build a right basis containing F and the physical residual (H-E)F.

    Each occupied input irrep has just one radial direction. Apply every
    partial Hamiltonian channel to it before truncating the output space.
    The identity propagates the state itself. Keep only linearly independent
    columns, and refuse an insufficient budget rather than hiding a loss.
    """
    from .environment import Block, layout, partner
    from .fastenv import grow

    N = h.N
    pair = Filled(N)
    rng = np.random.default_rng(seed) if seed is not None else None
    block = Block()
    frames,blocks = {},{}
    for k in range(N-1,1,-1):
        paths,sizes = layout(block.dims,k,N,{partner(q,N) for q in reachable[k]})
        first = {q:u[:,None] for q,u in pair.add(k,paths,sizes).items()}
        raw = grow(block,h,k,True,paths,sizes,inputs=first)
        columns = {}
        for (q,_),piece in raw.mat.items():
            columns.setdefault(q,[]).append(piece[:,:,0].T)
        basis = dict(first)
        for q,panels in columns.items():
            v = np.hstack(panels)
            if q in first:
                f = first[q]
                v -= f@(f.T@v)
            u,s,_ = np.linalg.svd(v,full_matrices=False)
            rank = np.count_nonzero(s>1e-12)
            if rank:
                u = u[:,:rank]
                basis[q] = np.linalg.qr(np.hstack((f,u)))[0] if q in first else u.copy()
                if q in first and (basis[q][:,0]@f[:,0])<0:
                    basis[q][:,0] *= -1.
        copies = sum(f.shape[1] for f in basis.values())
        if copies>cap:
            raise ValueError(f"need {copies} initial directions at {k}")
        if rng is not None:
            complete(basis,sizes,k,N,cap,reachable,rng)
        frames[k] = basis
        if not (skip_last and k==2):
            block = blocks[k] = grow(block,h,k,True,paths,sizes,frames=basis)
    return frames,blocks,pair
