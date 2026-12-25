"""One native Spin(5) root, optionally in the exact complement of a saved state.

The excluded root is fixed across the sweep. Its mixed overlap is recomputed
in the changing outer frames. Every local optimization uses the projected
operator on the orthogonal complement, not a finite energy penalty on S.
"""
import numpy as np

from .davidson import _initial
from .environment import VAC, layout, partner
from .sweep import transport
from .truncate import select


def widths(frames):
    return {q:w.shape[1] for q,w in frames.items()}


def overlap(sites,other):
    """Contract a full-chain mixed overlap without using the local projector."""
    if len(sites)!=len(other):
        raise ValueError("length mismatch")
    data = {VAC:np.ones((1,1))}
    for a,b in zip(sites,other):
        nxt = {}
        for key,x in a.items():
            p,_,q,_ = key
            if key in b and p in data:
                m = x.T@data[p]@b[key]
                if q in nxt:
                    nxt[q] += m
                else:
                    nxt[q] = m
        data = nxt
    return data[(2*len(sites),0,0,0)]


def _leg(previous,active,fixed,rows,cols,basis):
    """Active-by-fixed overlap after coupling one free physical site."""
    out = np.zeros((rows if basis is None else basis.shape[1],cols))
    for path,sl in active.items():
        old = previous.get(path[0])
        if old is None or path not in fixed:
            continue
        target = fixed[path]
        if basis is None:
            out[sl,target] = old
        else:
            out[:,target] += basis[sl].T@old
    return out


class Exclusion:
    """Reference centers at all cuts and the current mixed outer contractions."""
    def __init__(self,n,vacuum,active,reverse):
        if vacuum[0] or set(vacuum[1])!=set(range(2,n)):
            raise ValueError("use an excluded vacuum at the end of a backward sweep")
        self.n = n
        _,self.right,x = vacuum
        self.left = {}
        self.center = {}
        self.blocks = {0:{VAC:np.ones((1,1))},n:{VAC:np.ones((1,1))}}
        # Move the *fixed* vacuum right once. Keep every nonzero direction,
        # checking both its discarded norm and the full transported norm.
        old = {VAC:1}
        for k in range(1,n):
            al,dl = layout(old,k-1,n,x)
            r = widths(self.right[k+1]) if k+1<n else {VAC:1}
            ar,dr = layout(r,k,n,{partner(q,n) for q in x})
            if (any(v.shape!=(1,dl[q],dr[partner(q,n)]) for q,v in x.items()) or
                    abs(sum(float(np.vdot(v,v)) for v in x.values())-1)>1e-10):
                raise ArithmeticError("fixed root lost its normalization")
            self.center[k] = x,al,ar
            if k==n-1:
                break
            w,stats = select(x,sum(dl.values()),tol=1e-14,_roots=1)
            if stats["loss"][0]>1e-20:
                raise ArithmeticError("truncated fixed vacuum")
            self.left[k] = w
            old = widths(w)
            arrival,_ = layout(old,k,n,{partner(q,n) for q in self.right[k+1]})
            x = transport(n,x,w,ar,arrival,self.right[k+1],False)
        old = {VAC:1}
        for k in (range(1,n-1) if reverse else range(n-1,1,-1)):
            paths,_ = layout(old,k-1 if reverse else k,n,active[k])
            self.advance(k,not reverse,active[k],paths)
            old = widths(active[k])

    def advance(self,k,reverse,frames,paths):
        parent = self.blocks[k+1 if reverse else k-1]
        ref = self.right[k] if reverse else self.left[k]
        # Left frames are produced at cut k. Right frames predate it.
        if reverse:
            prior = widths(self.right[k+1]) if k+1<self.n else {VAC:1}
            fixed = layout(prior,k,self.n,ref)[0]
        else:
            fixed = self.center[k][1]
        new = {}
        for q,w in frames.items():
            if q not in ref:
                continue
            matrix = np.zeros((w.shape[1],ref[q].shape[1]))
            for path,sl in paths[q].items():
                if path in fixed[q] and path[0] in parent:
                    matrix += w[sl].T @ parent[path[0]] @ ref[q][fixed[q][path]]
            new[q] = matrix
        self.blocks[k] = new

    def vector(self,k,al,ar,dl,dr,u,v,plan):
        center,la,ra = self.center[k]
        y = {}
        for q,(a,b) in plan.sizes.items():
            if q not in center:
                y[q] = np.zeros((a,b))
                continue
            r = partner(q,self.n)
            c = center[q][0]
            l = _leg(self.blocks[k-1],al[q],la[q],dl[q],c.shape[0],None if u is None else u[q])
            z = _leg(self.blocks[k+1],ar[r],ra[r],dr[r],c.shape[1],None if v is None else v[q])
            y[q] = l@c@z.T
        return plan.pack(y)


def single_solve(apply,diag,guess,excluded,*,tol,space,excluded_action=None,return_action=False):
    """One lowest iterative Olsen root, with a direct projected residual."""
    from block2 import IterativeMatrixFunctions
    d = np.asarray(diag,dtype=float)
    n = len(d)
    if d.ndim!=1 or n<1 or space<5 or not np.isfinite(d).all() or not 0<tol<np.inf:
        raise ValueError("invalid diagonal or local solver settings")
    calls = 0

    def action(x):
        nonlocal calls
        y = np.asarray(apply(x))
        calls += 1
        if y.shape!=(n,) or not np.isfinite(y).all() or np.iscomplexobj(y):
            raise ArithmeticError("invalid single-root action")
        return y

    norm = 0. if excluded is None else float(np.linalg.norm(excluded))
    if not np.isfinite(norm) or norm>1+1e-8:
        raise ValueError("invalid fixed-state projection")
    u = excluded/norm if norm>1e-12 else None
    if u is not None:
        if n<2:
            raise ValueError("empty local orthogonal complement")
        au = action(u) if excluded_action is None else excluded_action/norm
        e0 = float(u@au)
        # P A P + eta uu^T (P=I-uu^T). Choose eta strictly above the
        # mean eigenvalue of the complementary subspace.
        eta = max(float(abs(d).max()),float((d.sum()-e0)/(n-1)))+max(1.,abs(e0))
        d = d-2*u*au+(e0+eta)*u*u

    def mv(x):
        x = np.asarray(x).reshape(n)
        y = action(x)
        if u is not None:
            dot = float(u@x)
            y = y-dot*au+((e0+eta)*dot-au@x)*u
        return np.ascontiguousarray(y,dtype=float)

    rows = _initial(d,guess,roots=1)
    if u is not None:
        rows[0] -= u*(u@rows[0])
        if np.linalg.norm(rows[0])<1e-14:
            raise ArithmeticError("no orthogonal initial component")
        rows[0] /= np.linalg.norm(rows[0])
    steps = 0
    if n>1:
        val,steps = IterativeMatrixFunctions.davidson(
            mv,np.ascontiguousarray(d),rows,conv_thrd=(0.65*tol)**2,rel_conv_thrd=0.,
            deflation_min_size=min(4,n-1),deflation_max_size=min(space,n),
            soft_max_iter=4000,max_iter=4100)
        if steps>=4000 or len(val)!=1:
            raise ArithmeticError("unconverged single-root Davidson")
    x = np.asarray(rows[0])
    gram = abs(float(x@x)-1)
    removed = 0. if u is None else float(u@x)
    if gram>1e-10 or abs(removed)>1e-9:
        raise ArithmeticError("bad single-root norm or excluded component")
    if u is not None:
        x = x-removed*u
        x /= np.linalg.norm(x)
    y = action(x)
    energy = float(x@y)
    residual = y-energy*x
    lagrange = float(u@residual) if u is not None else 0.
    if u is not None:
        residual -= lagrange*u
    error = float(np.linalg.norm(residual))
    if not error<=tol:
        raise ArithmeticError(f"invalid local projected residual {error}")
    result = (np.array([energy]),x[None,:],dict(method="single-block2-olsen",iterations=int(steps),
              napply=calls,residual=[error],gram=gram,excluded_norm=norm,removed=abs(removed),
              lagrange=lagrange))
    return (*result,y) if return_action else result


def two_singles(apply,diag,guess,*,tol,space):
    """Sequential one-root Davidson calls in one shared two-site basis.

    The full H action on the first root is already known from certification.
    Reuse it to form the projector on the second solve. Require the two
    original (unprojected) residuals, not just the two projected ones.
    """
    _,a,pa,ha = single_solve(apply,diag,None if guess is None else guess[:1],None,
                            tol=tol,space=space,return_action=True)
    _,b,pb,hb = single_solve(apply,diag,None if guess is None else guess[1:],a[0],
                            tol=tol,space=space,excluded_action=ha,return_action=True)
    x = np.concatenate((a,b))
    hx = np.stack((ha,hb))
    gram = float(np.max(abs(x@x.T-np.eye(2))))
    e = np.einsum("ij,ij->i",x,hx)
    errors = np.linalg.norm(hx-e[:,None]*x,axis=1)
    if gram>1e-10 or not np.all(errors<=tol) or not e[0]<e[1]:
        raise ArithmeticError(f"local pair check failed: {gram}, {e}, {errors}")
    return e,x,dict(method="two-single-block2-olsen",iterations=pa["iterations"]+pb["iterations"],
                    napply=pa["napply"]+pb["napply"],components=[pa,pb],
                    gram=gram,residual=errors.tolist(),lagrange=pb["lagrange"],removed=pb["removed"])
