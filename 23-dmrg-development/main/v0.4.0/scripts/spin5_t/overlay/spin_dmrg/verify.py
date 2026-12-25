"""Full physical checks via v0.3.0 AB path QR, without writing a block2 MPS."""
from collections import defaultdict
from functools import lru_cache
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import qr

from fsdmrg import ab, model, verify_reduced as audit
from .fusion import _layout, fuse


@lru_cache(None)
def _branches(lam, n, out, channel):
    """Contract a CG column at each output Spin(4) highest weight."""
    cg = fuse(lam, n)[out][channel]
    positions = [b for b in range(16) if bin(b).count('1') == n]
    result = []
    for j, (a, b, u, v) in enumerate(_layout(out)):
        if u or v:
            continue
        factors = defaultdict(float)
        for i, p in zip(*np.nonzero(cg[:, :, j])):
            x, y, r, s = _layout(lam)[i]
            bits = positions[p]
            na, nb = bin(bits & 5).count('1'), bin(bits & 10).count('1')
            da = (bits & 1) - ((bits >> 2) & 1)
            db = ((bits >> 1) & 1) - ((bits >> 3) & 1)
            # model Fock order (1,2,3,4) to AB order (1,3,2,4).
            sign = -1 if (bits & 6) == 6 else 1
            factors[x, y, na, nb] += (sign * cg[i, p, j] *
                ab.cg2(x, x-2*r, abs(da), da, a, a) * ab.cg2(y, y-2*s, abs(db), db, b, b))
        if not abs(sum(c*c for c in factors.values()) - 1) < 1e-10:
            raise ValueError('inconsistent AB phase or incomplete Spin(4) branches')
        result.extend((x,y,na,nb,a,b,c) for (x,y,na,nb), c in factors.items() if c)
    return result


def _layout_ab(dims):
    cuts, spans = defaultdict(int), {}
    for q in sorted(dims):
        for x,y,u,v in _layout(q[1:3]):
            if u or v:
                continue
            label = (q[0],x,y,q[3])
            start = cuts[label]
            cuts[label] += dims[q]
            spans[q,label] = slice(start,cuts[label])
    return cuts, spans


def _slices(keys, dims):
    size, slices = 0, {}
    for label, n in sorted(keys):
        slices[label,n] = slice(size,size+dims[label])
        size += dims[label]
    return slices, size


def paths(sites,*,target=None):
    """Return left-coupled AB paths. Optionally select a J or T highest weight."""
    N = len(sites)
    if N not in (4,5,6,7,8,10):
        raise ValueError('only released pair sizes')
    result = []
    dims = {(0,0,0,0):1}
    left, ls = _layout_ab(dims)
    for i, site in enumerate(sites):
        z = 2*i+1-N
        parts, nxt = defaultdict(list), {}
        for (p,n,q,t), mat in site.items():
            if (q[0] != p[0]+n or q[3] != p[3]+n*z or np.iscomplexobj(mat)
                    or mat.ndim != 2 or dims[p] != mat.shape[0]
                    or nxt.setdefault(q, mat.shape[1]) != mat.shape[1]):
                raise ValueError('invalid left-coupled site')
            for x,y,na,nb,a,b,c in _branches(p[1:3],n,q[1:3],t):
                l,r = (p[0],x,y,p[3]), (q[0],a,b,q[3])
                if target is not None and i==N-1 and r!=target:
                    continue
                mid = (p[0]+na,a,y,p[3]+na*z)
                parts[mid].append(((l,na),(r,nb),p,q,mat,c))
        right, rs = _layout_ab(nxt)
        first, second = defaultdict(list), defaultdict(list)
        # Never truncate the A/B junction. All copies with the same AB label
        # must be combined before splitting, including both n=2 channels.
        for m, entries in parts.items():
            rows, h = _slices({e[0] for e in entries}, left)
            cols, w = _slices({e[1] for e in entries}, right)
            block = np.zeros((h,w), order='F')
            for l,r,p,q,mat,c in entries:
                block[rows[l],cols[r]][ls[p,l[0]],rs[q,r[0]]] += mat*c
            U,V = qr(block,mode='economic',overwrite_a=True)
            for (l,na), row in rows.items():
                first[na,na%2,0,na*z].append((l,m,U[row]))
            for (r,nb), col in cols.items():
                second[nb,0,nb%2,nb*z].append((m,r,V[:,col]))
        result.extend((first,second))
        dims, left, ls = nxt, right, rs
    if target is not None:
        if (target not in ((2*N,2,0,2),(2*N,0,0,4),(2*N,0,0,-4)) or dims!={target:1}
                or not result[-1] or any(r!=target for v in result[-1].values() for _,r,_ in v)):
            raise ValueError("expected one half-filled J or T highest weight")
        return [result]
    if dims != {(2*N,0,0,0):2}:
        raise ValueError('expected two half-filled Lz=0 Spin(5) singlets')
    return [result[:-1] + [{x:[(l,r,A[:,k:k+1]) for l,r,A in group]
                           for x,group in result[-1].items()}] for k in range(2)]


def verify(sites, g, threads=16, *, streamed=False):
    """Evaluate means and residuals as in verify_reduced.verify. No Ritz rotation."""
    N = len(sites)
    if streamed:
        from .stream_verify import columns
    else:
        columns = audit._columns
    states = paths(sites)
    target = (2*N,0,0,0)
    X,Y = audit._columns(states, target, None, parity=True, skip_wide=True)
    gram = X.T @ X
    error = float(np.max(abs(gram-np.eye(2))))
    if not error < 1e-7 or not np.allclose(Y.T@Y,gram,atol=1e-10,rtol=0):
        raise ValueError(f'root normalization or parity failed {gram!r}')
    rows = [dict(norm=float(np.sqrt(gram[i,i])), gram_error=error) for i in range(2)]

    def measure(i,key,x,y):
        n = rows[i]['norm']
        if not abs(np.linalg.norm(x)-n)<1e-10:
            raise ValueError('inconsistent norm across physical operators')
        x,y = x/n, y/n
        mu = float(x@y)
        rows[i]['energy' if key=='H' else key] = mu
        rows[i][key+'_residual'] = float(np.linalg.norm(y-mu*x))
        if not np.isfinite(mu+rows[i][key+'_residual']):
            raise ValueError('non-finite physical check')

    for i in range(2):
        measure(i,'parity',X[:,i],Y[:,i])
    with TemporaryDirectory(prefix='spin-verify-') as scratch:
        d = ab.make_driver(N,0,0,0,scratch=scratch,n_threads=threads)
        builders = {'H':lambda: model.hamiltonian(N,g), 'L2':lambda: model.l_squared(N),
                    'C2':lambda: model.casimir_sp4(N)}
        for name,build in builders.items():
            op = audit._raw_mpo(d,name,build)
            # One root per pass limits peak QR workspace for the physical H.
            for i,state in enumerate(states):
                x,y = columns([state],target,op,skip_wide=True)
                measure(i,name,x[:,0],y[:,0])
            del op
    return rows
