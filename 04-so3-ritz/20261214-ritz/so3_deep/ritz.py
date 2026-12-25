"""Exact rank and high precision variational reduction of block moments."""
from decimal import Context, Decimal as D, localcontext
from fractions import Fraction as F
from math import comb


def _dec(q):
    return D(q.numerator)/D(q.denominator)


def _bilinear(x,a,y):
    return sum(x[i]*sum(v*w for v,w in zip(row,y) if w)
               for i,row in enumerate(a) if x[i])


def _minus(x,t,y):
    return [v-t*w for v,w in zip(x,y)]


def _orthogonal(g,h,seeds):
    directions, norms, original = [], [], []
    for seed in seeds:
        v = seed
        for u,r in zip(directions,norms):
            v = _minus(v, _bilinear(v,g,u)/r, u)
        r = _bilinear(v,g,v)
        if r<0:
            raise ArithmeticError("negative Gram pivot")
        if not r:
            if any(sum(w*x for w,x in zip(v,row)) for row in g+h):
                raise ArithmeticError("null space mismatch")
            continue
        directions.append(v)
        original.append(seed)
        norms.append(r)
    return original,directions,norms


def _jacobi(raw):
    """Symmetric cyclic rotations, including orthogonality and residual checks."""
    size = len(raw)
    if not size or raw!=[list(v) for v in zip(*raw)]:
        raise ValueError("expected a symmetric nonempty matrix")
    a = [x.copy() for x in raw]
    vec = [[D(i==j) for i in range(size)] for j in range(size)]
    eps = D("1e-67")
    for _ in range(120):
        moved = False
        for p in range(size):
            for q in range(p+1,size):
                v = a[p][q]
                if abs(v)<=eps:
                    continue
                moved = True
                t = (a[q][q]-a[p][p])/(2*v)
                tan = (1 if t>=0 else -1)/(abs(t)+(1+t*t).sqrt())
                c = 1/(1+tan*tan).sqrt()
                s = tan*c
                a[p][p] -= tan*v
                a[q][q] += tan*v
                a[p][q] = a[q][p] = D(0)
                for k in range(size):
                    if k!=p and k!=q:
                        x,y = a[k][p],a[k][q]
                        a[k][p] = a[p][k] = c*x-s*y
                        a[k][q] = a[q][k] = s*x+c*y
                    x,y = vec[p][k],vec[q][k]
                    vec[p][k],vec[q][k] = c*x-s*y,s*x+c*y
        if not moved:
            break
    else:
        raise ArithmeticError("Jacobi iteration")
    for j,v in enumerate(vec):
        for i,row in enumerate(raw):
            if abs(sum(w*x for w,x in zip(row,v))-a[j][j]*v[i])>D("1e-54"):
                raise ArithmeticError("subspace residual")
            if abs(sum(w*x for w,x in zip(vec[i],v))-int(i==j))>D("1e-54"):
                raise ArithmeticError("orthogonality")
    return sorted((a[i][i],vec[i]) for i in range(size))


def _unit_matrix(a,vs,norms):
    return [[_dec(_bilinear(x,a,y))/_dec(nx*ny).sqrt()
             for x,nx in zip(vs,norms)] for y,ny in zip(vs,norms)]


def _problem(g,h,seeds,probes):
    raw,basis,norms = _orthogonal(g,h,seeds)
    metric = _unit_matrix(g,raw,[_bilinear(x,g,x) for x in raw])
    eig = _jacobi(metric)
    ratio = eig[0][0]/eig[-1][0]
    if ratio<=D("1e-9"):
        raise ArithmeticError("ill-conditioned independent seeds")
    ans = _jacobi(_unit_matrix(h,basis,norms))
    if ans[0][0]<-D("1e-45"):
        raise ArithmeticError("negative energy")
    overlaps = {}
    for label,p in probes.items():
        p2 = _bilinear(p,g,p)
        if p2:
            z = [_dec(_bilinear(p,g,x))/_dec(p2*r).sqrt() for x,r in zip(basis,norms)]
            weights = [sum(v*w for v,w in zip(z,q))**2 for _,q in ans]
            if sum(weights)>1+D("1e-45"):
                raise ArithmeticError("spectral weight")
            overlaps[label] = [str(v) for v in weights]
    # Persist coordinates of every Ritz state in the redundant input basis.
    # The independent audit checks the original pencil on this subspace.
    normalized = [[_dec(t)/_dec(z).sqrt() for t in u] for u,z in zip(basis,norms)]
    coeff = [[str(sum(x*v for x,v in zip(column,vec))) for column in zip(*normalized)]
             for _,vec in ans]
    return dict(rank=len(raw),metric_ratio=str(ratio),coefficients=coeff,
                roots=[str(e) for e,_ in ans],weights=overlaps)


def _vectors(n):
    k = (n+1)//2
    d = k+2
    unit = [[F(i==j) for j in range(2*d)] for i in range(2*d)]
    a = unit[0]
    x = unit[1:1+k]
    t = unit[d-1]

    def image(v):
        return [F(0)]*d+v[:d]

    total = n*(n+1)//2
    u = 2*n-1
    contact = _minus(x[0],F(2*u,n+1),a)
    extra = []
    for j in range(1,k-1):
        dr = u-4*j
        b = _minus(x[j],F(2*dr,n+1),a)
        # Trace is removed first. The second subtraction removes the
        # projection onto the centered contact, not a measured eigenvector.
        extra.append(_minus(b,-F(dr,total-u),contact))
    shared = [a]+extra
    full = [a]+x
    return dict(
        one=[a], pair=[a,image(a)],
        shared1=shared, shared2=shared+[image(v) for v in shared],
        all1=full, all2=full+[image(v) for v in full],
        stress1=[t], stress2=[t,image(t)]),dict(vac=a,contact=contact)


def _validate(n,g,h):
    u = 2*n-1
    k = (n+1)//2
    d = k+2
    v = F(6,(n+2)*(n+3))
    if (len(g)!=2*d or len(h)!=2*d or g[0][0]!=v or
            any(len(row)!=2*d for row in g+h) or
            any(m!=list(map(list,zip(*m))) for m in (g,h))):
        raise ArithmeticError("matrix shape or seed norm")
    total = n*(n+1)//2
    for i in range(k):
        di = u-4*i
        if g[0][1+i]!=F(2*di,n+1)*v:
            raise ArithmeticError("pair mean")
        for j in range(k):
            dj = u-4*j
            oracle = F(6,n*(n+1))*(di*int(i==j)-F(di*dj,total))
            if g[i+1][j+1] != oracle + v*F(4*di*dj,(n+1)**2):
                raise ArithmeticError("pair covariance")
    for m in (g,h):
        for row in m:
            if (sum(row[1:k+1])!=n*row[0] or sum(row[d+1:d+k+1])!=n*row[d]
                    or row[1]!=-row[d]):
                raise ArithmeticError("pair closure")
    for i in range(2*d):
        for j in range(2*d):
            if (i%d==d-1)!=(j%d==d-1) and (g[i][j] or h[i][j]):
                raise ArithmeticError("orbital cross term")
            if j<d and h[i][j]!=u*g[i][j]+g[i][d+j]:
                raise ArithmeticError("D insertion")
    q = [F(3*(t-n+1)**2,n*(n-1))-1 for t in range(u)]
    w = [comb(n-1,i) for i in range(n)]
    trace = [sum(q[i+j]*w[i]*w[j]/comb(2*n-2,i+j)
                 for j in range(n)) for i in range(n)]
    predicted = F(6,n*(n+1))*(sum(t*t for t in q)
                - F(4,n+2)*sum(y*y for y in trace))
    if predicted<=0 or g[d-1][d-1]!=predicted:
        raise ArithmeticError("quadrupole norm")


def solve_matrices(data):
    """Compute all predeclared subspaces without assigning CFT dimensions."""
    n,g,h = data["n"],data["G"],data["H"]
    _validate(n,g,h)
    groups,probes = _vectors(n)
    with localcontext(Context(prec=88)):
        ans = {key:_problem(g,h,vs,{} if key.startswith("stress") else probes)
               for key,vs in groups.items()}
    k = (n+1)//2
    ranks = dict(one=1,pair=min(2,k),shared1=max(1,k-1),
                 shared2=max(1,2*k-2),all1=k,all2=2 if n==3 else 2*k-1,
                 stress1=1,stress2=1 if n<4 else 2)
    if {key:item["rank"] for key,item in ans.items()}!=ranks:
        raise ArithmeticError("unexpected structural rank")
    return ans
