"""Stage-0 algebra only: no Hamiltonian, eigenspectrum, or cluster jobs.

Python 3 + sympy + numpy. Run from any directory; outputs go beside this file.
Fermion order: (s,1..4),(s-1,1..4),...; creation strings ascending,
their Hermitian-conjugate annihilation strings descending.
"""
from itertools import combinations, product
from pathlib import Path
import csv
import json
import math
import numpy as np
import sympy as S

OUT = Path(__file__).resolve().parent


def hop(state, p, q):
    if not (state >> q) & 1:
        return None
    sign = (-1) ** ((state & ((1 << q) - 1)).bit_count())
    state ^= 1 << q
    if (state >> p) & 1:
        return None
    sign *= (-1) ** ((state & ((1 << p) - 1)).bit_count())
    return state | (1 << p), sign


def lift(matrix, states, norb):
    lookup = {state: i for i, state in enumerate(states)}
    result = S.zeros(len(states))
    for j, state in enumerate(states):
        for r in range(norb):
            for a, b in product(range(4), repeat=2):
                if matrix[a, b] == 0:
                    continue
                h = hop(state, 4 * r + a, 4 * r + b)
                if h is not None:
                    target, sign = h
                    assert target in lookup
                    result[lookup[target], j] += sign * matrix[a, b]
    return result


sx = S.Matrix([[0, 1], [1, 0]])
sy = S.Matrix([[0, -S.I], [S.I, 0]])
sz = S.diag(1, -1)
gammas = [S.kronecker_product(S.eye(2), sx),
          S.kronecker_product(S.eye(2), sz),
          S.kronecker_product(sx, sy), S.kronecker_product(sy, sy),
          S.kronecker_product(sz, sy)]
generators = {(a, b): (gammas[a] * gammas[b] - gammas[b] * gammas[a]) / (4 * S.I)
              for a, b in combinations(range(5), 2)}
pairlist = list(combinations(range(4), 2))
states = [sum(1 << f for f in p) + sum(1 << (4 + f) for f in q)
          for p, q in product(pairlist, repeat=2)]
L = {ab: lift(g, states, 2) for ab, g in generators.items()}
K = sum((g * g / 2 for g in L.values()), S.zeros(36))
I36 = S.eye(36)
assert K.eigenvals() == {S.Integer(0): 2, S.Integer(2): 10,
                        S.Integer(3): 10, S.Integer(5): 14}
P = K * (K - 2 * I36) * (K - 3 * I36) / 30
assert P * P == P and S.trace(P) == 14
H = sum((g * g / 2 for ab, g in L.items() if 1 not in ab), S.zeros(36))
# f(0)=15, f(3/2)=-6, f(4)=1: SO(4) scalar, vector, STT2.
x = S.symbols('x')
f = S.interpolate([(0, 15), (S.Rational(3, 2), -6), (4, 1)], x)
W = P * (S.Rational(21, 5) * H * H - S.Rational(203, 10) * H + 15 * I36)
assert f == S.Rational(21, 5) * x*x - S.Rational(203, 10) * x + 15
assert W == W.H and P * W == W
assert S.trace(W) == 0 and S.trace(W * W) == 378
assert sum((g*(g*W-W*g)-(g*W-W*g)*g for g in L.values()), S.zeros(36))/2 == 14*W
for ab, g in L.items():
    if 1 not in ab:
        assert g * W == W * g

# A deterministic exact normalized creator basis, grouped by SO(4) dimension.
columns, labels = [], []
for h, dim in [(S.Integer(4), 9), (S.Rational(3, 2), 4), (S.Integer(0), 1)]:
    others = [v for v in (S.Integer(4), S.Rational(3, 2), S.Integer(0)) if v != h]
    projector = P
    for v in others:
        projector = projector * (H-v*I36)/(h-v)
    basis = S.GramSchmidt(projector.columnspace(), orthonormal=True)
    assert len(basis) == dim
    columns.extend(basis)
    labels.extend([dim] * dim)
U = S.Matrix.hstack(*columns)
assert U.H * U == S.eye(14) and U*U.H == P
assert U.H*W*U == S.diag(*[1 if d == 9 else -6 if d == 4 else 15 for d in labels])

# Analytic vector pairs from Gamma_a J, J=i sigma_y tensor I (repo flavors).
symplectic = S.kronecker_product(S.I*sy,S.eye(2))
B = S.Matrix(6,5,lambda i,a:(gammas[a]*symplectic)[pairlist[i][0],pairlist[i][1]]/S.sqrt(2))
assert B.H*B == S.eye(5)
cart_basis = []
transverse = [0,2,3,4]
for a,b in combinations(transverse,2):
    e=S.zeros(5); e[a,b]=e[b,a]=1/S.sqrt(2); cart_basis.append(e)
for k in range(1,4):
    e=S.zeros(5)
    for a in transverse[:k]: e[a,a]=1/S.sqrt(k*(k+1))
    e[transverse[k],transverse[k]]=-k/S.sqrt(k*(k+1)); cart_basis.append(e)
for a in transverse:
    e=S.zeros(5); e[a,1]=e[1,a]=1/S.sqrt(2); cart_basis.append(e)
cart_basis.append(S.diag(-1,4,-1,-1,-1)/S.sqrt(20))
V=S.Matrix.hstack(*[S.Matrix([v for v in B*e*B.T]) for e in cart_basis])
assert V.H*V == S.eye(14) and V*V.H == P
assert V*S.diag(*([1]*9+[-6]*4+[15]))*V.H == W

# Exact PH test on all 2^8 states, including possible normal-order contractions.
def act_single(st,p,create):
    if bool((st>>p)&1)==create: return None
    return st^(1<<p),(-1)**((st&((1<<p)-1)).bit_count())
def act_sequence(st,sequence):
    sign=1
    for p,create in sequence:
        z=act_single(st,p,create)
        if z is None:return None
        st,sg=z; sign*=sg
    return st,sign
occupations=[[p for p in range(8) if (st>>p)&1] for st in states]
operator={}
for i,j in product(range(36),repeat=2):
    if W[i,j]==0:continue
    seq=[(p,False) for p in occupations[j]]+[(p,True) for p in reversed(occupations[i])]
    for st in range(256):
        z=act_sequence(st,seq)
        if z:
            target,sign=z; key=(target,st)
            operator[key]=operator.get(key,0)+sign*W[i,j]
operator={k:v for k,v in operator.items() if v!=0}
assert all(a.bit_count()==b.bit_count()==4 for a,b in operator)
ph=[]
for st in range(256):
    target=255; sign=1
    for p in reversed(range(8)):
        if not (st>>p)&1:continue
        f=p%4; partner=4*(p//4)+(f+2)%4
        target,sg=act_single(target,partner,False)
        sign*=sg*(1 if f<2 else -1)
    ph.append((target,sign))
ph_operator={(ph[a][0],ph[b][0]):ph[a][1]*ph[b][1]*S.conjugate(v)
             for (a,b),v in operator.items()}
assert ph_operator == operator

# Independent Cartesian STT contractions (abstract e5, repository Gamma^2).
d = lambda a, b: S.Integer(a == b)
n = lambda a: S.Integer(a == 4)
t = S.Matrix(5, 5, lambda a, b: S.sqrt(5)/2*(n(a)*n(b)-d(a,b)/5))
def uf(a, b, c, e):
    nn = (n(a)*n(b)*d(c,e)+n(a)*n(c)*d(b,e)+n(a)*n(e)*d(b,c)
          +n(b)*n(c)*d(a,e)+n(b)*n(e)*d(a,c)+n(c)*n(e)*d(a,b))
    dd = d(a,b)*d(c,e)+d(a,c)*d(b,e)+d(a,e)*d(b,c)
    return S.sqrt(42)/4*(n(a)*n(b)*n(c)*n(e)-nn/9+dd/63)
u = {(a,b,c,e): uf(a,b,c,e) for a,b,c,e in product(range(5),repeat=4)}
assert S.simplify(sum(v*v for v in u.values())) == 1
assert all(S.simplify(sum(u[a,a,c,e] for a in range(5))) == 0 for c,e in product(range(5),repeat=2))
cg224 = S.simplify(sum(t[a,b]*t[c,e]*v for (a,b,c,e),v in u.items()))
cg442 = S.simplify(sum(u[a,b,c,e]*u[a,b,c,f]*t[e,f] for a,b,c,e,f in product(range(5),repeat=5)))
umat = S.Matrix(25,25,lambda i,j:u[i//5,i%5,j//5,j%5])
cg444 = S.simplify(S.trace(umat**3))
assert cg224 == 5/S.sqrt(42)
assert cg442 == 7/(6*S.sqrt(5))
assert S.simplify(cg444-S.sqrt(S.Rational(200,1701))) == 0

# Orbital checks use all fourteen creators, not just a flavor-highest seed.
def orbital_action(vec, N, lower=True):
    out = {}
    for state, value in vec.items():
        for r in range(N-1):
            src, tgt = (r, r+1) if lower else (r+1, r)
            factor = math.sqrt((N-1-r)*(r+1))
            for flavor in range(4):
                h = hop(state, 4*tgt+flavor, 4*src+flavor)
                if h:
                    new, sign = h
                    out[new] = out.get(new, 0j) + value*sign*factor
    return {k:v for k,v in out.items() if abs(v)>1e-14}


def coefficient_m0(vec, N, J):
    """Independent generating-polynomial construction, three free indices."""
    out={}
    for state,value in vec.items():
        occ=[p for p in range(8) if (state>>p)&1]
        for r0,r1,r2 in product(range(N),repeat=3):
            r3=J+2-r0-r1-r2
            if not 0<=r3<N:continue
            rs=[r0,r1,r2,r3]
            coeff=value
            dest=[]
            for original,r in zip(occ,rs):
                if original//4==1:
                    if r==0: coeff=0; break
                    coeff*=r*math.sqrt(math.comb(N-1,r)/(N-1))
                else:
                    coeff*=math.sqrt(math.comb(N-1,r))
                dest.append(4*r+original%4)
            if coeff==0 or len(set(dest))!=4:continue
            sign=(-1)**sum(dest[a]>dest[b] for a,b in combinations(range(4),2))
            st=sum(1<<p for p in dest)
            out[st]=out.get(st,0j)+sign*coeff/math.sqrt(math.comb(2*J,J))
    return {k:v for k,v in out.items() if abs(v)>1e-14}


Un = np.array(U.evalf(), dtype=complex)
checks = []
for N in range(4,8):
    J = 2*N-4
    vecs = [{state:Un[i,j] for i,state in enumerate(states) if abs(Un[i,j])>1e-14} for j in range(14)]
    north_vecs=vecs
    highest = max((abs(v) for vec in vecs for v in orbital_action(vec,N,False).values()), default=0.)
    assert highest < 1e-12
    max_gram_error = 0.
    m0_terms = None
    for M in range(J,-J-1,-1):
        support = sorted(set().union(*(v.keys() for v in vecs)))
        arr = np.array([[v.get(k,0) for v in vecs] for k in support])
        err = float(np.max(np.abs(arr.conj().T@arr-np.eye(14))))
        max_gram_error = max(max_gram_error,err)
        assert err < 1e-10
        assert all(sum((N-1)-2*(p//4) for p in range(4*N) if (k>>p)&1)==2*M for k in support)
        if M == 0:
            m0_terms = [len(v) for v in vecs]
            polynomial_error=0.
            for north,vec in zip(north_vecs,vecs):
                independent=coefficient_m0(north,N,J)
                polynomial_error=max(polynomial_error,max((abs(independent.get(k,0)-vec.get(k,0))
                    for k in set(independent)|set(vec)),default=0.))
            assert polynomial_error<1e-10
        if M > -J:
            den = math.sqrt((J+M)*(J-M+1))
            vecs = [{k:v/den for k,v in orbital_action(vec,N).items()} for vec in vecs]
    bottom = max((abs(v) for vec in vecs for v in orbital_action(vec,N).values()),default=0.)
    assert bottom < 1e-10
    # Exact exclusion of 14 at M=4s and 4s-1 (all four-body states).
    forbidden = []
    for deficit in (0,1):
        bs = [sum(1<<p for p in occ) for occ in combinations(range(4*N),4)
              if sum(p//4 for p in occ)==deficit]
        ls = [lift(g,bs,N) for g in generators.values()]
        kk = sum((g*g/2 for g in ls),S.zeros(len(bs)))
        ev = kk.eigenvals()
        assert 5 not in ev
        forbidden.append({str(k):int(v) for k,v in ev.items()})
    checks.append(dict(N=N,J=J,highest_raising_residual=highest,
                       max_ladder_gram_error=max_gram_error,bottom_lowering_residual=bottom,
                       M0_polynomial_vs_ladder_error=polynomial_error,
                       M0_creator_term_counts=m0_terms,forbidden_C2_multiplicities=forbidden))

with (OUT/'north_creators.csv').open('w',newline='',encoding='utf-8') as fh:
    writer=csv.writer(fh); writer.writerow(['cluster','SO4_dimension','top_flavors','next_flavors','coefficient'])
    for j in range(14):
        for i,(p,q) in enumerate(product(pairlist,repeat=2)):
            if U[i,j]!=0:
                writer.writerow([j+1,labels[j],''.join(str(a+1) for a in p),''.join(str(a+1) for a in q),str(U[i,j])])
with (OUT/'north_operator.csv').open('w',newline='',encoding='utf-8') as fh:
    writer=csv.writer(fh); writer.writerow(['bra_top','bra_next','ket_top','ket_next','coefficient_times_3sqrt42'])
    pairs=list(product(pairlist,repeat=2))
    for i,j in product(range(36),repeat=2):
        if W[i,j]!=0:
            writer.writerow([''.join(str(a+1) for a in p) for p in (*pairs[i],*pairs[j])]+[str(W[i,j])])
report=dict(base_commit='232da36',scope='stage 0 only; no many-body Hamiltonian calculation',
            gamma_axis_one_based=2,flavor_segments=[[1,3],[2,4]],
            C2_spectrum_36={str(k):int(v) for k,v in K.eigenvals().items()},
            SO4_weights_times_3sqrt42={'9':1,'4':-6,'1':15},
            creator_terms=sum(v!=0 for v in U),north_eight_fermion_terms=sum(v!=0 for v in W),
            CG224=str(cg224),CG442=str(cg442),CG444=str(cg444),
            exact_gates=['P14 projector rank 14','orthonormal creators','SO4 scalar',
                         'operator Casimir 14','Hermiticity','trace zero','HS norm 1',
                         'Cartesian u norm and tracelessness','three trace contractions',
                         'analytic Gamma-J pair construction matches Casimir projector',
                         'full 256-state local PH evenness including contractions'],
            orbital_checks=checks)
(OUT/'verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
