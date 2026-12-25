"""Exact, finite-layer block Ritz matrices on a projected Slater determinant.

No full Hilbert basis, previous energies, fitted coefficients or ED input.
Integer orbitals and arbitrary-length bit strings are used at every size.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, lcm, prod
from sys import version_info

from .pairs import symmetric, columns, projector_rows, quadrupole, trace_weights


if version_info >= (3,10):
    pop = int.bit_count
else:
    def pop(x):
        return bin(x).count("1")


def _rule(a,b,c,d):
    """Compile c†_c c†_d c_b c_a. Sites are positive one-bit masks."""
    toggle = parity = 0
    phase = 1
    for bit in (a,b,d,c):
        below = bit-1
        if pop(below & toggle) & 1:
            phase = -phase
        parity ^= below
        toggle ^= bit
    return a|b|c|d, a|b, toggle, parity, phase


def _contacts(n, trace):
    """Forward for building Dv, reverse for a matrix element against x.

    The return values are integer rules and their positive common denominators.
    Only the final insertion may use angular quadrature.
    """
    w = [comb(n-1,i) for i in range(n)]
    u = 2*n-1
    common = lcm(*(comb(2*n-2,t) for t in range(u)))
    insertion = lcm(*( (v / comb(2*n-2,t)).denominator for t,v in trace.items()))
    rows, outer, pole = [], [], []
    for t in range(u):
        count = comb(2*n-2,t)
        mass = common//count
        v = trace.get(t,Fraction(0)) * insertion / count
        if v.denominator!=1:
            raise ArithmeticError("noninteger rule")
        modes = {}
        for f,g in combinations(range(4),2):
            modes[f,g] = [(1<<(4*i+f),1<<(4*(t-i)+g),w[i]*w[t-i])
                          for i in range(max(0,t+1-n),min(t+1,n))]
        special = ((0,3),(1,2))
        for source,old in modes.items():
            for target in (special if source in special else (source,)):
                coupling = 2*int(source==target)-int(source in special)
                for a,b,win in old:
                    for c,d,wout in modes[target]:
                        required,taken,flip,par,sign = _rule(a,b,c,d)
                        coeff = coupling*sign
                        sig = (required,taken,flip,par)
                        rows.append((*sig,coeff*win*mass))
                        if t==0:
                            pole.append((*sig,coeff*wout))
                        if v:
                            outer.append((*sig,coeff*wout*v.numerator))
    return (common,rows), (insertion,outer), pole


def _seeds(n):
    """X_r on F and the contact quadrupole with separate integer gauges."""
    f = ((1<<(4*n))-1)//15 * 9
    r = len(symmetric(n))
    first = r+2
    columns0 = {f:[Fraction(1)]+[Fraction(0)]*(first-1)}
    scales = [1]*first
    for t,low,weight,table in projector_rows(n):
        q = quadrupole(n,t)
        for k,w in enumerate(weight):
            x = low+k
            a,b = 1<<(4*x),1<<(4*(t-x)+3)
            for i in range(len(weight)):
                y = low+i
                c,d = 1<<(4*y+1), 1<<(4*(t-y)+2)
                need,must,toggle,parity,phase = _rule(a,b,c,d)
                if f & need != must or f^toggle in columns0:
                    raise ArithmeticError("invalid crossed determinant")
                if pop(parity & f)&1:
                    phase = -phase
                row = [Fraction(0)]*first
                for j,(wave,z) in enumerate(table):
                    row[1+j] = phase*w*wave[i]*wave[k]/z
                row[-1] = q*row[1]
                columns0[f^toggle] = row
                for j,v in enumerate(row):
                    scales[j] = lcm(scales[j],v.denominator)
    ints = {x:[v.numerator*(a//v.denominator) for a,v in zip(scales,row)]
            for x,row in columns0.items()}
    return ints, scales


def _layers(n, data, forward):
    """One full action on every seed. No rotation-based pruning in this step."""
    seeds,scales = data
    den,rules = forward
    size = len(scales)
    u = 2*n-1
    rows = {x:a+[-u*den*v for v in a] for x,a in seeds.items()}
    for x,vec in seeds.items():
        terms = [(size+i,v) for i,v in enumerate(vec) if v]
        for req,must,toggle,parity,h in rules:
            if x & req != must:
                continue
            if pop(x&parity)&1:
                h = -h
            y = x^toggle
            row = rows.get(y)
            if row is None:
                row = rows[y] = [0]*(2*size)
            for k,v in terms:
                row[k] += v*h
    for row in rows.values():
        if row[size]*scales[1] != -row[1]*den:
            raise ArithmeticError("D F must equal -X0 F")
    return rows, scales+[den*v for v in scales]


def _block(x,lanes):
    """Occupation of (0,2) and (3,1), using two base-four digits per orbital."""
    return ((x&lanes)+((x>>2)&lanes)) | ((((x>>1)&lanes)+((x>>3)&lanes))<<2)


def _word(x,lanes):
    # Fermion order 0213, and doublets (0,-2), (3,1).
    a = ((x>>2)&~x)&lanes
    b = (x&~(x>>2))&(lanes<<1)
    z = a|b
    swaps = (x>>1)&(x>>2)&lanes
    phase = pop(swaps)+pop(a)+pop(z)//2
    return z, -1 if phase&1 else 1


def _angular(m,n):
    return [(-1)**h * 6 * factorial(m-h+1)*factorial(h+1)
            * (factorial(n+3)//factorial(m+3)) for h in range(m+1)]


def _metric(block,weights):
    product = 1
    for b in weights:
        product *= b**((block&3)+((block>>2)&3))
        block >>= 4
    return product


def _subsets(word):
    sub = word
    while sub:
        yield sub
        sub = (sub-1)&word
    yield 0


def _dense_index(words):
    # In a heavily populated block sum rows by every subset of their
    # up-flip mask. Intersection counts determine the rotation distance.
    index = {}
    for z,a in words:
        sets = index.setdefault(pop(z),{})
        for p in _subsets(z):
            sets[p] = sets.get(p,0)+a
    return index


def _deltas(kernel,total,k):
    # h=(|left|+|right|)/2 - i, i=intersection size. Impossible entries
    # outside [0,m] may be any value. Newton interpolation is evaluated
    # only at physical intersections. Here the extension is by zero.
    values = [kernel[total//2-i] if 0<=total//2-i<len(kernel) else 0 for i in range(k+1)]
    out = []
    while values:
        out.append(values[0])
        values = [b-a for a,b in zip(values,values[1:])]
    return out


def _projection(n,rows,radix,accelerate):
    """Return all projected bra components in one signed integer.

    A query may be in a higher transfer layer than the variational vectors.
    Only absence of its whole rotation block permits dropping that query.
    """
    lanes = ((1<<(4*n))-1)//15
    groups = {}
    for x,row in rows.items():
        if pop(x)!=2*n or pop(x&(5*lanes))!=n or pop(x&(3*lanes))!=n:
            raise ArithmeticError("charge sector")
        key = _block(x,lanes)
        z,sign = _word(x,lanes)
        a = sum(v<<(i*radix) for i,v in enumerate(row) if v)
        if a:
            groups.setdefault(key,[]).append((z,sign*a))

    coeff = {}
    kernels = {}
    direct, dense = {}, {}
    for block,words in groups.items():
        m = n-pop(block&(10*lanes))
        if m not in kernels:
            kernels[m] = _angular(m,n)
        if accelerate and len(words)>=64:
            dense[block] = (m,_dense_index(words))
        else:
            direct[block] = (kernels[m],words)
    del groups

    @lru_cache(maxsize=65536)
    def projected(y):
        key = _block(y,lanes)
        raw = direct.get(key)
        if raw is None and key not in dense:
            return 0
        z,sign = _word(y,lanes)
        if raw is not None:
            kernel,bra = raw
            tot = 0
            for w,a in bra:
                tot += kernel[pop(z^w)//2]*a
        else:
            m,index = dense[key]
            tot = 0
            nz = pop(z)
            for k,bucket in index.items():
                if (k+nz)&1:
                    raise ArithmeticError("rotation word parity")
                tag = m,k,nz
                if tag not in coeff:
                    coeff[tag] = _deltas(kernels[m], k+nz,min(k,nz))
                ds = coeff[tag]
                for p in _subsets(z):
                    if p in bucket:
                        tot += bucket[p]*ds[pop(p)]
        return sign*tot
    return projected, len(direct)+len(dense), len(dense)


def _insert(x, rules, projected):
    value = 0
    for req,must,toggle,parity,h in rules:
        if x & req == must:
            a = projected(x^toggle)
            if a:
                value += (-h if pop(x&parity)&1 else h)*a
    return value


def _unpack(sums,radix,maximum,scales,den):
    count = len(scales)
    out = []
    mask = (1<<radix)-1
    mid = 1<<(radix-1)
    for i,value in enumerate(sums):
        row = []
        for j in range(count):
            a = value & mask
            if a>=mid:
                a -= mask+1
            if abs(a)>maximum:
                raise ArithmeticError("integer packing bound exceeded")
            value = (value-a)>>radix
            row.append(Fraction(a,den*scales[i]*scales[j]))
        if value:
            raise ArithmeticError("oversized final column")
        out.append(row)
    if out != list(map(list,zip(*out))):
        raise ArithmeticError("Hermiticity")
    return out


def project(n, *, trace="pole", accelerate=True, reverse=False):
    """Return the two full matrices in the unnormalized raw basis.

    trace='all' uses the unrestricted insertion for validation. Setting
    accelerate=False disables the intersection transform for large blocks.
    """
    labels = columns(n)
    w = [comb(n-1,i) for i in range(n)]
    forward,(insertion,rules),local = _contacts(n,trace_weights(n,trace))
    rows, scales = _layers(n,_seeds(n),forward)
    size = len(scales)
    if len(labels)!=size or any(len(v)!=size for v in rows.values()):
        raise ArithmeticError("row schema")

    # Each packed component of every final contraction is bounded in
    # absolute value. There are at most len(rows)**2 bra/ket pairs,
    # |rotation matrix element|<=1, and at most the l1 norm of the rule
    # coefficients per pair. Signed packing uses no floating point.
    high = max(max(map(abs,v)) for v in rows.values())
    omega = factorial(n+3)
    l1 = max(1,sum(abs(row[-1]) for row in rules), sum(abs(row[-1]) for row in local))
    limit = (len(rows)*high)**2 * max(w)**(2*n) * omega * l1
    bits = limit.bit_length()+2
    projected,num_blocks,num_dense = _projection(n,rows,bits,accelerate)
    lanes = ((1<<(4*n))-1)//15
    g,h,h0 = [0]*size,[0]*size,[0]*size
    walk = reversed(rows) if reverse else iter(rows)
    for x in walk:
        row = rows[x]
        if not any(row):
            continue
        measure = _metric(_block(x,lanes),w)
        a = projected(x)*measure
        b = _insert(x,rules,projected)*measure
        c = _insert(x,local,projected)*measure
        for i,v in enumerate(row):
            if v:
                g[i] += a*v
                h[i] += b*v
                h0[i] += c*v
    projected.cache_clear()
    norm = prod(w)**2*omega
    gram = _unpack(g,bits,limit,scales,norm)
    ham = _unpack(h,bits,limit,scales,norm*insertion)
    one = _unpack(h0,bits,limit,scales,norm)
    u = 2*n-1
    half = size//2
    for i in range(size):
        for j in range(size):
            scalar_i,scalar_j = i%half!=half-1,j%half!=half-1
            if scalar_i and scalar_j and ham[i][j] != u*one[i][j]:
                raise ArithmeticError("local scalar insertion")
            if scalar_i!=scalar_j and (gram[i][j] or ham[i][j]):
                raise ArithmeticError("cross-spin mixing")
            if i<half and ham[i][j]-u*gram[i][j] != gram[half+i][j]:
                raise ArithmeticError("inconsistent descendant")
    return (dict(n=n,columns=labels,G=gram,H=ham),
            dict(rows=len(rows),blocks=num_blocks,dense=num_dense,packed_bits=bits,
                 trace=trace,accelerated=accelerate,reverse=reverse))
