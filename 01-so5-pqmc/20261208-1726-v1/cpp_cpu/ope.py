"""Declarative chronological three-point operators and normalization geometry.

Times are (early, middle, late); left is the early-to-middle gap. Dense
custom late matrices name A2, whose adjoint is inserted. Compiled term
matrices are actual insertions, with NO further late adjoint. Harmonics
obey Y[L,-M]=(-1)**M Y[L,M].H. All specifications are immutable and JSON safe.
"""
import ctypes as ct
from dataclasses import dataclass, fields, replace
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import math
import numpy as np
from .operators import (_integer, _matrix, _validate, spherical_harmonic_bands,
                        SpinRaisingPure, SpinFlip1Body, Diag1Body,
                        PairSingletBlock, PairStress, OneBodyCustomMatrix)


def _signed_integer(x, name):
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, (int, np.integer)):
        raise ValueError('%s must be an integer' % name)
    return int(x)


def _common(op):
    _validate(op)
    if isinstance(op.conjugate_sign, bool) or op.conjugate_sign not in (-1, 1):
        raise ValueError('conjugate_sign must be -1 or 1')


@dataclass(frozen=True)
class TripleSpinRaisingPure:
    name: str
    rank1: int = 1
    rankm: int = 1
    scale: float = 1.0
    component: str = 'real'
    conjugate_sign: int = 1
    def __post_init__(self):
        _common(self)
        if self.conjugate_sign!=1: raise ValueError('pure triple requires conjugate_sign=+1')
        _integer(self.rank1, 'rank1', 1)
        _integer(self.rankm, 'rankm', 1)


@dataclass(frozen=True)
class TripleTerm:
    weight: complex
    late: object
    mid: object
    early: object
    def __post_init__(self):
        weight = self.weight
        if isinstance(weight, dict):
            weight = complex(weight['real'], weight.get('imag', 0))
        weight = complex(weight)
        if not np.isfinite(weight):
            raise ValueError('term weight must be finite')
        object.__setattr__(self, 'weight', weight)
        for key in ('late', 'mid', 'early'):
            object.__setattr__(self, key, _matrix(getattr(self, key)))
        if len({len(self.late),len(self.mid),len(self.early)}) != 1 or len(self.late)%2:
            raise ValueError('term matrices must have equal dimension 2N')


def _parse_term(term):
    if isinstance(term,TripleTerm): return term
    if isinstance(term,dict): return TripleTerm(**term)
    if len(term)!=4: raise ValueError('a term requires three matrices and one scalar weight')
    first_scalar=np.ndim(term[0])==0
    last_scalar=np.ndim(term[3])==0
    if first_scalar and not last_scalar: return TripleTerm(*term)
    if last_scalar and not first_scalar: return TripleTerm(term[3],term[0],term[1],term[2])
    raise ValueError('term order is (A2,Am,A1,weight) or (weight,A2,Am,A1)')


@dataclass(frozen=True)
class Triple1Body:
    name: str
    kind: str = 'flip_diag_flip'
    L2: int = 0
    Lm: int = 0
    L1: int = 0
    valley2: object = 'tau_z'
    valleym: object = 'tau_z'
    valley1: object = 'tau_z'
    s2: int = -1
    sm: int = -1
    s1: int = -1
    conjugate_sign: object = None
    coupling: str = 'scalar'
    M2: int = 0
    Mm: int = 0
    M1: int = 0
    terms: object = None
    scale: float = 1.0
    component: str = 'real'
    def __post_init__(self):
        if self.conjugate_sign is None:
            object.__setattr__(self,'conjugate_sign',self.sm if self.kind=='flip_diag_flip' else 1)
        _common(self)
        if self.kind not in ('flip_diag_flip', 'diag_diag_diag'):
            raise ValueError('unknown one-body triple kind')
        if self.coupling not in ('scalar', 'fixed'):
            raise ValueError('coupling must be scalar or fixed')
        for suffix in ('2', 'm', '1'):
            ell = _integer(getattr(self, 'L'+suffix), 'L'+suffix)
            magnetic = _signed_integer(getattr(self, 'M'+suffix), 'M'+suffix)
            if abs(magnetic)>ell:
                raise ValueError('magnetic component exceeds L')
            sign = getattr(self, 's'+suffix)
            if isinstance(sign, bool) or sign not in (-1,1):
                raise ValueError('spin sign must be -1 or 1')
            object.__setattr__(self, 'valley'+suffix, _matrix(getattr(self,'valley'+suffix),2))
        if self.terms is not None:
            terms = tuple(_parse_term(t) for t in self.terms)
            if not terms:
                raise ValueError('terms cannot be empty')
            object.__setattr__(self, 'terms', terms)
        elif self.coupling == 'scalar' and not abs(self.Lm-self.L1)<=self.L2<=self.Lm+self.L1:
            raise ValueError('angular momenta cannot couple to a scalar')


@dataclass(frozen=True)
class TripleSpinRaisingPairSinglet:
    name: str
    rank: int = 1
    singlet: int = 0
    scale: float = 1.0
    component: str = 'real'
    conjugate_sign: int = 1
    def __post_init__(self):
        _common(self)
        if self.conjugate_sign!=1: raise ValueError('singlet triple requires conjugate_sign=+1')
        _integer(self.rank, 'rank', 1)
        _integer(self.singlet, 'singlet')
        if self.singlet>3:
            raise ValueError('singlet is V0=0, V2=1, V4=2, or stress=3')


@dataclass(frozen=True)
class TriplePluginOperator:
    name: str
    opcode: int
    output_shape: tuple = ()
    scale: float = 1.0
    component: str = 'real'
    conjugate_sign: int = 1
    def __post_init__(self):
        _common(self)
        _integer(self.opcode, 'opcode', 1000)
        object.__setattr__(self, 'output_shape', tuple(_integer(x,'shape',1) for x in self.output_shape))


_TYPES = {x.__name__: x for x in (TripleSpinRaisingPure,Triple1Body,
          TripleSpinRaisingPairSinglet,TriplePluginOperator)}


def parse_triple_spec(spec):
    if isinstance(spec, tuple(_TYPES.values())):
        return spec
    if isinstance(spec, str):
        spec = json.loads(spec)
    if not isinstance(spec,dict):
        raise ValueError('triple spec must be a dataclass, dict or JSON')
    data = dict(spec)
    kind = data.pop('type', None)
    if kind not in _TYPES:
        raise ValueError('unknown triple type %r' % kind)
    return _TYPES[kind](**data)


def _json_value(value):
    if isinstance(value, complex):
        return {'real':value.real,'imag':value.imag}
    if isinstance(value, np.generic):
        return _json_value(value.item())
    if isinstance(value, TripleTerm):
        return {f.name:_json_value(getattr(value,f.name)) for f in fields(value)}
    if isinstance(value, (tuple,list,np.ndarray)):
        arr = np.asarray(value) if not any(isinstance(v,TripleTerm) for v in value) else None
        if arr is not None and arr.ndim==2 and arr.dtype.kind=='c':
            return {'real':arr.real.tolist(),'imag':arr.imag.tolist()}
        return [_json_value(v) for v in value]
    return value


def triple_spec(spec):
    op=parse_triple_spec(spec)
    return dict(type=type(op).__name__, **{f.name:_json_value(getattr(op,f.name)) for f in fields(op)})


def triple_plan_fingerprint(specs, *, n=None):
    specs=tuple(parse_triple_spec(s) for s in specs)
    if n is not None: n=_integer(n,'n',1)
    terms=None if n is None else [build_triple_terms(n,s) for s in specs]
    return _fingerprint(specs,n,terms)


def _fingerprint(specs,n,terms):
    payload={'version':1,'n':None if n is None else _integer(n,'n',1),
             'specs':[triple_spec(op) for op in specs]}
    if n is not None:
        payload['compiled_terms']=[[(w.real,w.imag,*[hashlib.sha256(np.ascontiguousarray(a,dtype='<c16').tobytes()).hexdigest() for a in (late,mid,early)])
                                    for w,late,mid,early in data] for data in terms]
    return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def wigner_3j(j1,j2,j3,m1,m2,m3):
    """Racah formula with exact rational factorial sum (half integers allowed)."""
    args=[Fraction(str(x)) for x in (j1,j2,j3,m1,m2,m3)]
    if any((2*x).denominator!=1 for x in args):
        raise ValueError('angular momenta must be integer or half integer')
    a,b,c,x,y,z=args
    if min(a,b,c)<0:
        raise ValueError('angular momenta must be nonnegative')
    if x+y+z or abs(x)>a or abs(y)>b or abs(z)>c or not abs(a-b)<=c<=a+b:
        return 0.0
    facargs=(a+b-c,a-b+c,-a+b+c,a+b+c+1,a+x,a-x,b+y,b-y,c+z,c-z)
    if any(t.denominator!=1 or t<0 for t in facargs):
        return 0.0
    f=[math.factorial(int(t)) for t in facargs]
    norm=Fraction(f[0]*f[1]*f[2],f[3])
    for v in f[4:]: norm*=v
    lo=max(0,int(b-c-x),int(a-c+y))
    hi=min(int(a+b-c),int(a-x),int(b+y))
    accum=Fraction(0)
    for k in range(lo,hi+1):
        den=math.prod(math.factorial(int(t)) for t in
                      (k,a+b-c-k,a-x-k,b+y-k,c-b+x+k,c-a-y+k))
        accum+=Fraction((-1)**k,den)
    sign=(-1)**int(a-b-z)
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec=max(80,int(a+b+c)*3+30)
        value=(Decimal(accum.numerator)/Decimal(accum.denominator))*\
              (Decimal(norm.numerator)/Decimal(norm.denominator)).sqrt()
        return sign*float(value)


def clebsch_gordan(j1,m1,j2,m2,J,M):
    """Condon--Shortley CG coefficient; arguments are (j1,m1,j2,m2,J,M)."""
    if m1+m2!=M:
        return 0.0
    return (-1)**int(j1-j2+M)*math.sqrt(2*J+1)*wigner_3j(j1,j2,J,m1,m2,-M)


@lru_cache(maxsize=32)
def _harmonic_bands_cached(n,L):
    return spherical_harmonic_bands(n,L)


def harmonic_matrix(n,L,M):
    n,L=_integer(n,'n',1),_integer(L,'L')
    M=_signed_integer(M,'M')
    if abs(M)>L: raise ValueError('|M| exceeds L')
    if L>=n: return np.zeros((n,n),complex)
    band=dict(_harmonic_bands_cached(n,L)[L])[abs(M)]
    out=np.diag(band,-abs(M)).astype(complex)
    return out if M>=0 else (-1)**abs(M)*out.conj().T


def build_triple_terms(n,spec):
    """Return (complex weight, actual late, actual middle, actual early)."""
    n=_integer(n,'n',1)
    op=parse_triple_spec(spec)
    if not isinstance(op,Triple1Body): return []
    if op.terms is not None:
        out=[(t.weight,np.asarray(t.late).conj().T,np.asarray(t.mid),np.asarray(t.early)) for t in op.terms]
        if any(a.shape!=(2*n,2*n) for t in out for a in t[1:]):
            raise ValueError('custom triple matrices must have shape (2N,2N)')
        return out
    modes=[(op.M2,op.Mm,op.M1,1.)] if op.coupling=='fixed' else []
    if op.coupling=='scalar':
        for m2 in range(-op.L2,op.L2+1):
            for mm in range(-op.Lm,op.Lm+1):
                m1=-m2-mm
                if abs(m1)>op.L1: continue
                w=(-1)**m2*clebsch_gordan(op.Lm,mm,op.L1,m1,op.L2,-m2)/math.sqrt(2*op.L2+1)
                if w: modes.append((m2,mm,m1,w))
    return [(complex(w),np.kron(harmonic_matrix(n,op.L2,m2),np.asarray(op.valley2).conj().T),
             np.kron(harmonic_matrix(n,op.Lm,mm),op.valleym),
             np.kron(harmonic_matrix(n,op.L1,m1),op.valley1)) for m2,mm,m1,w in modes]


class TripleTermDesc(ct.Structure):
    _fields_=[(x,ct.c_int) for x in ('late','mid','early')]+[(x,ct.c_double) for x in ('real','imag')]


class TripleChannelDesc(ct.Structure):
    _fields_=[(x,ct.c_int) for x in ('opcode','rank1','rankm','kind','s2','sm','s1','conjugate_sign','first_term','nterms','component','width')]+[('scale',ct.c_double)]


class TriplePlan(ct.Structure):
    _fields_=[(x,ct.c_int) for x in ('count','width','nterms','nmatrices')]+[(x,ct.c_void_p) for x in ('channels','terms','matrices')]


class CompiledTriplePlan:
    def __init__(self,n,specs):
        self.n=_integer(n,'n',1)
        self.specs=tuple(parse_triple_spec(s) for s in specs)
        if not self.specs or len({s.name for s in self.specs})!=len(self.specs):
            raise ValueError('triple plan must be nonempty with unique names')
        matrices=[]; terms=[]; desc=[]; self.layout=[]; self.term_data={}; self.width=0
        lookup={}
        def intern(a):
            a=np.ascontiguousarray(a,dtype=np.complex128)
            key=a.tobytes()
            if key not in lookup:
                lookup[key]=len(matrices); matrices.append(a)
            return lookup[key]
        for op in self.specs:
            first=len(terms); rank1=rankm=kind=0; width=1
            if isinstance(op,TripleSpinRaisingPure):
                opcode=1; rank1=op.rank1; rankm=op.rankm
                if rank1+rankm>2*n: raise ValueError('total raising rank exceeds 2N')
            elif isinstance(op,Triple1Body):
                opcode=2; kind=int(op.kind=='diag_diag_diag')
                data=build_triple_terms(n,op); self.term_data[op.name]=data
                for w,a,b,c in data:
                    terms.append(TripleTermDesc(intern(a),intern(b),intern(c),w.real,w.imag))
                width=1+2*len(data)
            elif isinstance(op,TripleSpinRaisingPairSinglet):
                opcode=3; rank1=op.rank; kind=op.singlet
                if rank1>2*n: raise ValueError('rank exceeds 2N')
                if (kind==1 and n<3) or (kind==2 and n<5) or (kind==3 and n<2):
                    raise ValueError('pair channel unavailable at this N')
            else:
                opcode=op.opcode; width=math.prod(op.output_shape)
            desc.append(TripleChannelDesc(opcode,rank1,rankm,kind,getattr(op,'s2',-1),getattr(op,'sm',-1),getattr(op,'s1',-1),op.conjugate_sign,first,len(terms)-first,int(op.component=='imag'),width,op.scale))
            self.layout.append((op.name,self.width,width)); self.width+=width
        self.descriptors=(TripleChannelDesc*len(desc))(*desc)
        self.terms=(TripleTermDesc*len(terms))(*terms)
        self.matrices=np.ascontiguousarray(matrices,dtype=np.complex128).reshape(-1,2*n,2*n)
        self.native=TriplePlan(len(desc),self.width,len(terms),len(matrices),ct.cast(self.descriptors,ct.c_void_p),ct.cast(self.terms,ct.c_void_p),self.matrices.ctypes.data)
        self.fingerprint=_fingerprint(self.specs,n,[self.term_data.get(s.name,[]) for s in self.specs])


def standard_ope_specs(n):
    n=_integer(n,'n',1)
    out=[TripleSpinRaisingPure('pure_%d_%d'%(a,b),a,b) for a,b in ((1,1),(1,2),(2,1),(2,2)) if a+b<=n]
    out += [TripleSpinRaisingPairSinglet('singlet_r%d'%r,r) for r in (1,2) if r<=n]
    out.append(Triple1Body('ward_Q',valley2='tau_z',valleym='identity',valley1='tau_z',conjugate_sign=-1))
    if n>=2:
        out += [Triple1Body('J_phi_phi',L2=1,Lm=1,L1=0,valley2='identity',scale=1/math.sqrt(3)),
                Triple1Body('dphi_J_phi',L2=1,Lm=1,L1=0,valleym='identity',conjugate_sign=-1,scale=1/math.sqrt(3))]
    return out


def required_two_point_operators(ope_specs,n):
    """Named prerequisites. Pure norms use the same divided-power convention.

    For scalar harmonic channels the norm is the spin-summed magnetic average;
    custom terms require explicit user-supplied normalization mappings.
    """
    n=_integer(n,'n',1)
    ops={}
    for spec in ope_specs:
        op=parse_triple_spec(spec)
        if isinstance(op,TripleSpinRaisingPure):
            for r in (op.rank1,op.rankm,op.rank1+op.rankm):
                item=SpinRaisingPure('ope_pure_r%d'%r,r); ops[item.name]=item
        elif isinstance(op,TripleSpinRaisingPairSinglet):
            item=SpinRaisingPure('ope_pure_r%d'%op.rank,op.rank); ops[item.name]=item
            item=PairStress('ope_stress') if op.singlet==3 else PairSingletBlock('ope_singlet')
            ops[item.name]=item
        elif isinstance(op,Triple1Body):
            for suffix in ('2','m','1'):
                kind='diag' if suffix=='m' or op.kind=='diag_diag_diag' else 'flip'
                if op.terms is None:
                    ell=getattr(op,'L'+suffix)
                    modes=range(-ell,ell+1) if op.coupling=='scalar' else [getattr(op,'M'+suffix)]
                    valley=np.asarray(getattr(op,'valley'+suffix))
                    if suffix=='2': valley=valley.conj().T
                    arrays=[np.kron(harmonic_matrix(n,ell,m),valley) for m in modes]
                else:
                    idx={'2':1,'m':2,'1':3}[suffix]
                    arrays=[term[idx] for term in build_triple_terms(n,op)]
                for i,a in enumerate(arrays):
                    # Pair evaluator inserts A_L.H at late, A_R at early.
                    # Norm of an actual late annihilation insertion uses A2.H.
                    if suffix=='2': a=a.conj().T
                    name=op.name+'__norm_'+suffix+'_'+str(i)
                    ops[name]=OneBodyCustomMatrix(name,a,kind=kind,spin_sign=getattr(op,'s'+suffix))
                    if kind=='diag':
                        ops[name+'__imag']=replace(ops[name],name=name+'__imag',component='imag')
    return list(ops.values())


def normalization_pairs(triple,slices):
    slices=_integer(slices,'slices',1)
    a,b,c=(_integer(t,'triple time') for t in triple)
    if not 0<=a<=b<=c<=slices: raise ValueError('invalid chronological triple')
    l=b-a; r=c-b; d=min(l,r)
    candidates={'early':(b-2*l,b),'late':(b,b+2*r),'mid':(b-d,b+d)}
    return {k:p if 0<=p[0]<=p[1]<=slices else None for k,p in candidates.items()}


def required_pairs_for_triples(triples,slices):
    slices=_integer(slices,'slices',1)
    pairs=set()
    for a,b,c in triples:
        a,b,c=(_integer(t,'triple time') for t in (a,b,c))
        if not 0<=a<=b<=c<=slices: raise ValueError('require 0 <= early <= middle <= late <= slices')
        pairs.update(((a,b),(b,c),(a,c)))
        pairs.update(p for p in normalization_pairs((a,b,c),slices).values() if p is not None)
    return sorted(pairs)


def build_time_triples(slices,dtau_l_steps,dtau_r_steps,*,n_anchors=1,min_buffer=0,include_required_pairs=True):
    slices=_integer(slices,'slices',2); n_anchors=_integer(n_anchors,'n_anchors',1); min_buffer=_integer(min_buffer,'min_buffer')
    left=sorted({_integer(x,'left lag') for x in dtau_l_steps})
    right=sorted({_integer(x,'right lag') for x in dtau_r_steps})
    triples=set()
    for l in left:
        for r in right:
            lo=min_buffer+(2*l if include_required_pairs else l)
            hi=slices-min_buffer-(2*r if include_required_pairs else r)
            if lo>hi: raise ValueError('projection too short for requested triple and normalization pairs')
            centers=np.rint(np.linspace(lo,hi,min(n_anchors,hi-lo+1))).astype(int) if n_anchors>1 else [(lo+hi)//2]
            triples.update((int(t-l),int(t),int(t+r)) for t in centers)
    triples=sorted(triples)
    return triples,required_pairs_for_triples(triples,slices) if include_required_pairs else []


# Analysis lives separately to keep specification and ctypes construction lightweight.
def aggregate_ope(*args,**kwargs):
    from .ope_analysis import aggregate_ope as implementation
    return implementation(*args,**kwargs)


def summarize_ope_correlators(*args,**kwargs):
    from .ope_analysis import summarize_ope_correlators as implementation
    return implementation(*args,**kwargs)
