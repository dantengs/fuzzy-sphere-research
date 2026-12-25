"""Independent wavefunction references for three insertions.

The Slater oracle acts on fixed-particle-number Fock wavefunctions. It never
uses the native Wick evaluator or its Green matrices. The interacting ED
reference shares only the Hamiltonian and pair-wavefunction definitions with
``ed_correlators``. ED is intended for N=2..5; Fock Slater tests for N<=3 are
cheap, while N=5 requires 63,504 amplitudes in the central spin sector.
"""
from functools import lru_cache
from itertools import combinations
import math

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, eye
from scipy.sparse.linalg import eigsh, expm_multiply

from so5_sphere_qmc.correlators import build_pair_wavefunctions
from so5_sphere_qmc.ed_correlators import (
    _contact_terms_spin, _sector_basis_spin, _build_pair_op,
)


def _popcount(bits):
    return bin(bits).count('1')


def _apply_word(bits, word):
    """Apply chronological (creation, mode) operations, with exact CAR signs."""
    sign = 1
    for create, mode in word:
        occupied = (bits >> mode) & 1
        if occupied == create:
            return None
        if _popcount(bits & ((1 << mode) - 1)) & 1:
            sign = -sign
        bits ^= 1 << mode
    return bits, sign


def word_matrix(source, destination, words):
    """Sparse sum of fermionic words; no Wick contractions enter here."""
    lookup = {int(bits): i for i, bits in enumerate(destination)}
    rows, cols, data = [], [], []
    for coefficient, word in words:
        if coefficient == 0:
            continue
        for col, bits in enumerate(source):
            out = _apply_word(int(bits), word)
            if out is not None and out[0] in lookup:
                rows.append(lookup[out[0]])
                cols.append(col)
                data.append(coefficient * out[1])
    return coo_matrix((data, (rows, cols)),
                      shape=(len(destination), len(source)), dtype=complex).tocsr()


def _mode(slot, spin, n, interleaved):
    return 4 * (slot // 2) + 2 * spin + slot % 2 if interleaved else 2*n*spin + slot


def onebody_matrix(source, destination, a, n, spin_to, spin_from, *, interleaved=True):
    words = [(a[i, j], ((False, _mode(j, spin_from, n, interleaved)),
                       (True, _mode(i, spin_to, n, interleaved))))
             for i, j in np.argwhere(np.asarray(a) != 0)]
    return word_matrix(source, destination, words)


def pair_matrix(source, n, singlet, *, interleaved=True):
    """Pseudopotential P^dag P, expanded directly into four-fermion words."""
    v0, v2, v4, stress = build_pair_wavefunctions(n)
    modes = (v0, v2, v4, v0)[singlet]
    weights = stress if singlet == 3 else np.ones(len(modes))
    words = []
    for weight, (_, _, _, a) in zip(weights, modes):
        factors = []
        for i, j in np.argwhere(a != 0):
            for vu, vd in ((0, 1), (1, 0)):
                factors.append((a[i, j], _mode(2*i+vu, 0, n, interleaved),
                                _mode(2*j+vd, 1, n, interleaved)))
        for ca, ia, ja in factors:
            for cb, ib, jb in factors:
                # P = c_down c_up; P^dag = c_up^dag c_down^dag.
                words.append((weight * ca.conjugate() * cb,
                              ((False, ib), (False, jb), (True, ja), (True, ia))))
    return word_matrix(source, source, words)


@lru_cache(maxsize=64)
def _subsets(d, k):
    return tuple(combinations(range(d), k))


@lru_cache(maxsize=32)
def _fock_basis(n, delta):
    d = 2*n
    return tuple(sum(1 << i for i in up) | sum(1 << (d+j) for j in dn)
                 for up in _subsets(d, n+delta) for dn in _subsets(d, n-delta))


def _exterior(b, k):
    subsets = np.asarray(_subsets(len(b), k), dtype=int)
    if k == 0:
        return np.ones((1, 1), complex)
    return np.linalg.det(b[subsets[:, None, :, None], subsets[None, :, None, :]])


def slater_pure_coefficients(layers, cuts):
    """All pure mixed coefficients from full Fock determinant source kicks.

    Exact polynomial degree is N in each source; an (N+1)^2 Fourier grid
    extracts every coefficient without truncating a Taylor expansion. This
    independent oracle scales to N=6 without constructing 853,776 amplitudes.
    """
    from scipy.linalg import block_diag
    layers=np.asarray(layers,dtype=np.clongdouble)
    d=len(layers[0]); n=d//2
    occupied=np.r_[np.tile([1.,0.],n),np.tile([0.,1.],n)]
    identity=np.eye(2*d,dtype=np.clongdouble); occupied_indices=np.flatnonzero(occupied)
    def determinant(matrix):
        a=matrix[np.ix_(occupied_indices,occupied_indices)].copy()
        product=np.clongdouble(1)
        for col in range(len(a)):
            pivot=col+int(np.argmax(abs(a[col:,col])))
            if a[pivot,col] == 0: return np.clongdouble(0)
            if pivot != col:
                a[[col,pivot]]=a[[pivot,col]]; product=-product
            product*=a[col,col]
            if col+1<len(a):
                a[col+1:,col+1:]-=a[col+1:,col,None]/a[col,col]*a[col,None,col+1:]
        return product
    intervals=[]; previous=0
    for cut in tuple(cuts)+(len(layers),):
        b=np.eye(d,dtype=np.clongdouble)
        for layer in layers[previous:cut]: b=layer@b
        intervals.append(block_diag(b,b)); previous=cut
    denominator=determinant(intervals[3]@intervals[2]@intervals[1]@intervals[0])
    pi=np.longdouble('3.141592653589793238462643383279502884')
    roots=np.exp(np.clongdouble(2j)*pi*np.arange(n+1)/(n+1))
    grid=np.zeros((n+1,n+1),np.clongdouble)
    metric=np.diag([1.,-1.]*n)
    for up in (True,False):
        source=(slice(0,d),slice(d,None)) if up else (slice(d,None),slice(0,d))
        late=identity.copy(); late[source[::-1]]=metric
        for i,x in enumerate(roots):
            early=identity.copy(); early[source]=x*metric
            for j,y in enumerate(roots):
                middle=identity.copy(); middle[source]=y*metric
                k=intervals[3]@late@intervals[2]@middle@intervals[1]@early@intervals[0]
                grid[i,j]+=.5*determinant(k)/denominator
    transform=roots[None,:]**(-np.arange(n+1)[:,None])
    return np.asarray(transform@grid@transform.T/grid.size,dtype=complex)


class SlaterFockOracle:
    """Propagate exterior powers of arbitrary spin-independent one-body layers."""
    def __init__(self, layers):
        self.layers = np.asarray(layers)
        self.n = len(self.layers[0]) // 2
        self.length = len(self.layers)
        self.trial = np.zeros(len(_fock_basis(self.n, 0)), complex)
        d = 2*self.n
        bits = sum(1 << (2*i) for i in range(self.n))
        bits |= sum(1 << (d+2*i+1) for i in range(self.n))
        self.trial[_fock_basis(self.n, 0).index(bits)] = 1
        self.norm = np.vdot(self.trial, self.propagate(self.trial, 0, 0, self.length))
        self._ops = {}

    def propagate(self, vector, delta, start, end):
        b = np.eye(2*self.n, dtype=complex)
        for layer in self.layers[start:end]:
            b = layer @ b
        up = _exterior(b, self.n+delta)
        dn = _exterior(b, self.n-delta)
        return (up @ vector.reshape(up.shape[1], dn.shape[1]) @ dn.T).ravel()

    def onebody(self, a, delta, spin_to, spin_from):
        target = delta + spin_from-spin_to
        return onebody_matrix(_fock_basis(self.n, delta), _fock_basis(self.n, target),
                              a, self.n, spin_to, spin_from, interleaved=False)

    def pair_operator(self, delta, singlet):
        return pair_matrix(_fock_basis(self.n, delta), self.n, singlet, interleaved=False)

    def power(self, vector, delta, rank, raising=True):
        a = np.diag([1., -1.] * self.n)
        for step in range(rank):
            vector = self.onebody(a, delta, 0 if raising else 1, 1 if raising else 0) @ vector
            vector /= step+1
            delta += 1 if raising else -1
        return vector, delta

    def expectation(self, cuts, operations):
        vector, delta, previous = self.trial.copy(), 0, 0
        for cut, operation in zip(cuts, operations):
            vector = self.propagate(vector, delta, previous, cut)
            vector, delta = operation(vector, delta)
            previous = cut
        if delta:
            return 0j
        return np.vdot(self.trial, self.propagate(vector, 0, previous, self.length))/self.norm

    def pure(self, cuts, rank1=1, rankm=1, conjugate_sign=1):
        values = []
        for raising in (True, False):
            values.append(self.expectation(cuts, [
                lambda v, d: self.power(v, d, rank1, raising),
                lambda v, d: self.power(v, d, rankm, raising),
                lambda v, d: self.power(v, d, rank1+rankm, not raising)]))
        return (values[0] + conjugate_sign*values[1])/2

    def evaluate(self, cuts, spec):
        """Return complex (three-point, middle one-point, outer two-point)."""
        from cpp_cpu.ope import (TripleSpinRaisingPure, Triple1Body,
                                 TripleSpinRaisingPairSinglet, build_triple_terms)
        t1, tm, t2 = cuts
        if isinstance(spec, TripleSpinRaisingPure):
            return spec.scale*self.pure(cuts, spec.rank1, spec.rankm, spec.conjugate_sign), 0j, 0j
        total = np.zeros(3, complex)
        if isinstance(spec, TripleSpinRaisingPairSinglet):
            def mid(v, d):
                key = (d, spec.singlet)
                if key not in self._ops:
                    self._ops[key] = self.pair_operator(d, spec.singlet)
                return self._ops[key] @ v, d
            for raising, weight in ((True, .5), (False, .5*spec.conjugate_sign)):
                early = lambda v,d: self.power(v,d,spec.rank,raising)
                late = lambda v,d: self.power(v,d,spec.rank,not raising)
                total[0] += weight*self.expectation(cuts, [early,mid,late])
                total[2] += .5*self.expectation((t1,t2), [early,late])
            total[1] = self.expectation((tm,), [mid])
        elif isinstance(spec, Triple1Body):
            def diagonal(a, sign):
                def action(v,d):
                    return (self.onebody(a,d,0,0)+sign*self.onebody(a,d,1,1))@v,d
                return action
            for weight, late_a, mid_a, early_a in build_triple_terms(self.n, spec):
                middle = diagonal(mid_a, spec.sm)
                if spec.kind == 'diag_diag_diag':
                    early,late=diagonal(early_a,spec.s1),diagonal(late_a,spec.s2)
                    total[0] += weight*self.expectation(cuts,[early,middle,late])
                    total[2] += weight*self.expectation((t1,t2),[early,late])
                else:
                    for up,sw in ((True,.5),(False,.5*spec.conjugate_sign)):
                        def early(v,d):
                            return self.onebody(early_a,d,0 if up else 1,1 if up else 0)@v,d+(1 if up else -1)
                        def late(v,d):
                            return self.onebody(late_a,d,1 if up else 0,0 if up else 1)@v,d-(1 if up else -1)
                        total[0] += weight*sw*self.expectation(cuts,[early,middle,late])
                        total[2] += weight*.5*self.expectation((t1,t2),[early,late])
                total[1] += weight*self.expectation((tm,),[middle])
        else:
            raise TypeError('unsupported OPE specification')
        total[0] *= spec.scale
        return tuple(total)

    def signed_outer(self,cuts,spec):
        """Disconnected partner with the same orientation sign as the triple."""
        if spec.kind == 'diag_diag_diag' or spec.conjugate_sign == 1:
            return self.evaluate(cuts,spec)[2]
        total=0j
        from cpp_cpu.ope import build_triple_terms
        for weight,late_a,mid_a,early_a in build_triple_terms(self.n,spec):
            for up,sign in ((True,.5),(False,.5*spec.conjugate_sign)):
                def early(v,d):
                    return self.onebody(early_a,d,0 if up else 1,1 if up else 0)@v,d+(1 if up else -1)
                def late(v,d):
                    return self.onebody(late_a,d,1 if up else 0,0 if up else 1)@v,d-(1 if up else -1)
                total+=weight*sign*self.expectation((cuts[0],cuts[2]),[early,late])
        return total


class ProjectedEDOracle(SlaterFockOracle):
    """Continuum finite-Theta ED in fixed-spin sectors.

    Pure ranks and pair singlets preserve these charges. One-body tensors are
    evaluated in small Q12=Lz=0 blocks by default. ``full_sectors=True`` retains
    all orbital/valley charge sectors for nonzero-M and arbitrary custom terms.
    """
    def __init__(self, n, g, theta, *, full_sectors=False):
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or not 2 <= n <= 5:
            raise ValueError('OPE ED supports integer N=2..5')
        if not np.isfinite(g) or not np.isfinite(theta) or theta < 0:
            raise ValueError('require finite g and theta >= 0')
        self.n, self.g, self.length = int(n), float(g), float(theta)
        self.full_sectors = full_sectors
        self._ops, self._sectors = {}, {}
        states, h = self.sector(0)
        if full_sectors:
            # The neutral boundary trial stays in Q12=Lz=0. Its small-sector
            # ground shift avoids underflow without a full-sector eigensolve.
            _,hd0,hp0=_contact_terms_spin(self.n,0)
            small=hd0-self.g*hp0
            self.shift=float(eigsh(small,k=1,which='SA',return_eigenvectors=False,
                                    v0=np.random.default_rng(412).normal(size=small.shape[0]),tol=1e-12)[0])
        elif len(states) <= 2:
            self.shift = float(np.linalg.eigvalsh(h.toarray())[0])
        else:
            self.shift = float(eigsh(h, k=1, which='SA', return_eigenvectors=False,
                                     v0=np.random.default_rng(412).normal(size=len(states)), tol=1e-12)[0])
        self.trial = np.zeros(len(states), complex)
        bits = (sum((1 << (2*i)) | (1 << (2*n+2*i+1)) for i in range(n)) if full_sectors
                else sum((1 << (4*i)) | (1 << (4*i+3)) for i in range(n)))
        self.trial[states.index(bits)] = 1
        half = self.propagate(self.trial, 0, 0, theta/2)
        self.norm = np.vdot(half, half)
        if not np.isfinite(self.norm) or self.norm.real <= 0:
            raise FloatingPointError('nonfinite or nonpositive ED projection normalization')

    def sector(self, delta):
        if delta not in self._sectors:
            states, hd, hp = (_full_contact_terms(self.n, delta) if self.full_sectors
                             else _contact_terms_spin(self.n, delta))
            self._sectors[delta] = states, hd-self.g*hp
        return self._sectors[delta]

    def propagate(self, vector, delta, start, end):
        if end == start or len(vector) == 0:
            return vector.copy()
        h = self.sector(delta)[1]
        shifted = h-self.shift*eye(len(vector), format='csr')
        return expm_multiply(-(end-start)*shifted, vector,
                             traceA=-(end-start)*float(shifted.diagonal().sum()))

    def onebody(self, a, delta, spin_to, spin_from):
        a = np.asarray(a)
        if not self.full_sectors and np.max(np.abs(a-np.diag(np.diag(a))), initial=0) > 1e-14:
            raise ValueError('ED onebody supports M=0 valley-diagonal tensors only')
        target = delta+spin_from-spin_to
        key = ('onebody', delta, spin_to, spin_from, a.tobytes())
        if key not in self._ops:
            self._ops[key] = onebody_matrix(self.sector(delta)[0], self.sector(target)[0],
                                            a, self.n, spin_to, spin_from,
                                            interleaved=not self.full_sectors)
        return self._ops[key]

    def pair_operator(self, delta, singlet):
        if self.full_sectors:
            return pair_matrix(self.sector(delta)[0], self.n, singlet, interleaved=False)
        states = self.sector(delta)[0]
        v0, v2, v4, stress = build_pair_wavefunctions(self.n)
        if singlet == 0:
            return _contact_terms_spin(self.n, delta)[2]
        return _build_pair_op(states, self.n, (v0,v2,v4,v0)[singlet],
                              mode_weights=stress if singlet == 3 else None)


def exact_ope(n, g, theta, triples, *, ope_operators):
    """Finite-Theta ED; each row is an explicit (early,middle,late) time triple.

    Returns raw and middle/outer-subtracted correlators. The subtraction is
    performed after exact expectations, never configuration by configuration.
    Multi-term tensor disconnected products are subtracted term by term and
    retain the conjugate-spin sign before harmonic summation.
    """
    from cpp_cpu.ope import Triple1Body, TripleSpinRaisingPairSinglet, build_triple_terms,parse_triple_spec
    ope_operators=tuple(parse_triple_spec(spec) for spec in ope_operators)
    triples = np.asarray(triples, dtype=float)
    if triples.ndim != 2 or triples.shape[1] != 3 or not len(triples) or not np.isfinite(triples).all():
        raise ValueError('triples must be finite (count,3) array')
    if np.any(triples < 0) or np.any(triples > theta) or np.any(np.diff(triples, axis=1)<0):
        raise ValueError('triples must satisfy 0 <= early <= middle <= late <= theta')
    from dataclasses import replace
    full = any(isinstance(spec,Triple1Body) and any(
        np.max(np.abs(a-np.diag(np.diag(a))),initial=0)>1e-14
        for term in build_triple_terms(n,spec) for a in term[1:]) for spec in ope_operators)
    oracle = ProjectedEDOracle(n, g, theta, full_sectors=full)
    output = {key:{} for key in ('three_point','middle_one_point','outer_two_point','connected')}
    for spec in ope_operators:
        if isinstance(spec,Triple1Body):
            values=np.zeros((len(triples),3),complex)
            connected=np.zeros(len(triples),complex)
            for weight,late,middle,early in build_triple_terms(n,spec):
                single=replace(spec,terms=((1.,late.conj().T,middle,early),))
                part=np.asarray([oracle.evaluate(tuple(cuts),single) for cuts in triples])
                signed=np.asarray([oracle.signed_outer(tuple(cuts),single) for cuts in triples])
                values+=weight*part
                connected+=weight*(part[:,0]-spec.scale*part[:,1]*signed)
        else:
            values = np.asarray([oracle.evaluate(tuple(cuts),spec) for cuts in triples])
            connected=values[:,0]-spec.scale*values[:,1]*values[:,2]
        component = np.real if spec.component == 'real' else np.imag
        for i,key in enumerate(('three_point','middle_one_point','outer_two_point')):
            output[key][spec.name] = (np.real(values[:,i]) if i==2 and isinstance(spec,TripleSpinRaisingPairSinglet)
                                      else component(values[:,i]))
        # Overall scale multiplies the composite observable once.
        output['connected'][spec.name] = component(connected)
    output.update(n=n,g=g,theta=theta,triples=triples,projection_norm=float(oracle.norm.real),
                  energy_shift=oracle.shift)
    return output


exact_ope_correlators = exact_ope


@lru_cache(maxsize=16)
def _full_contact_terms(n, delta):
    """Hamiltonian in full fixed-spin Fock sectors, including all Lz/valleys."""
    from so5_sphere_qmc.model import _max_spin_coefficient
    basis=_fock_basis(n,delta)
    dim=len(basis)
    hd,hp=csr_matrix((dim,dim)),csr_matrix((dim,dim))
    for orbital_sum in range(2*n-1):
        residual={}
        factors={}
        for f1,f2 in combinations(range(4),2):
            rows,cols,vals=[],[],[]
            for a in range(max(0,orbital_sum-n+1),min(n-1,orbital_sum)+1):
                b=orbital_sum-a
                i=_mode(2*a+f1%2,f1//2,n,False)
                j=_mode(2*b+f2%2,f2//2,n,False)
                coefficient=_max_spin_coefficient(n,a,b)
                for col,bits in enumerate(basis):
                    out=_apply_word(bits,((False,i),(False,j)))
                    if out is not None:
                        rows.append(residual.setdefault(out[0],len(residual)))
                        cols.append(col)
                        vals.append(coefficient*out[1])
            factors[f1,f2]=(rows,cols,vals)
        pair=csr_matrix((len(residual),dim))
        for flavors,(rows,cols,vals) in factors.items():
            factor=coo_matrix((vals,(rows,cols)),shape=pair.shape).tocsr()
            hd+=2*(factor.T@factor)
            if flavors in ((0,3),(1,2)):
                pair+=factor
        hp+=pair.T@pair
    return basis,hd,hp


def ground_state_matrix_elements(n, g, *, rank=1, singlet=0, states=6, degeneracy_tol=1e-9,spec=None):
    """Low-energy middle matrix and external-operator overlaps, with degeneracies.

    ``matrix[i,j]`` is <i|S|j> in spin-rank sector. ``overlaps[i]``
    is <i|T_rank^+|0>. Degenerate eigenvectors have arbitrary bases/phases;
    blocks and the overlap-projected block are the physically comparable data.
    The neutral ground state is selected by projection of the trial into its
    entire ground eigenspace, rather than selecting an arbitrary eigenvector.
    """
    if spec is not None:
        return _ground_ope_matrix_elements(n,g,spec,states,degeneracy_tol)
    oracle = ProjectedEDOracle(n,g,0)
    def spectrum(delta):
        basis,h=oracle.sector(delta)
        k=min(max(states,2),len(basis))
        if len(basis) <= 256 or k >= len(basis):
            e,v=np.linalg.eigh(h.toarray())
            return e[:k],v[:,:k]
        e,v=eigsh(h,k=k,which='SA',v0=np.random.default_rng(519).normal(size=len(basis)),tol=1e-12)
        order=np.argsort(e)
        return e[order],v[:,order]
    e0,v0=spectrum(0)
    ground=v0[:,np.abs(e0-e0[0])<=degeneracy_tol]
    neutral=ground@(ground.conj().T@oracle.trial)
    norm=np.linalg.norm(neutral)
    if norm < 1e-12:
        raise ValueError('trial has negligible overlap with neutral ground eigenspace')
    neutral/=norm
    energies,vectors=spectrum(rank)
    external,_=oracle.power(neutral,0,rank,True)
    overlaps=vectors.conj().T@external
    matrix=vectors.conj().T@(oracle.pair_operator(rank,singlet)@vectors)
    groups=[]
    for index,energy in enumerate(energies):
        if not groups or abs(energy-energies[groups[-1][0]])>degeneracy_tol:
            groups.append([])
        groups[-1].append(index)
    projected=[]
    for group in groups:
        a=overlaps[group]
        block=matrix[np.ix_(group,group)]
        projected.append(np.vdot(a,block@a))
    return dict(energies=energies,neutral_energy=e0[0],matrix=matrix,overlaps=overlaps,
                degeneracy_groups=groups,overlap_projected_blocks=np.asarray(projected),
                neutral_trial_overlap=norm,degeneracy_tol=degeneracy_tol,
                truncated=len(energies)<len(oracle.sector(rank)[0]))


def _ground_ope_matrix_elements(n,g,spec,states,degeneracy_tol):
    """Endpoint-overlap-resolved <late|middle|early> for every built-in OPE."""
    from cpp_cpu.ope import (parse_triple_spec,Triple1Body,TripleSpinRaisingPure,
                             TripleSpinRaisingPairSinglet,build_triple_terms)
    spec=parse_triple_spec(spec)
    full=isinstance(spec,Triple1Body) and any(
        np.max(abs(a-np.diag(np.diag(a))),initial=0)>1e-14
        for term in build_triple_terms(n,spec) for a in term[1:])
    oracle=ProjectedEDOracle(n,g,0,full_sectors=full)
    spectra={}
    def spectrum(delta):
        if delta in spectra: return spectra[delta]
        basis,h=oracle.sector(delta); k=min(max(2,int(states)),len(basis))
        if len(basis)<=256 or k==len(basis):
            e,v=np.linalg.eigh(h.toarray()); e,v=e[:k],v[:,:k]
        else:
            e,v=eigsh(h,k=k,which='SA',tol=1e-12,
                     v0=np.random.default_rng(917).normal(size=len(basis)))
            order=np.argsort(e); e,v=e[order],v[:,order]
        groups=[]
        for i,energy in enumerate(e):
            if not groups or abs(energy-e[groups[-1][0]])>degeneracy_tol: groups.append([])
            groups[-1].append(i)
        spectra[delta]=(e,v,groups)
        return spectra[delta]
    e0,v0,groups0=spectrum(0)
    ground=v0[:,groups0[0]]
    neutral=ground@(ground.conj().T@oracle.trial)
    overlap=np.linalg.norm(neutral)
    if overlap<1e-12: raise ValueError('trial has negligible neutral ground overlap')
    neutral/=overlap
    records=[]
    def record(early_delta,late_delta,early_ket,late_ket,middle,weight,label):
        ee,ve,ge=spectrum(early_delta); el,vl,gl=spectrum(late_delta)
        a=ve.conj().T@early_ket; b=vl.conj().T@late_ket
        matrix=np.column_stack([vl.conj().T@middle(v) for v in ve.T])
        blocks=[]
        for lg in gl:
            blocks.append([np.vdot(b[lg],matrix[np.ix_(lg,eg)]@a[eg]) for eg in ge])
        records.append(dict(label=label,weight=weight,early_sector=early_delta,late_sector=late_delta,
            early_energies=ee,late_energies=el,early_overlaps=a,late_overlaps=b,matrix=matrix,
            early_degeneracy_groups=ge,late_degeneracy_groups=gl,overlap_projected_blocks=np.asarray(blocks),
            early_truncated=len(ee)<len(oracle.sector(early_delta)[0]),
            late_truncated=len(el)<len(oracle.sector(late_delta)[0])))
    if isinstance(spec,TripleSpinRaisingPure):
        for up in (True,False):
            sign=1 if up else -1; early_delta=sign*spec.rank1; late_delta=sign*(spec.rank1+spec.rankm)
            early,_=oracle.power(neutral,0,spec.rank1,up)
            late,_=oracle.power(neutral,0,spec.rank1+spec.rankm,up)
            record(early_delta,late_delta,early,late,
                   lambda v:oracle.power(v,early_delta,spec.rankm,up)[0],.5*spec.scale,str(sign))
    elif isinstance(spec,TripleSpinRaisingPairSinglet):
        for up in (True,False):
            delta=spec.rank if up else -spec.rank
            endpoint,_=oracle.power(neutral,0,spec.rank,up)
            operator=oracle.pair_operator(delta,spec.singlet)
            record(delta,delta,endpoint,endpoint,lambda v:operator@v,.5*spec.scale,str(delta))
    elif isinstance(spec,Triple1Body):
        for term,(weight,late,middle,early) in enumerate(build_triple_terms(n,spec)):
            if spec.kind=='diag_diag_diag':
                def diag(a,s,d): return oracle.onebody(a,d,0,0)+s*oracle.onebody(a,d,1,1)
                ek=diag(early,spec.s1,0)@neutral; lk=diag(late,spec.s2,0).conj().T@neutral
                op=diag(middle,spec.sm,0)
                record(0,0,ek,lk,lambda v:op@v,weight*spec.scale,str(term))
            else:
                for up in (True,False):
                    delta=1 if up else -1
                    ek=oracle.onebody(early,0,0 if up else 1,1 if up else 0)@neutral
                    lk=oracle.onebody(late,delta,1 if up else 0,0 if up else 1).conj().T@neutral
                    op=oracle.onebody(middle,delta,0,0)+spec.sm*oracle.onebody(middle,delta,1,1)
                    record(delta,delta,ek,lk,lambda v:op@v,
                           .5*weight*spec.scale*(1 if up else spec.conjugate_sign),'%d:%d'%(term,delta))
    else: raise TypeError('ground matrix reference supports built-in OPE specifications')
    return dict(neutral_energy=e0[0],neutral_trial_overlap=overlap,terms=records,
                degeneracy_tol=degeneracy_tol,full_sectors=full,
                phase_convention='individual vectors arbitrary; overlap-projected degenerate blocks invariant',
                truncation_note='increase states to resolve degeneracies intersecting the retained spectral edge')

