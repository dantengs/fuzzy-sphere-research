"""Independent fixed-charge fermionic ED and finite-projector correlators.

The many-body interaction is built with exact integer binomial coefficients,
not with the HS density-vertex factorization. Basis states use orbital-major
flavors (up0, up1, down0, down1). Energies use normal-ordered V0=1.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb, sqrt
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, eye
from scipy.sparse.linalg import eigsh, expm_multiply


_popcount = getattr(int, "bit_count", None) or (lambda x: bin(x).count("1"))


@lru_cache(maxsize=32)
def sector_basis(n, delta_up=0, lz=0):
    """N_up=N+delta, N_down=N-delta, Q12=0, integer Lz, N=2..5."""
    if isinstance(n,bool) or not isinstance(n,int) or not 2 <= n <= 5:
        raise ValueError("ED supports integer 2 <= N <= 5")
    if isinstance(delta_up,bool) or not isinstance(delta_up,int) or abs(delta_up)>2:
        raise ValueError("delta_up must be an integer in [-2,2]")
    if isinstance(lz,bool) or not isinstance(lz,int):raise ValueError('Lz must be an integer')
    by_spin=[]
    for count,offset in ((n+delta_up,0),(n-delta_up,2)):
        lookup=defaultdict(list)
        for modes in combinations(range(2*n),count):
            v0=sum(i%2==0 for i in modes)
            orb=sum(i//2 for i in modes)
            bits=sum(1 << (4*(i//2)+i%2+offset) for i in modes)
            lookup[(v0,orb)].append(bits)
        by_spin.append(lookup)
    out=[]
    for (v0,orb), ups in by_spin[0].items():
        for u in ups:
            out.extend(u|d for d in by_spin[1].get((n-v0,n*(n-1)+lz-orb),()))
    return tuple(sorted(out))


def _annihilate_pair(bits, i, j):
    if not (bits & (1<<i) and bits & (1<<j)):
        return None
    sign = -1 if _popcount(bits & ((1<<i)-1))%2 else 1
    bits ^= 1<<i
    if _popcount(bits & ((1<<j)-1))%2:
        sign = -sign
    return bits^(1<<j),sign


@lru_cache(maxsize=32)
def contact_terms(n, delta_up=0, lz=0):
    """Return basis, H_den, H_pair; sparse annihilator-factor construction."""
    basis=sector_basis(n,delta_up,lz)
    dim=len(basis)
    density=csr_matrix((dim,dim),dtype=float)
    pairing=csr_matrix((dim,dim),dtype=float)
    for total in range(2*n-1):
        orbital=[(a,total-a,sqrt(comb(n-1,a)*comb(n-1,total-a)/comb(2*n-2,total)))
                 for a in range(max(0,total-n+1),min(n-1,total)+1)]
        residual={}
        entries={}
        for f1,f2 in combinations(range(4),2):
            data=[]
            for a,b,cg in orbital:
                i,j=4*a+f1,4*b+f2
                for col,bits in enumerate(basis):
                    state=_annihilate_pair(bits,i,j)
                    if state is not None:
                        bits2,sgn=state
                        row=residual.setdefault(bits2,len(residual))
                        data.append((row,col,sgn*cg))
            entries[(f1,f2)]=data
        sym=csr_matrix((len(residual),dim),dtype=float)
        for flavors, ent in entries.items():
            rows,cols,values=zip(*ent) if ent else ([],[],[])
            mat=coo_matrix((values,(rows,cols)),shape=(len(residual),dim)).tocsr()
            density=density+2*(mat.T@mat)
            if flavors in ((0,3),(1,2)):
                sym=sym+mat
        pairing=pairing+sym.T@sym
    return basis,density.tocsr(),pairing.tocsr()


def hamiltonian(n,g,delta_up=0,*,lz=0):
    if not np.isfinite(g) or not 0 <= g <= 4:
        raise ValueError("require 0 <= g <= 4")
    basis,den,pair=contact_terms(n,delta_up,lz)
    return basis,den-g*pair


def diagonalize_sector(n,g,delta_up=0,*,lowest=None):
    """Diagonalize one explicitly specified charge sector.

    If lowest is None, return its full dense spectrum and eigenvectors;
    otherwise calculate that many low eigenpairs with a sparse Hermitian solver.
    Quantum-number labels in degenerate spaces require additional resolution.
    """
    basis,h=hamiltonian(n,g,delta_up)
    if lowest is None:
        values,vectors=np.linalg.eigh(h.toarray())
    else:
        if isinstance(lowest,bool) or not isinstance(lowest,int) or not 0<lowest<len(basis):
            raise ValueError("lowest must be between 1 and dimension-1")
        values,vectors=eigsh(h,k=lowest,which='SA',tol=1e-12)
        order=np.argsort(values);values,vectors=values[order],vectors[:,order]
    return basis,values,vectors


def trial_vector(n):
    basis=sector_basis(n,0)
    bits=sum((1<<(4*m))|(1<<(4*m+3)) for m in range(n))
    v=np.zeros(len(basis));v[basis.index(bits)]=1
    return v


def pair_operator(basis, modes, *, flavors=((0,3),(1,2))):
    """Many-body sum_M P_M^dagger P_M from supplied orbital pair matrices."""
    basis=tuple(basis);dim=len(basis)
    out=csr_matrix((dim,dim),dtype=float)
    for mode in modes:
        matrix=np.asarray(mode,dtype=float)
        if matrix.ndim!=2 or matrix.shape[0]!=matrix.shape[1]:
            raise ValueError("pair mode must be square")
        residual={};data=[]
        for a,b in np.argwhere(abs(matrix)>1e-14):
            for f1,f2 in flavors:
                i,j=4*int(a)+f1,4*int(b)+f2
                for col,bits in enumerate(basis):
                    state=_annihilate_pair(bits,i,j)
                    if state is not None:
                        bits2,sgn=state
                        row=residual.setdefault(bits2,len(residual))
                        data.append((row,col,float(matrix[a,b])*sgn))
        rows,cols,values=zip(*data) if data else ([],[],[])
        p=coo_matrix((values,(rows,cols)),shape=(len(residual),dim)).tocsr()
        out=out+p.T@p
    return out.tocsr()


def one_body_matrix(source_basis, target_basis, coefficients):
    """Lift sum_ij A_ij c_i^dagger c_j between explicit bitstring bases."""
    a=np.asarray(coefficients,dtype=complex)
    if a.ndim != 2 or a.shape[0] != a.shape[1] or not np.isfinite(a).all():
        raise ValueError("coefficients must be a finite square matrix")
    target={state:i for i,state in enumerate(target_basis)}
    rows=[];cols=[];values=[]
    for col,bits in enumerate(source_basis):
        for i,j in np.argwhere(abs(a)>0):
            i,j=int(i),int(j)
            if not bits & (1<<j):continue
            sign=-1 if _popcount(bits & ((1<<j)-1))%2 else 1
            tmp=bits^(1<<j)
            if tmp & (1<<i):continue
            if _popcount(tmp & ((1<<i)-1))%2:sign=-sign
            out=tmp|(1<<i)
            if out in target:
                rows.append(target[out]);cols.append(col);values.append(sign*a[i,j])
    return coo_matrix((values,(rows,cols)),shape=(len(target_basis),len(source_basis))).tocsr()


def so5_casimir(basis, n):
    """Many-body SO(5) Casimir via all intermediate flavor sectors.

    The source is any fixed-particle bitstring basis. Intermediate states
    are generated explicitly; projecting each generator back to the source
    before squaring would incorrectly remove charge-changing contributions.
    """
    from .operators import so5_fundamental_generators
    basis=tuple(basis)
    intermediate=set()
    for bits in basis:
        for orbital in range(n):
            for f in range(4):
                j=4*orbital+f
                if bits & (1<<j):
                    tmp=bits^(1<<j)
                    for h in range(4):
                        i=4*orbital+h
                        if not tmp & (1<<i):intermediate.add(tmp|(1<<i))
    target=tuple(sorted(intermediate))
    out=csr_matrix((len(basis),len(basis)),dtype=complex)
    for generator in so5_fundamental_generators():
        op=one_body_matrix(basis,target,np.kron(np.eye(n),generator))
        out=out+op.conj().T@op
    return out.tocsr()


def angular_momentum_squared(basis, n):
    """L^2 in an Lz=0 sector, retaining the Lz=1 intermediate space."""
    from .operators import orbital_generators
    basis=tuple(basis);target=set()
    for bits in basis:
        twice_lz=sum((2*orbital-(n-1))*((bits>>(4*orbital+flavor))&1)
                     for orbital in range(n) for flavor in range(4))
        if twice_lz != 0:raise ValueError("L2 construction requires Lz=0 source")
        for orbital in range(n-1):
            for flavor in range(4):
                i,j=4*(orbital+1)+flavor,4*orbital+flavor
                if bits&(1<<j) and not bits&(1<<i):target.add(bits^(1<<j)^(1<<i))
    _,plus=orbital_generators(n)
    lp=one_body_matrix(basis,tuple(sorted(target)),np.kron(plus,np.eye(4)))
    return (lp.conj().T@lp).tocsr()


def particle_hole_parity(source_basis, target_basis, n):
    """Raw unitary P: c†_(m,f) -> (-1)^(s-m) eps_f c_(-m,bar f).

    Physical Tcc parity additionally includes the vacuum phase and (-1)^L.
    With flavor order (up0,up1,down0,down1), the barred flavors are
    (down1,down0,up1,up0), and eps=(+,+,-,-). In half-filled sectors
    this map preserves delta_up. A valley-only swap is a different symmetry
    and gives the wrong Tcc physical parity for the vector and current.
    """
    source=tuple(source_basis);target={b:i for i,b in enumerate(target_basis)}
    full=(1<<(4*n))-1;eps=(1,1,-1,-1);bar=(3,2,1,0)
    rows=[];cols=[];values=[]
    for col,bits in enumerate(source):
        state=full;sign=1
        for k in range(4*n):
            if not bits&(1<<k):continue
            orbital,flavor=divmod(k,4)
            j=4*(n-1-orbital)+bar[flavor]
            if not state&(1<<j):raise ArithmeticError("invalid particle-hole map")
            if _popcount(state&((1<<j)-1))%2:sign=-sign
            sign*=((-1)**(n-1-orbital))*eps[flavor]
            state^=1<<j
        if state not in target:raise ValueError("target basis does not contain parity image")
        rows.append(target[state]);cols.append(col);values.append(sign)
    return coo_matrix((values,(rows,cols)),shape=(len(target),len(source))).tocsr()


def quantum_number_residuals(state, l2, c2, parity):
    """Return expectation values and residual norms; mixed states are not labelled."""
    v=np.asarray(state,dtype=complex)
    norm=np.linalg.norm(v)
    if not np.isfinite(norm) or norm==0:raise ValueError("state must have finite nonzero norm")
    v=v/norm;result={}
    for name,operator in (('L2',l2),('C2',c2),('P_raw',parity)):
        applied=operator@v
        value=np.vdot(v,applied)
        result[name]={'expectation':float(value.real),'imaginary':float(value.imag),
                      'residual':float(np.linalg.norm(applied-value*v))}
    return result


def classify_quantum_numbers(state, vacuum, l2, c2, parity, *, tolerance=1e-8):
    """Resolve L,C2,P_phys only for simultaneous eigenstates with small residuals.

    P_phys = P_raw(state) P_raw(vacuum) (-1)^L in the Tcc convention.
    Degenerate eigenspaces must first be diagonalized in the symmetry operators.
    """
    if not np.isfinite(tolerance) or tolerance<=0:raise ValueError("positive tolerance required")
    q=quantum_number_residuals(state,l2,c2,parity)
    q0=quantum_number_residuals(vacuum,l2,c2,parity)
    def raw_sign(d):
        val=d['P_raw']['expectation'];rounded=int(np.rint(val))
        return rounded if rounded in (-1,1) and abs(val-rounded)<=tolerance else None
    l2val=q['L2']['expectation']
    if l2val < -tolerance:return {'status':'UNRESOLVED','diagnostics':q,'vacuum_diagnostics':q0}
    l=int(np.rint((np.sqrt(1+4*max(l2val,0))-1)/2))
    p,p0=raw_sign(q),raw_sign(q0)
    valid=(all(d['residual']<=tolerance and abs(d['imaginary'])<=tolerance for d in q.values())
           and q0['P_raw']['residual']<=tolerance and p is not None and p0 is not None
           and abs(l2val-l*(l+1))<=tolerance)
    if not valid:return {'status':'UNRESOLVED','diagnostics':q,'vacuum_diagnostics':q0}
    return {'status':'RESOLVED','L':l,'C2':q['C2']['expectation'],
            'P_phys':p*p0*((-1)**l),'diagnostics':q}


def finite_theta_one_point(h, trial, op, theta, t, *, energy_shift=0.0):
    """Projected one-point function at arbitrary time t measured from right."""
    return finite_theta_correlator(h,h,trial,eye(len(trial),format='csr'),op,
                                   theta,t,t,energy_shift=energy_shift)


def finite_theta_matrix(h_source,h_target,trial,operators,theta,t1,t2,*,same_sector=False,energy_shift=0.0):
    """Return late-by-early 2pt matrix and, for identical sectors, endpoint 1pts.

    Each supplied operator maps source to target; its adjoint is the late
    insertion. A caller must explicitly assert `same_sector` before one-point
    functions can be formed. The result is unconnected and is anchor-specific.
    """
    ops=tuple(operators);size=len(ops)
    if not size:raise ValueError("at least one operator is required")
    matrix=np.empty((size,size),complex)
    for i,late in enumerate(ops):
        for j,early in enumerate(ops):
            matrix[i,j]=finite_theta_correlator(h_source,h_target,trial,early,csr_matrix(late).conj().T,
                                                theta,t1,t2,energy_shift=energy_shift)
    early1=late1=None
    if same_sector:
        if csr_matrix(h_source).shape!=csr_matrix(h_target).shape:
            raise ValueError("same_sector requires identical dimensions")
        early1=np.array([finite_theta_one_point(h_source,trial,op,theta,t1,energy_shift=energy_shift) for op in ops])
        late1=np.array([finite_theta_one_point(h_source,trial,csr_matrix(op).conj().T,theta,t2,energy_shift=energy_shift) for op in ops])
    return {'two_point':matrix,'early_one_point':early1,'late_one_point':late1}


def finite_theta_correlator(h_source, h_target, trial, early_op, late_op, theta, t1, t2,
                            *, energy_shift=0.0):
    """<trial|e^{-(Theta-t2)H} O2 e^{-(t2-t1)H'} O1 e^{-t1 H}|trial>/Z.

    early_op maps source to target; late_op maps target to source. Insertion
    times are measured from the right end of the projector. Shift is common.
    """
    if not (np.isfinite([theta,t1,t2,energy_shift]).all() and 0 <= t1 <= t2 <= theta):
        raise ValueError("require 0 <= t1 <= t2 <= Theta and finite inputs")
    h=csr_matrix(h_source); k=csr_matrix(h_target)
    a=csr_matrix(early_op);b=csr_matrix(late_op)
    v=np.asarray(trial,dtype=complex)
    if (h.shape!=(len(v),len(v)) or k.shape[0]!=k.shape[1] or
            a.shape!=(k.shape[0],len(v)) or b.shape!=(len(v),k.shape[0])):
        raise ValueError("incompatible sector/operator dimensions")
    for matrix in (h,k):
        if not np.isfinite(matrix.data).all():raise ValueError("nonfinite Hamiltonian")
        delta=matrix-matrix.conj().T
        if delta.nnz and np.max(abs(delta.data))>1e-12:
            raise ValueError("Hamiltonian must be Hermitian")
    hs=h-energy_shift*eye(h.shape[0],format='csr');ks=k-energy_shift*eye(k.shape[0],format='csr')
    right=expm_multiply(-t1*hs,v)
    middle=expm_multiply(-(t2-t1)*ks,a@right)
    left=expm_multiply(-(theta-t2)*hs,v)
    norm=np.vdot(v,expm_multiply(-theta*hs,v))
    if abs(norm)==0 or not np.isfinite(norm):
        raise FloatingPointError("unresolved projected normalization")
    return np.vdot(left,b@middle)/norm
