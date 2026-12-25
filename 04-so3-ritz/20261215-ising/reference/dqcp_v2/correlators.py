"""Fixed-configuration Wick algebra and whole-chain connected estimators."""
from functools import lru_cache
import numpy as np

try:
    import numba as _nb
    _HAS_NUMBA = True
except ImportError:  # pragma: no cover
    _nb = None
    _HAS_NUMBA = False


def bilinear_one_point(operator,density):
    """<c^dag A c>=Tr(A D), D_ij=<c_j^dag c_i>."""
    a=np.asarray(operator);d=np.asarray(density)
    if a.ndim!=2 or d.shape[-2:]!=a.shape:raise ValueError('incompatible operator/density')
    return np.einsum('ij,...ji->...',a,d)


def bilinear_two_point(late_operator,early_operator,density_late,density_early,particle,hole):
    """<O_A(t2) O_B(t1)> for t2>=t1 with the documented G/H orientation."""
    a=np.asarray(late_operator);b=np.asarray(early_operator)
    d2=np.asarray(density_late);d1=np.asarray(density_early);g=np.asarray(particle);h=np.asarray(hole)
    if a.ndim!=2 or a.shape!=b.shape or d1.shape!=d2.shape or g.shape!=h.shape or g.shape!=d1.shape or g.shape[-2:]!=a.shape:raise ValueError('incompatible Wick shapes')
    return bilinear_one_point(a,d2)*bilinear_one_point(b,d1)+np.einsum('ij,...jk,kl,...li->...',a,g,b,h)


def pair_product_one_point(density,late_mode,early_mode,late_flavors,early_flavors):
    """<P_late^dag P_early> via equal-time Gaussian Wick contraction."""
    d=np.asarray(density);a=np.asarray(late_mode);b=np.asarray(early_mode)
    if a.ndim!=2 or a.shape!=b.shape or a.shape[0]!=a.shape[1] or d.shape[-2:]!=(4*len(a),4*len(a)):raise ValueError('incompatible pair modes/density')
    fa,fb=late_flavors;fc,fd=early_flavors
    if any(not isinstance(x,int) or not 0<=x<4 for x in (fa,fb,fc,fd)) or fa==fb or fc==fd:raise ValueError('invalid pair flavors')
    dca=d[...,fc::4,fa::4];ddb=d[...,fd::4,fb::4]
    dda=d[...,fd::4,fa::4];dcb=d[...,fc::4,fb::4]
    return (np.einsum('ab,cd,...ca,...db->...',a.conj(),b,dca,ddb,optimize=True)
            -np.einsum('ab,cd,...da,...cb->...',a.conj(),b,dda,dcb,optimize=True))


def energy_equal_time(density,n,g):
    """Normal-ordered H_den-g H_pair on a Gaussian transition density."""
    from itertools import combinations
    from .operators import pair_modes
    if not np.isfinite(g) or not 0<=g<=4:raise ValueError('require 0<=g<=4')
    d=np.asarray(density)
    if d.shape[-2:]!=(4*n,4*n):raise ValueError('density shape must end in (4N,4N)')
    value=np.zeros(d.shape[:-2],complex)
    for mode in pair_modes(n,0):
        for f in combinations(range(4),2):value+=2*pair_product_one_point(d,mode,mode,f,f)
        for f in ((0,3),(1,2)):
            for h in ((0,3),(1,2)):value-=g*pair_product_one_point(d,mode,mode,f,h)
    return value


def structure_factor(density,n,ell):
    """SO(5) vector component S_ell, M-averaged, normalized by N^2."""
    from .operators import spherical_harmonic
    d=np.asarray(density)
    if d.shape[-2:]!=(4*n,4*n):raise ValueError('density shape must end in (4N,4N)')
    flavor=np.kron(np.diag([1.,-1.]),np.diag([1.,-1.]))
    ans=np.zeros(d.shape[:-2],complex)
    for m in range(-ell,ell+1):
        op=np.kron(spherical_harmonic(n,ell,m),flavor)
        ans+=bilinear_two_point(op.conj().T,op,d,d,np.eye(4*n)-d,d)
    return ans/((2*ell+1)*n*n)


def wick_ordered(contractions):
    """Gaussian expectation of an ordered even fermion string.

    contractions[i,j] must be <f_i f_j> for i<j in the original operator
    order. The caller constructs contractions with the correct time ordering.
    """
    c=np.asarray(contractions,dtype=complex)
    if c.ndim!=2 or c.shape[0]!=c.shape[1] or c.shape[0]%2 or not np.isfinite(c).all():raise ValueError('expected finite even square contraction matrix')
    def rec(indices):
        if not indices:return 1.+0j
        head=indices[0];out=0j
        for j in range(1,len(indices)):
            out+=((-1)**(j-1))*c[head,indices[j]]*rec(indices[1:j]+indices[j+1:])
        return out
    return rec(list(range(len(c))))


def _pair_density_terms(n,relative):
    """Expand sum_M P_M^dagger P_M into normal-ordered four-fermion strings."""
    from .operators import pair_modes
    result=[]
    for mode in pair_modes(n,relative):
        nonzero=[(int(a),int(b),mode[a,b]) for a,b in np.argwhere(np.abs(mode)>1e-14)]
        for fa,fb in ((0,3),(1,2)):
            for fc,fd in ((0,3),(1,2)):
                for a,b,ca in nonzero:
                    for c,d,cb in nonzero:
                        # P annihilates c_(d,fd)c_(c,fc); dagger reverses order.
                        ops=((1,4*a+fa),(1,4*b+fb),(0,4*d+fd),(0,4*c+fc))
                        result.append((complex(ca).conjugate()*cb,ops))
    return result


def _ordered_contractions(ops,density_late,density_early,particle,hole):
    size=len(ops);c=np.zeros((size,size),complex)
    for i,(ci,mi,ti) in enumerate(ops):
        for j in range(i+1,size):
            cj,mj,tj=ops[j]
            if ci==cj:continue
            if ti==tj:
                d=density_late if ti==1 else density_early
                c[i,j]=d[mj,mi] if ci else (float(mi==mj)-d[mi,mj])
            elif ti==1 and tj==0:
                c[i,j]=hole[mj,mi] if ci else particle[mi,mj]
            else:raise ValueError('fermion strings must be late-time-first')
    return c


def singlet_wick(n,density_late,density_early,particle,hole,*,relatives=None,max_term_pairs=200000):
    """Exact reference V_k Wick one-/two-point functions on one field path.

    This intentionally simple 8-fermion reference scales badly; it is not a
    production kernel. The two-point matrix is unconnected, late-by-early.
    """
    arrays=[np.asarray(x,complex) for x in (density_late,density_early,particle,hole)]
    if any(x.shape!=(4*n,4*n) or not np.isfinite(x).all() for x in arrays):raise ValueError('expected four finite (4N,4N) matrices')
    from .operators import resolve_singlet_relatives
    choices=resolve_singlet_relatives(n,relatives)
    terms=[_pair_density_terms(n,k) for k in choices]
    if sum(len(x) for x in terms)**2>max_term_pairs:raise ValueError('reference Wick expansion exceeds explicit resource limit')
    ones=np.zeros((2,len(terms)),complex);two=np.zeros((len(terms),len(terms)),complex)
    for i,group in enumerate(terms):
        for time in (0,1):
            for coeff,ops in group:
                tagged=tuple((kind,index,time) for kind,index in ops)
                ones[time,i]+=coeff*wick_ordered(_ordered_contractions(tagged,*arrays))
    for i,late in enumerate(terms):
        for j,early in enumerate(terms):
            for a,oa in late:
                tagged_a=tuple((kind,index,1) for kind,index in oa)
                for b,ob in early:
                    tagged=tagged_a+tuple((kind,index,0) for kind,index in ob)
                    two[i,j]+=a*b*wick_ordered(_ordered_contractions(tagged,*arrays))
    return {'relative':choices,'early_one_point':ones[0],'late_one_point':ones[1],'two_point':two}


if _HAS_NUMBA:
    @_nb.njit(cache=True)
    def _antidiag_direct_terms_nb(w_anti, rels_arr, du2, dd2, du1, dd1, gu, hu, gd, hd):
        chains = du2.shape[0]
        n_groups = w_anti.shape[0]
        n = w_anti.shape[2]
        dim = 2 * n
        lu = np.zeros((chains, n_groups, dim, dim), dtype=np.complex128)
        ld = np.zeros((chains, n_groups, dim, dim), dtype=np.complex128)
        eu = np.zeros((chains, n_groups, dim, dim), dtype=np.complex128)
        ed = np.zeros((chains, n_groups, dim, dim), dtype=np.complex128)

        for g_i in range(n_groups):
            k = rels_arr[g_i]
            s_min_g = k
            s_max_g = 2 * n - 2 - k
            for a in range(n):
                for c in range(n):
                    s_lo = max(s_min_g, max(a, c))
                    s_hi = min(s_max_g, min(a + n - 1, c + n - 1))
                    if s_lo > s_hi:
                        continue
                    for b_c in range(chains):
                        s_lu00 = 0j; s_lu01 = 0j; s_lu10 = 0j; s_lu11 = 0j
                        s_ld00 = 0j; s_ld01 = 0j; s_ld10 = 0j; s_ld11 = 0j
                        s_eu00 = 0j; s_eu01 = 0j; s_eu10 = 0j; s_eu11 = 0j
                        s_ed00 = 0j; s_ed01 = 0j; s_ed10 = 0j; s_ed11 = 0j
                        for s in range(s_lo, s_hi + 1):
                            ww = w_anti[g_i, s, a] * w_anti[g_i, s, c]
                            if ww == 0.0:
                                continue
                            r2 = 2 * (s - c)
                            c2 = 2 * (s - a)
                            s_lu00 += ww * dd2[b_c, r2 + 1, c2 + 1]
                            s_lu01 += ww * dd2[b_c, r2,     c2 + 1]
                            s_lu10 += ww * dd2[b_c, r2 + 1, c2    ]
                            s_lu11 += ww * dd2[b_c, r2,     c2    ]

                            s_ld00 += ww * du2[b_c, r2 + 1, c2 + 1]
                            s_ld01 += ww * du2[b_c, r2,     c2 + 1]
                            s_ld10 += ww * du2[b_c, r2 + 1, c2    ]
                            s_ld11 += ww * du2[b_c, r2,     c2    ]

                            s_eu00 += ww * dd1[b_c, r2 + 1, c2 + 1]
                            s_eu01 += ww * dd1[b_c, r2,     c2 + 1]
                            s_eu10 += ww * dd1[b_c, r2 + 1, c2    ]
                            s_eu11 += ww * dd1[b_c, r2,     c2    ]

                            s_ed00 += ww * du1[b_c, r2 + 1, c2 + 1]
                            s_ed01 += ww * du1[b_c, r2,     c2 + 1]
                            s_ed10 += ww * du1[b_c, r2 + 1, c2    ]
                            s_ed11 += ww * du1[b_c, r2,     c2    ]

                        ra = 2 * a; rc = 2 * c
                        lu[b_c, g_i, ra, rc] = s_lu00; lu[b_c, g_i, ra, rc + 1] = s_lu01
                        lu[b_c, g_i, ra + 1, rc] = s_lu10; lu[b_c, g_i, ra + 1, rc + 1] = s_lu11
                        ld[b_c, g_i, ra, rc] = s_ld00; ld[b_c, g_i, ra, rc + 1] = s_ld01
                        ld[b_c, g_i, ra + 1, rc] = s_ld10; ld[b_c, g_i, ra + 1, rc + 1] = s_ld11
                        eu[b_c, g_i, ra, rc] = s_eu00; eu[b_c, g_i, ra, rc + 1] = s_eu01
                        eu[b_c, g_i, ra + 1, rc] = s_eu10; eu[b_c, g_i, ra + 1, rc + 1] = s_eu11
                        ed[b_c, g_i, ra, rc] = s_ed00; ed[b_c, g_i, ra, rc + 1] = s_ed01
                        ed[b_c, g_i, ra + 1, rc] = s_ed10; ed[b_c, g_i, ra + 1, rc + 1] = s_ed11

        one_late = np.zeros((chains, n_groups), dtype=np.complex128)
        one_early = np.zeros((chains, n_groups), dtype=np.complex128)
        for b_c in range(chains):
            for g_i in range(n_groups):
                tl = 0j; te = 0j
                for p in range(dim):
                    for q in range(dim):
                        tl += lu[b_c, g_i, p, q] * du2[b_c, q, p]
                        te += eu[b_c, g_i, p, q] * du1[b_c, q, p]
                one_late[b_c, g_i] = tl
                one_early[b_c, g_i] = te

        two_base = np.zeros((chains, n_groups, n_groups), dtype=np.complex128)
        for b_c in range(chains):
            gu_c = np.ascontiguousarray(gu[b_c])
            gd_c = np.ascontiguousarray(gd[b_c])
            hu_c = np.ascontiguousarray(hu[b_c])
            hd_c = np.ascontiguousarray(hd[b_c])
            for i in range(n_groups):
                lu_gu = lu[b_c, i] @ gu_c
                ld_gd = ld[b_c, i] @ gd_c
                for j in range(n_groups):
                    eu_hu = eu[b_c, j] @ hu_c
                    ed_hd = ed[b_c, j] @ hd_c
                    tr_u = 0j; tr_d = 0j
                    for p in range(dim):
                        for q in range(dim):
                            tr_u += lu_gu[p, q] * eu_hu[q, p]
                            tr_d += ld_gd[p, q] * ed_hd[q, p]
                    two_base[b_c, i, j] = one_late[b_c, i] * one_early[b_c, j] + tr_u + tr_d
        return one_early, one_late, two_base

    @_nb.njit(cache=True)
    def _antidiag_exchange_fast_nb(w_anti, rels_arr, gu, gd):
        chains = gu.shape[0]
        n_groups, n_s, n = w_anti.shape
        x_out = np.zeros((chains, n_groups, n_groups, n_s, n_s), dtype=np.complex128)
        gu_da = np.empty((4, n, n), dtype=np.complex128)
        gd_rev = np.empty((4, n, n), dtype=np.complex128)
        y_all = np.empty((n_groups, n, n), dtype=np.complex128)

        for b_c in range(chains):
            gu_b = gu[b_c]
            gd_b = gd[b_c]
            for a in range(n):
                a0 = 2 * a; a1 = a0 + 1
                b_rev = n - 1 - a
                for d in range(n):
                    d0 = 2 * d; d1 = d0 + 1
                    gu_da[0, d, a] = gu_b[a0, d1]
                    gu_da[1, d, a] = gu_b[a1, d1]
                    gu_da[2, d, a] = gu_b[a0, d0]
                    gu_da[3, d, a] = gu_b[a1, d0]
                    gd_rev[0, d, b_rev] = gd_b[a1, d0]
                    gd_rev[1, d, b_rev] = gd_b[a0, d0]
                    gd_rev[2, d, b_rev] = gd_b[a1, d1]
                    gd_rev[3, d, b_rev] = gd_b[a0, d1]

            for s1 in range(n_s):
                a_lo = max(0, s1 - n + 1)
                a_hi = min(n - 1, s1)
                off = n - 1 - s1
                for i in range(n_groups):
                    ki = rels_arr[i]
                    if ki <= s1 <= 2 * n - 2 - ki:
                        for c in range(n):
                            for d in range(n):
                                y_all[i, c, d] = 0.0 + 0.0j

                for c in range(n):
                    for d in range(n):
                        for a in range(a_lo, a_hi + 1):
                            ib = off + a
                            p_val = (
                                gu_da[0, d, a] * gd_rev[0, c, ib]
                                + gu_da[1, d, a] * gd_rev[1, c, ib]
                                + gu_da[2, d, a] * gd_rev[2, c, ib]
                                + gu_da[3, d, a] * gd_rev[3, c, ib]
                            )
                            for i in range(n_groups):
                                w1 = w_anti[i, s1, a]
                                if w1 != 0.0:
                                    y_all[i, c, d] += w1 * p_val

                for i in range(n_groups):
                    ki = rels_arr[i]
                    if not (ki <= s1 <= 2 * n - 2 - ki):
                        continue
                    for j in range(n_groups):
                        kj = rels_arr[j]
                        for s2 in range(kj, 2 * n - 1 - kj):
                            c_lo = max(0, s2 - n + 1)
                            c_hi = min(n - 1, s2)
                            tot = 0.0 + 0.0j
                            for c in range(c_lo, c_hi + 1):
                                tot += w_anti[j, s2, c] * y_all[i, c, s2 - c]
                            x_out[b_c, i, j, s1, s2] = tot
        return x_out

    @_nb.njit(cache=True)
    def _singlet_wick_sparse_nb(w_anti, rels_arr, du2, dd2, du1, dd1, gu, hu, gd, hd):
        oe, ol, two = _antidiag_direct_terms_nb(w_anti, rels_arr, du2, dd2, du1, dd1, gu, hu, gd, hd)
        xg = _antidiag_exchange_fast_nb(w_anti, rels_arr, gu, gd)
        hu_T = np.empty_like(hu)
        hd_T = np.empty_like(hd)
        for b_c in range(hu.shape[0]):
            hu_T[b_c] = hu[b_c].T
            hd_T[b_c] = hd[b_c].T
        xh = _antidiag_exchange_fast_nb(w_anti, rels_arr, hu_T, hd_T)
        chains, n_g, _, n_s, _ = xg.shape
        for b_c in range(chains):
            for i in range(n_g):
                for j in range(n_g):
                    ex = 0.0 + 0.0j
                    for s1 in range(n_s):
                        for s2 in range(n_s):
                            ex += xg[b_c, i, j, s1, s2] * xh[b_c, i, j, s1, s2]
                    two[b_c, i, j] += ex
        return oe, ol, two


def singlet_wick_fast_dense(n,density_late_up,density_early_up,particle_up,hole_up,*,relatives=None):
    """Dense reference spin-factorized singlet Wick contraction for validation."""
    from .operators import pair_modes,resolve_singlet_relatives
    from .stabilization import dual_green
    up=[np.asarray(x,complex) for x in (density_late_up,density_early_up,particle_up,hole_up)]
    if any(x.ndim!=3 or x.shape[-2:]!=(2*n,2*n) or x.shape!=up[0].shape or not np.isfinite(x).all() for x in up):raise ValueError('expected equal finite batched (2N,2N) matrices')
    du2,du1,gu,hu=up;eye=np.eye(2*n)
    dd2=eye-dual_green(du2);dd1=eye-dual_green(du1)
    gd=dual_green(hu);hd=dual_green(gu)
    choices=resolve_singlet_relatives(n,relatives)
    groups=[]
    for relative in choices:
        modes=[]
        for a in pair_modes(n,relative):
            k=np.zeros((2*n,2*n),complex)
            k[::2,1::2]=a;k[1::2,::2]=a
            modes.append(k)
        groups.append(np.stack(modes))
    transpose=lambda x:x.swapaxes(-1,-2)
    trace=lambda x:np.trace(x,axis1=-2,axis2=-1)
    late_u=[];late_d=[];early_u=[];early_d=[]
    one_early=np.empty((len(du1),len(groups)),complex);one_late=np.empty_like(one_early)
    for i,group in enumerate(groups):
        a=group[None,...];at=transpose(a);ah=transpose(a.conj())
        lu=np.sum(a.conj()@transpose(dd2)[:,None]@at,axis=1)
        ld=np.sum(ah@transpose(du2)[:,None]@a,axis=1)
        eu=np.sum(a.conj()@transpose(dd1)[:,None]@at,axis=1)
        ed=np.sum(ah@transpose(du1)[:,None]@a,axis=1)
        late_u.append(lu);late_d.append(ld);early_u.append(eu);early_d.append(ed)
        one_late[:,i]=trace(lu@du2)
        one_early[:,i]=trace(eu@du1)
    two=np.empty((len(du1),len(groups),len(groups)),complex)
    for i,late in enumerate(groups):
        xg=(transpose(gu)[:,None]@late[None]@gd[:,None]).reshape(len(gu),len(late),-1)
        xh=(hu[:,None]@late.conj()[None]@transpose(hd)[:,None]).reshape(len(gu),len(late),-1)
        for j,early in enumerate(groups):
            value=one_late[:,i]*one_early[:,j]
            value+=trace(late_u[i]@gu@early_u[j]@hu)
            value+=trace(late_d[i]@gd@early_d[j]@hd)
            bg=early.conj().reshape(len(early),-1).T
            bh=early.reshape(len(early),-1).T
            value+=np.sum((xg@bg)*(xh@bh),axis=(-2,-1))
            two[:,i,j]=value
    return {'relative':choices,'early_one_point':one_early,'late_one_point':one_late,'two_point':two,
            'status':'CONDITIONAL_ON_GREEN_INPUT_AND_DUALITY'}


def singlet_wick_fast(n,density_late_up,density_early_up,particle_up,hole_up,*,relatives=None,use_numba=True):
    """Exact spin-factorized antidiagonal sparse singlet Wick contraction.

    Inputs are batched up-spin (2N,2N) matrices from the common J-pseudo-unitary
    projector path with particle-hole paired trials. Exploits the exact
    antidiagonal support a+b=s of pair_modes(n, k) and cached unit-stride weights,
    agreeing with singlet_wick_fast_dense to machine precision.
    """
    if not (use_numba and _HAS_NUMBA):
        return singlet_wick_fast_dense(n,density_late_up,density_early_up,particle_up,hole_up,relatives=relatives)
    from .operators import pair_antidiagonal_table,resolve_singlet_relatives
    from .stabilization import dual_green
    up=[np.asarray(x,np.complex128) for x in (density_late_up,density_early_up,particle_up,hole_up)]
    if any(x.ndim!=3 or x.shape[-2:]!=(2*n,2*n) or x.shape!=up[0].shape or not np.isfinite(x).all() for x in up):raise ValueError('expected equal finite batched (2N,2N) matrices')
    du2,du1,gu,hu=[np.ascontiguousarray(x) for x in up]
    eye=np.eye(2*n,dtype=np.complex128)
    dd2=np.ascontiguousarray(eye-dual_green(du2))
    dd1=np.ascontiguousarray(eye-dual_green(du1))
    gd=np.ascontiguousarray(dual_green(hu))
    hd=np.ascontiguousarray(dual_green(gu))
    rel_key=resolve_singlet_relatives(n,relatives)
    choices,w_anti,rels_arr=pair_antidiagonal_table(n,rel_key)
    one_early,one_late,two=_singlet_wick_sparse_nb(w_anti,rels_arr,du2,dd2,du1,dd1,gu,hu,gd,hd)
    return {'relative':choices,'early_one_point':one_early,'late_one_point':one_late,'two_point':two,
            'status':'CONDITIONAL_ON_GREEN_INPUT_AND_DUALITY'}


def measure_spin_singlets(layers,pairs,*,consistency_tolerance=1e-10,_shared_greens=None,relatives=None,
                          measurement_backend=None):
    """Measure singlet pair modes using 2N spin blocks on reflected time pairs.

    Every endpoint one-point is retained separately. An endpoint reached by
    more than one pair must agree; no pair-dependent average is substituted.
    """
    from .model import trial_frames
    from .native.runtime import resolve_measurement
    from .operators import resolve_singlet_relatives
    from .stabilization import unequal_time_greens_qr_many,UnresolvedNumerics
    b=np.asarray(layers,complex)
    if b.ndim!=4 or b.shape[-1]!=b.shape[-2] or b.shape[-1]%2:raise ValueError('invalid batched layers')
    steps,chains,dim,_=b.shape;n=dim//2;pairs=tuple(tuple(x) for x in pairs)
    if not pairs or any(len(x)!=2 or not all(isinstance(t,int) for t in x) or not 0<=x[0]<=x[1]<=steps for x in pairs):raise ValueError('invalid time pairs')
    if len(set(pairs))!=len(pairs) or any((steps-j,steps-i) not in pairs for i,j in pairs):raise ValueError('pairs must be unique and reflection closed')
    rels=resolve_singlet_relatives(n,relatives)
    trial=np.broadcast_to(trial_frames(n)[0],(chains,dim,n)).copy()
    shared=_shared_greens if _shared_greens is not None else unequal_time_greens_qr_many(
        b,trial,pairs,measurement_backend=resolve_measurement(measurement_backend))
    if len(shared['pairs'])!=len(pairs):raise ValueError('shared Green pair count mismatch')
    times=tuple(sorted({t for pair in pairs for t in pair}));idx={t:i for i,t in enumerate(times)}
    width=len(rels);one=np.full((chains,len(times),width),np.nan+0j)
    two=np.empty((chains,len(pairs),width,width),complex)
    worst_condition=0.;worst_spread=0.
    for p,(t1,t2) in enumerate(pairs):
        g=shared['pairs'][p]
        worst_condition=max(worst_condition,g['diagnostics'].max_condition)
        worst_spread=max(worst_spread,g['diagnostics'].max_cut_logdet_spread)
        result=singlet_wick_fast(n,g['density_t2'],g['density_t1'],g['G_t2_t1'],g['H_t1_t2'],relatives=rels)
        for time,values in ((t1,result['early_one_point']),(t2,result['late_one_point'])):
            column=one[:,idx[time],:];seen=np.isfinite(column)
            if np.any(seen & (np.abs(column-values)>consistency_tolerance*np.maximum(1.,np.abs(values)))):
                raise UnresolvedNumerics('one-point differs between anchors')
            one[:,idx[time],:]=values
        two[:,p,:,:]=result['two_point']
    return {'unique_times':times,'pair_indices':tuple((idx[i],idx[j]) for i,j in pairs),
            'one_point':one,'two_point':two,'relative':rels,
            'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE',
            'max_condition':worst_condition,'max_cut_logdet_spread':worst_spread,
            'chain_max_condition':shared.get('chain_max_condition',np.full(chains,worst_condition)),
            'chain_max_cut_logdet_spread':shared.get('chain_max_cut_logdet_spread',np.full(chains,worst_spread))}


def spin_channels_m0(n,density_late_up,density_early_up,particle_up,hole_up):
    """M=0 vector/current and spin-raising tensor correlators in spin blocks.

    T uses Q_0^2 and dT uses Q_0 Q_1; no average over +/- spin or angular M
    is performed. One-point fields for non-diagonal spin operators vanish.
    Results are conditional on J-dual down-spin reconstruction.
    """
    from .operators import spherical_harmonic
    from .stabilization import dual_green
    d2=np.asarray(density_late_up,complex);d1=np.asarray(density_early_up,complex)
    gu=np.asarray(particle_up,complex);hu=np.asarray(hole_up,complex)
    if any(x.ndim!=3 or x.shape!=d2.shape or x.shape[-2:]!=(2*n,2*n) for x in (d2,d1,gu,hu)):raise ValueError('invalid spin-block shape')
    dd2=np.eye(2*n)-dual_green(d2);dd1=np.eye(2*n)-dual_green(d1)
    gd=dual_green(hu);hd=dual_green(gu);z=np.tile([1.,-1.],n)
    curves={};one_early={};one_late={}
    for name,ell,valley_z in (('phi_perp',0,True),('dphi',1,True),('ddphi',2,True),('current_J',1,False),('dJ',2,False)):
        if ell>=n:continue
        orbital=spherical_harmonic(n,ell,0);a=np.kron(orbital,np.diag([1.,-1.]) if valley_z else np.eye(2))
        curves[name]=np.trace(a@gu@a@hd,axis1=-2,axis2=-1)
        one_early[name]=one_late[name]=np.zeros(len(gu),complex)
    a=np.diag(z);ep=np.trace(a@d1,axis1=-2,axis2=-1)-np.trace(a@dd1,axis1=-2,axis2=-1)
    lp=np.trace(a@d2,axis1=-2,axis2=-1)-np.trace(a@dd2,axis1=-2,axis2=-1)
    curves['phi_para']=ep*lp+np.trace(a@gu@a@hu,axis1=-2,axis2=-1)+np.trace(a@gd@a@hd,axis1=-2,axis2=-1)
    one_early['phi_para']=ep;one_late['phi_para']=lp
    def tensor(ell):
        y=np.repeat(np.diag(spherical_harmonic(n,ell,0)).real,2)*z
        a=z;b=y
        operands=(a,b,a,b,gu,gu,hd,hd)
        expr=('i,k,p,r,cpi,crk,cip,ckr->c','i,k,p,r,cpi,crk,cir,ckp->c',
              'i,k,p,r,cpk,cri,cip,ckr->c','i,k,p,r,cpk,cri,cir,ckp->c')
        terms=[np.einsum(s,*operands,optimize='greedy') for s in expr]
        return terms[0]-terms[1]-terms[2]+terms[3]
    for name,ell in (('tensor_T',0),('dT',1)):
        if ell<n:
            curves[name]=tensor(ell);one_early[name]=one_late[name]=np.zeros(len(gu),complex)
    return {'two_point':curves,'early_one_point':one_early,'late_one_point':one_late,
            'normalization':'single spin-raising and M=0 component','status':'CONDITIONAL_ON_GREEN_INPUT_AND_DUALITY'}


@lru_cache(maxsize=64)
def _cached_multiplet_matrices(n):
    from .operators import spherical_harmonic
    vz = np.diag([1.0, -1.0])
    v0 = np.eye(2)
    one_body = []
    for name, ell, valley_z in (("phi_perp", 0, True), ("dphi", 1, True), ("ddphi", 2, True), ("current_J", 1, False), ("dJ", 2, False)):
        if ell >= n:
            continue
        mats = tuple(
            np.kron(spherical_harmonic(n, ell, m), vz if valley_z else v0)
            for m in range(-ell, ell + 1)
        )
        for mm in mats:
            mm.setflags(write=False)
        one_body.append((name, mats))
    a0 = np.kron(spherical_harmonic(n, 0, 0), vz)
    a0.setflags(write=False)
    tensors = []
    for name, ell in (("tensor_T", 0), ("dT", 1)):
        if ell >= n:
            continue
        mats = tuple(np.kron(spherical_harmonic(n, ell, m), vz) for m in range(-ell, ell + 1))
        for mm in mats:
            mm.setflags(write=False)
        tensors.append((name, mats))
    z_diag = np.diag(np.tile([1.0, -1.0], n))
    z_diag.setflags(write=False)
    return tuple(one_body), a0, tuple(tensors), z_diag


def _one_body_components(mats, particle_up, hole_down):
    return np.stack([
        np.trace(a.conj().T @ particle_up @ a @ hole_down, axis1=-2, axis2=-1)
        for a in mats
    ], axis=1)


def measure_spin_current(layers, pairs, *, measurement_backend=None):
    """Production spin-raising current, averaged over all three L=1 components."""
    from .model import trial_frames
    from .native.runtime import resolve_measurement
    from .stabilization import dual_green, unequal_time_greens_qr_many
    b = np.asarray(layers, dtype=complex)
    _, chains, dim, _ = b.shape
    n = dim // 2
    if n < 2:
        raise ValueError("L=1 current requires at least two orbitals")
    trial = np.broadcast_to(trial_frames(n)[0], (chains, dim, n)).copy()
    backend = resolve_measurement(measurement_backend)
    shared = unequal_time_greens_qr_many(b, trial, pairs, measurement_backend=backend)
    if backend == "cpp":
        from .native.spin import current
        values = current(n, shared["pairs"])
    else:
        mats = dict(_cached_multiplet_matrices(n)[0])["current_J"]
        particles = np.stack([item["G_t2_t1"] for item in shared["pairs"]], axis=1)
        components = _one_body_components(mats, particles, dual_green(particles))
        values = components.mean(axis=1)
    return {
        "current_J": values,
        "max_condition": shared["chain_max_condition"],
        "max_cut_logdet_spread": shared["chain_max_cut_logdet_spread"],
        "dd_promoted_chains": shared["dd_promoted_chains"],
    }


def spin_channels_multiplet(n,density_late_up,density_early_up,particle_up,hole_up,*,measurement_backend=None):
    """M-averaged spin-raising channels, with separately retained components.

    Late insertion is the Hermitian adjoint of the early operator. Tensor T
    uses Q_00 Q_lm; all components are averaged with equal fixed weights.
    """
    from .native.runtime import resolve_measurement
    from .stabilization import dual_green
    d2=np.asarray(density_late_up,complex);d1=np.asarray(density_early_up,complex)
    gu=np.asarray(particle_up,complex);hu=np.asarray(hole_up,complex)
    if any(x.ndim!=3 or x.shape!=d2.shape or x.shape[-2:]!=(2*n,2*n) for x in (d2,d1,gu,hu)):raise ValueError('invalid spin-block shape')
    if resolve_measurement(measurement_backend, supported=n >= 2) == "cpp":
        from .native.spin import multiplets
        rows,_=multiplets(n,[dict(density_t2=d2,density_t1=d1,G_t2_t1=gu,H_t1_t2=hu)])
        return rows[0]
    hd=dual_green(gu);trace=lambda a:np.trace(a,axis1=-2,axis2=-1)
    one_body,a0,tensors,z_diag=_cached_multiplet_matrices(n)
    curves={};early={};late={};components={}
    for name,mats in one_body:
        components[name]=_one_body_components(mats, gu, hd);curves[name]=np.mean(components[name],axis=1)
        early[name]=late[name]=np.zeros(len(gu),complex)
    dd2=np.eye(2*n)-dual_green(d2);dd1=np.eye(2*n)-dual_green(d1)
    gd=dual_green(hu)
    ep=trace(z_diag@d1)-trace(z_diag@dd1);lp=trace(z_diag@d2)-trace(z_diag@dd2)
    curves['phi_para']=ep*lp+trace(z_diag@gu@z_diag@hu)+trace(z_diag@gd@z_diag@hd)
    components['phi_para']=curves['phi_para'][:,None];early['phi_para']=ep;late['phi_para']=lp
    ag=a0.conj().T@gu;ah=a0@hd;tr_ag_ah=trace(ag@ah)
    for name,mats in tensors:
        vals=[]
        for b in mats:
            bg=b.conj().T@gu;bh=b@hd
            vals.append(tr_ag_ah*trace(bg@bh)+trace(ag@bh)*trace(bg@ah)
                        -trace(ag@ah@bg@bh)-trace(ag@bh@bg@ah))
        components[name]=np.stack(vals,axis=1);curves[name]=np.mean(components[name],axis=1)
        early[name]=late[name]=np.zeros(len(gu),complex)
    return {'two_point':curves,'early_one_point':early,'late_one_point':late,'components':components,
            'normalization':'equal M average; one spin-raising component','status':'CONDITIONAL_ON_GREEN_INPUT_AND_DUALITY'}


if _HAS_NUMBA:
    @_nb.njit(cache=True)
    def _equal_time_energy_nb(w0_anti, u, d, g):
        chains = u.shape[0]
        n_s, n = w0_anti.shape
        out = np.zeros(chains, dtype=np.complex128)
        # 4 spin-valley subblocks: f=0->(u,0), f=1->(u,1), f=2->(d,0), f=3->(d,1)
        # sub(f, h) is nonzero iff f//2 == h//2
        for b_c in range(chains):
            ub = u[b_c]
            db = d[b_c]
            e_tot = 0.0 + 0.0j
            for s in range(n_s):
                a_lo = max(0, s - n + 1)
                a_hi = min(n - 1, s)
                # Compute C(f1,f2; f3,f4) for needed flavor pairs on mode s
                # Same-spin pairs: (0,1) and (2,3)
                # Cross-spin pairs: (0,2), (0,3), (1,2), (1,3)
                # Notice contraction(a, a, (f1,f2), (f3,f4)) = (sum_{a,c} w(a)w(c) sub(f3,f1)[c,a] sub(f4,f2)[s-c,s-a]) - (f3<->f4)
                # Better yet: since sub(f3,f1) requires same spin, for cross-spin (f1 in 0..1, f2 in 2..3) and (f3 in 0..1, f4 in 2..3),
                # sub(f4, f1) == 0 and sub(f3, f2) == 0! Only direct term survives!
                # Let M_{f3, f1} = sum_a w(a) * ... wait: Mode matrix A has entries at (a, b=s-a)!
                # contraction: sum_{a,b,c,d} A_{a,b} A_{c,d} [ sub(f3,f1)[c,a]*sub(f4,f2)[d,b] - sub(f4,f1)[c,a]*sub(f3,f2)[d,b] ]
                # With b = s-a, d = s-c!
                c_01_01 = 0j; c_23_23 = 0j
                c_02_02 = 0j; c_03_03 = 0j; c_12_12 = 0j; c_13_13 = 0j
                c_03_12 = 0j; c_12_03 = 0j
                for a in range(a_lo, a_hi + 1):
                    wa = w0_anti[s, a]
                    b = s - a
                    ua0 = 2 * a; ua1 = ua0 + 1
                    ub0 = 2 * b; ub1 = ub0 + 1
                    for c in range(a_lo, a_hi + 1):
                        ww = wa * w0_anti[s, c]
                        d_i = s - c
                        uc0 = 2 * c; uc1 = uc0 + 1
                        ud0 = 2 * d_i; ud1 = ud0 + 1
                        # Same-spin up (0, 1)
                        c_01_01 += ww * (ub[uc0, ua0] * ub[ud1, ub1] - ub[uc1, ua0] * ub[ud0, ub1])
                        # Same-spin down (2, 3)
                        c_23_23 += ww * (db[uc0, ua0] * db[ud1, ub1] - db[uc1, ua0] * db[ud0, ub1])
                        # Cross-spin (exchange vanishes identically because spin blocks don't mix!)
                        c_02_02 += ww * (ub[uc0, ua0] * db[ud0, ub0])
                        c_03_03 += ww * (ub[uc0, ua0] * db[ud1, ub1])
                        c_12_12 += ww * (ub[uc1, ua1] * db[ud0, ub0])
                        c_13_13 += ww * (ub[uc1, ua1] * db[ud1, ub1])
                        c_03_12 += ww * (ub[uc1, ua0] * db[ud0, ub1])
                        c_12_03 += ww * (ub[uc0, ua1] * db[ud1, ub0])
                den_s = 2.0 * (c_01_01 + c_02_02 + c_03_03 + c_12_12 + c_13_13 + c_23_23)
                pair_s = c_03_03 + c_03_12 + c_12_03 + c_12_12
                e_tot += den_s - g * pair_s
            out[b_c] = e_tot
        return out


def equal_time_spin_blocks(up,down,n,g,*,lmax=2):
    """Energy and vector structure factors from independent 2N spin blocks."""
    from itertools import combinations
    from .operators import pair_antidiagonal_table,pair_modes,spherical_harmonic
    u=np.asarray(up,complex);d=np.asarray(down,complex)
    if u.ndim!=3 or u.shape!=d.shape or u.shape[-2:]!=(2*n,2*n) or not 0<=g<=4:raise ValueError('invalid spin blocks or coupling')
    if _HAS_NUMBA:
        _,w0,_=pair_antidiagonal_table(n,(0,))
        energy=_equal_time_energy_nb(w0[0],np.ascontiguousarray(u),np.ascontiguousarray(d),float(g))
    else:
        def sub(f,h):
            if f//2!=h//2:return np.zeros((len(u),n,n),complex)
            block=u if f//2==0 else d
            return block[:,f%2::2,h%2::2]
        def contraction(a,b,fa,fb):
            f1,f2=fa;f3,f4=fb
            return (np.einsum('ab,cd,...ca,...db->...',a.conj(),b,sub(f3,f1),sub(f4,f2),optimize=True)
                   -np.einsum('ab,cd,...da,...cb->...',a.conj(),b,sub(f4,f1),sub(f3,f2),optimize=True))
        energy=np.zeros(len(u),complex)
        for a in pair_modes(n,0):
            for f in combinations(range(4),2):energy+=2*contraction(a,a,f,f)
            for f in ((0,3),(1,2)):
                for h in ((0,3),(1,2)):energy-=g*contraction(a,a,f,h)
    trace=lambda x:np.trace(x,axis1=-2,axis2=-1)
    sl=[];eye=np.eye(2*n);vz=np.diag([1.,-1.])
    for ell in range(min(lmax,n-1)+1):
        val=np.zeros(len(u),complex)
        for m in range(-ell,ell+1):
            a=np.kron(spherical_harmonic(n,ell,m),vz);ad=a.conj().T
            v1=trace(a@u)-trace(a@d);v2=trace(ad@u)-trace(ad@d)
            val+=v2*v1+trace(ad@(eye-u)@a@u)+trace(ad@(eye-d)@a@d)
        sl.append(val/((2*ell+1)*n*n))
    return {'energy':energy,'m2':sl[0],'S_L':sl}


def measure_spin_all(layers,pairs,g,*,include_equal_time=True,relatives=None,measurement_backend=None):
    """M-averaged vector/current/tensor channels and singlets in 2N blocks."""
    from .model import trial_frames
    from .native.runtime import resolve_measurement
    from .stabilization import unequal_time_greens_qr_many,dual_green
    b=np.asarray(layers,complex);steps,chains,dim,_=b.shape;n=dim//2
    trial=np.broadcast_to(trial_frames(n)[0],(chains,dim,n)).copy()
    backend=resolve_measurement(measurement_backend, supported=n >= 2)
    shared=unequal_time_greens_qr_many(b,trial,pairs,measurement_backend=backend)
    singlet=measure_spin_singlets(b,pairs,_shared_greens=shared,relatives=relatives,measurement_backend=backend)
    diagnostics={}
    if backend == "cpp":
        from .native.spin import multiplets
        channels,guard=multiplets(n,shared["pairs"])
        diagnostics=dict(tensor_guard=guard,tensor_refinements=guard["refined"])
    else:
        keys=('density_t2','density_t1','G_t2_t1','H_t1_t2')
        channels=[spin_channels_multiplet(n,*(item[k] for k in keys),measurement_backend=backend)
                  for item in shared['pairs']]
    equal=None
    if include_equal_time:
        up=shared['density'][steps//2];down=np.eye(dim)-dual_green(up)
        equal=equal_time_spin_blocks(up,down,n,g);equal['time']=steps//2
    return {'singlet':singlet,'spin_channels':channels,'equal_time':equal,**diagnostics,
            'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE',
            'scope':'M-averaged spectroscopy; one spin-raising component; equal-time 2N spin blocks'}


def _connected(two,one,late_one,weights,pairs,indices):
    w=weights[indices];a=one[indices];a_late=late_one[indices];v=two[indices];total=w.sum()
    if np.any(w<=0) or not np.isfinite(total) or total<=0:raise ValueError('positive finite chain weights required')
    denom=total**2-np.dot(w,w)
    if denom<=0:raise ValueError('need at least two active chains')
    result=[]
    for p,(early,late) in enumerate(pairs):
        latev=a_late[:,late,:];earlyv=a[:,early,:]
        cross=(np.outer(latev.sum(axis=0),earlyv.sum(axis=0))-np.einsum('ci,cj->ij',latev,earlyv))/denom
        result.append(v[:,p].sum(axis=0)/total-cross)
    return np.asarray(result)


def connected_whole_chain(two_numerator,one_numerator,weights,pairs,*,late_one_numerator=None,deterministic_weights=False):
    """Per-pair, per-time 1pt subtraction with whole-chain LOO.

    two_numerator: (chain,pair,late_op,early_op), one_numerator:
    (chain,time,op), weights: (chain,). All are *unnormalized* chain sums.
    late_one_numerator permits distinct adjoint/late operators; omitting it
    asserts the same endpoint operator and does not infer complex conjugation.
    For deterministic weights, chain normalized means must themselves be
    unbiased and independent for the cross-chain product to be unbiased.
    Random-weight ratios are explicitly not called unbiased.
    """
    two=np.asarray(two_numerator);one=np.asarray(one_numerator);late_one=one if late_one_numerator is None else np.asarray(late_one_numerator);w=np.asarray(weights,float);pairs=tuple(tuple(p) for p in pairs)
    if len(w)<3 or two.ndim!=4 or one.ndim!=3 or len(two)!=len(w) or len(one)!=len(w) or two.shape[1]!=len(pairs) or two.shape[2:]!=(one.shape[2],one.shape[2]):raise ValueError('incompatible chain accumulator shapes')
    if late_one.shape!=one.shape or not np.isfinite(two).all() or not np.isfinite(one).all() or not np.isfinite(late_one).all() or not np.isfinite(w).all():raise ValueError('nonfinite or mismatched accumulator')
    if any(len(p)!=2 or not 0<=p[0]<one.shape[1] or not 0<=p[1]<one.shape[1] for p in pairs):raise ValueError('invalid pair')
    ids=np.arange(len(w));full=_connected(two,one,late_one,w,pairs,ids)
    loo=np.stack([_connected(two,one,late_one,w,pairs,ids[ids!=i]) for i in ids])
    mean=loo.mean(axis=0);se=np.sqrt((len(w)-1)/len(w)*np.sum(np.abs(loo-mean)**2,axis=0))
    return {'connected':full,'loo':loo,'se':se,
            'vev_mode':'cross_chain_deterministic_weights' if deterministic_weights else 'cross_chain_random_weight_ratio',
            'unbiasedness':'conditional_on_independent_unbiased_chain_means' if deterministic_weights else 'not_claimed'}


def measure_bilinears(layers,pairs,early_operators,*,late_operators=None):
    """Multi-anchor 1pt/2pt for physical four-flavor bilinears on fixed paths.

    Input layers are spin-block propagators `(time,chain,2N,2N)` shared by
    the physical spins. Pair list must be reflection closed. Returns endpoint
    arrays at every unique insertion time, indexed by `unique_times`; late and
    early operators are recorded separately. Long-path status is unresolved.
    """
    from .stabilization import stabilized_cut_greens,unequal_time_greens_qr
    b=np.asarray(layers,complex)
    if b.ndim!=4 or b.shape[-1]!=b.shape[-2] or b.shape[-1]%2:raise ValueError('invalid layer shape')
    steps,chains,dim,_=b.shape;n=dim//2;full_dim=4*n
    pairs=tuple(tuple(x) for x in pairs)
    if not pairs or any(len(x)!=2 or not all(isinstance(z,int) for z in x) or not 0<=x[0]<=x[1]<=steps for x in pairs):raise ValueError('invalid time pairs')
    if len(set(pairs))!=len(pairs) or any((steps-j,steps-i) not in pairs for i,j in pairs):raise ValueError('pairs must be unique and time-reflection closed')
    early=tuple(np.asarray(x,complex) for x in early_operators)
    late=tuple(x.conj().T for x in early) if late_operators is None else tuple(np.asarray(x,complex) for x in late_operators)
    if not early or len(early)!=len(late) or any(x.shape!=(full_dim,full_dim) for x in early+late):raise ValueError('invalid bilinear operators')
    up=[4*i+j for i in range(n) for j in (0,1)];down=[4*i+j for i in range(n) for j in (2,3)]
    full=np.zeros((steps,chains,full_dim,full_dim),complex)
    full[:,:,np.array(up)[:,None],np.array(up)[None,:]]=b
    full[:,:,np.array(down)[:,None],np.array(down)[None,:]]=b
    occupied=[4*i+f for i in range(n) for f in (0,3)]
    trial=np.broadcast_to(np.eye(full_dim,dtype=complex)[:,occupied],(chains,full_dim,2*n)).copy()
    density,diag=stabilized_cut_greens(full,trial)
    times=tuple(sorted({x for pair in pairs for x in pair}));lookup={x:i for i,x in enumerate(times)}
    one=np.empty((chains,len(times),len(early)),complex);one_late=np.empty_like(one)
    for t in times:
        for k,(a,c) in enumerate(zip(early,late)):
            one[:,lookup[t],k]=bilinear_one_point(a,density[t]);one_late[:,lookup[t],k]=bilinear_one_point(c,density[t])
    two=np.empty((chains,len(pairs),len(late),len(early)),complex)
    for k,(t1,t2) in enumerate(pairs):
        greens=unequal_time_greens_qr(full,trial,t1,t2)
        for i,a in enumerate(late):
            for j,c in enumerate(early):
                two[:,k,i,j]=bilinear_two_point(a,c,greens['density_t2'],greens['density_t1'],greens['G_t2_t1'],greens['H_t1_t2'])
    return {'unique_times':times,'pair_indices':tuple((lookup[i],lookup[j]) for i,j in pairs),
            'early_one_point':one,'late_one_point':one_late,'two_point':two,
            'status':diag.status}
