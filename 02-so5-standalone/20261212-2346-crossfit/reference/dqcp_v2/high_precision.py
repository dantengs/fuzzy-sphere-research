"""Independent Decimal fixed-path diagnostics, not a formal error certificate.

The inputs are the already-computed binary64 layers. Direct Decimal products
and Gaussian elimination recompute overlaps and Green functions without the
binary64 QR/triangular code. Comparing two precisions detects some, but not
all, Decimal roundoff failures. Reports are empirical, never rigorous bounds.
"""
from decimal import Decimal, localcontext
from functools import lru_cache
from math import comb
import numpy as np
from . import stabilization


def _zero():return (Decimal(0),Decimal(0))
def _one():return (Decimal(1),Decimal(0))
def _add(a,b):return (a[0]+b[0],a[1]+b[1])
def _sub(a,b):return (a[0]-b[0],a[1]-b[1])
def _mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def _div(a,b):
    den=b[0]*b[0]+b[1]*b[1]
    if den==0:raise ArithmeticError('singular Decimal pivot')
    return ((a[0]*b[0]+a[1]*b[1])/den,(a[1]*b[0]-a[0]*b[1])/den)
def _abs2(a):return a[0]*a[0]+a[1]*a[1]
def _adjoint(a):return [[(a[j][i][0],-a[j][i][1]) for j in range(len(a))] for i in range(len(a[0]))]
def _eye(n):return [[_one() if i==j else _zero() for j in range(n)] for i in range(n)]
def _array(x):
    return [[(Decimal.from_float(float(z.real)),Decimal.from_float(float(z.imag))) for z in row] for row in np.asarray(x,complex)]


def _matmul(a,b):
    if len(a[0])!=len(b):raise ValueError('matrix dimension mismatch')
    out=[[_zero() for _ in range(len(b[0]))] for _ in range(len(a))]
    for i in range(len(a)):
        for k in range(len(b)):
            if a[i][k]==_zero():continue
            for j in range(len(b[0])):
                if b[k][j]!=_zero():out[i][j]=_add(out[i][j],_mul(a[i][k],b[k][j]))
    return out


def _inverse_and_logabs(a):
    n=len(a);m=[row.copy()+eye for row,eye in zip(a,_eye(n))];logabs=Decimal(0)
    for k in range(n):
        pivot=max(range(k,n),key=lambda i:_abs2(m[i][k]))
        if _abs2(m[pivot][k])==0:raise ArithmeticError('singular Decimal overlap')
        m[k],m[pivot]=m[pivot],m[k]
        divisor=m[k][k];logabs+=_abs2(divisor).ln()/2
        m[k]=[_div(z,divisor) for z in m[k]]
        for i in range(n):
            if i==k:continue
            factor=m[i][k]
            if factor!=_zero():m[i]=[_sub(x,_mul(factor,y)) for x,y in zip(m[i],m[k])]
    return [row[n:] for row in m],logabs


def _eval(layers,trial,t1,t2,precision):
    with localcontext() as ctx:
        ctx.prec=precision
        mats=[_array(b) for b in layers];t=_array(trial);r=t;l=t;u=_eye(len(t))
        for b in mats[:t1]:r=_matmul(b,r)
        for b in reversed(mats[t2:]):l=_matmul(_adjoint(b),l)
        for b in mats[t1:t2]:u=_matmul(b,u)
        left=_adjoint(l);overlap=_matmul(_matmul(left,u),r)
        inverse,logabs=_inverse_and_logabs(overlap)
        hole=_matmul(_matmul(r,inverse),left);d1=_matmul(hole,u);d2=_matmul(u,hole)
        temp=_matmul(d2,u)
        green=[[_sub(u[i][j],temp[i][j]) for j in range(len(u))] for i in range(len(u))]
        return {'G_t2_t1':green,'H_t1_t2':hole,'density_t1':d1,
                'density_t2':d2,'log_weight':2*logabs}


def decimal_check(layers,trial,t1,t2,*,precision=50,tolerance=1e-10,max_condition=1e10):
    """Empirically compare QR and Decimal calculations for one chain.

    Also compare 50 and 70 digit runs. Neither their difference nor agreement
    is a mathematically rigorous error bound; verification covers only this
    input path and these endpoints, not a whole Markov chain or all cuts.
    """
    b=np.asarray(layers,complex);t=np.asarray(trial,complex)
    if b.ndim!=3 or t.ndim!=2 or b.shape[1:]!=(t.shape[0],t.shape[0]) or not 0<=t1<=t2<=len(b):raise ValueError('invalid single-chain path')
    if not np.isfinite(b).all() or not np.isfinite(t).all() or precision<30 or tolerance<=0:raise ValueError('invalid numeric inputs')
    try:
        qr=stabilization.unequal_time_greens_qr(b[:,None],t[None],t1,t2,max_condition=max_condition)
        _,diag=stabilization.stabilized_cut_greens(b[:,None],t[None],max_condition=max_condition)
        frames,volume,_=stabilization.qr_transport(b[:,None],t[None],max_condition=max_condition)
        overlap=t.conj().T@frames[-1,0]
        qr_log=float(2*(volume[0]+np.linalg.slogdet(overlap)[1]))
        d50=_eval(b,t,t1,t2,precision);d70=_eval(b,t,t1,t2,precision+20)
    except (ArithmeticError,ValueError,np.linalg.LinAlgError) as exc:
        return {'status':'UNRESOLVED_HIGH_PREC','reason':str(exc)}
    keys=('G_t2_t1','H_t1_t2','density_t1','density_t2')
    with localcontext() as ctx:
        ctx.prec=precision+30
        errors={}
        precision_delta={}
        for k in keys:
            observed=qr[k][0]
            errors[k]=float(max(abs(Decimal.from_float(float(observed[i,j].real))-d70[k][i][j][0])+
                                abs(Decimal.from_float(float(observed[i,j].imag))-d70[k][i][j][1])
                                for i in range(len(observed)) for j in range(len(observed))))
            precision_delta[k]=float(max(abs(d50[k][i][j][0]-d70[k][i][j][0])+abs(d50[k][i][j][1]-d70[k][i][j][1])
                                         for i in range(len(observed)) for j in range(len(observed))))
        errors['log_weight']=float(abs(Decimal.from_float(qr_log)-d70['log_weight']))
        precision_delta['log_weight']=float(abs(d50['log_weight']-d70['log_weight']))
    passed=(max(errors.values())<tolerance and max(precision_delta.values())<tolerance and diag.max_cut_logdet_spread<tolerance and diag.max_condition<max_condition)
    return {'status':'EMPIRICALLY_VERIFIED_HIGH_PREC' if passed else 'UNRESOLVED_HIGH_PREC',
            'precision_digits':precision,'comparison_digits':precision+20,'max_abs_discrepancy':errors,
            'precision_difference':precision_delta,'max_condition':diag.max_condition,
            'max_cut_logdet_spread':diag.max_cut_logdet_spread,
            'scope':'one supplied binary64 path and selected endpoints; empirical, not an error upper bound'}


def check_worst_chains(layers,trial,t1,t2,*,precision=50,tolerance=1e-10,max_condition=1e10):
    """Inspect every chain's QR diagnostics, then check worst unique paths.

    This selection uses maximum QR overlap condition and cross-cut log-volume
    spread. A chain which fails diagnostics is retained as unresolved rather
    than silently omitted. The sampled high-precision agreement is empirical,
    not a numerical certificate for every chain or every endpoint.
    """
    b=np.asarray(layers,complex);t=np.asarray(trial,complex)
    if b.ndim!=4 or t.ndim!=3 or b.shape[1]!=len(t):raise ValueError('invalid batched inputs')
    diagnostics=[];failed=[]
    for i in range(len(t)):
        try:
            _,d=stabilization.stabilized_cut_greens(b[:,i:i+1],t[i:i+1],max_condition=max_condition)
            diagnostics.append((i,d.max_condition,d.max_cut_logdet_spread))
        except (ArithmeticError,ValueError,np.linalg.LinAlgError) as exc:
            failed.append({'chain_index':i,'reason':str(exc)})
    selected=[]
    if diagnostics:
        selected=sorted({max(diagnostics,key=lambda v:v[1])[0],max(diagnostics,key=lambda v:v[2])[0]})
    checks=[{'chain_index':i,'result':decimal_check(b[:,i],t[i],t1,t2,precision=precision,
                                                     tolerance=tolerance,max_condition=max_condition)} for i in selected]
    ok=bool(checks) and not failed and all(c['result']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for c in checks)
    return {'status':'EMPIRICALLY_VERIFIED_HIGH_PREC' if ok else 'UNRESOLVED_HIGH_PREC',
            'checked':checks,'diagnostic_failures':failed,'chain_count':len(t),
            'scope':'all-chain QR diagnostics and selected worst-path empirical spot checks only'}


def bridge_decimal_check(layers,trial,*,bridge_weight=.25,theta0=.9,geometry='orbital_rotating',precision=50,tolerance=1e-10):
    """Recompute bare and bridge log determinants at two Decimal precisions.

    The unitary and layer products at the insertion are supplied binary64
    matrices. This is a selected-path numerical comparison, not a bound on
    bridge construction, accumulated error, or the entire Markov chain.
    """
    from .sampler import bridge_log_weights,unitary_bridges
    b=np.asarray(layers,complex);t=np.asarray(trial,complex)
    if b.ndim!=3 or t.ndim!=2 or len(b)<2 or precision<30 or bridge_weight<=0:raise ValueError('invalid bridge check inputs')
    try:
        qr=bridge_log_weights(b[:,None],t[None],bridge_weight=bridge_weight,theta0=theta0,geometry=geometry)
        rotations=(None,*unitary_bridges(t.shape[0]//2,theta0,geometry=geometry));values=[]
        def direct(mats,digits):
            with localcontext() as ctx:
                ctx.prec=digits;trial_d=_array(t);r=trial_d
                for a in mats:r=_matmul(_array(a),r)
                _,logabs=_inverse_and_logabs(_matmul(_adjoint(trial_d),r))
                return 2*logabs
        for u in rotations:
            mats=b.copy()
            if u is not None:mats[len(b)//2-1]=u@mats[len(b)//2-1]
            values.append((direct(mats,precision),direct(mats,precision+20)))
        with localcontext() as ctx:
            ctx.prec=precision+30
            discrepancies=[float(abs(Decimal.from_float(float(qr['log_components'][i,0]))-v[1])) for i,v in enumerate(values)]
            convergence=[float(abs(v[0]-v[1])) for v in values]
        ok=max(discrepancies)<tolerance and max(convergence)<tolerance
        return {'status':'EMPIRICALLY_VERIFIED_HIGH_PREC' if ok else 'UNRESOLVED_HIGH_PREC',
                'log_component_discrepancy':discrepancies,'precision_difference':convergence,
                'precision_digits':precision,'scope':'one supplied binary64 path and inserted binary64 bridge; empirical, not a rigorous bound'}
    except (ArithmeticError,ValueError,np.linalg.LinAlgError) as e:
        return {'status':'UNRESOLVED_HIGH_PREC','reason':str(e)}


@lru_cache(maxsize=32)
def _mpmath_lll_quadrature(n, dps):
    import mpmath as mp
    from .model import _check_n
    n = _check_n(n)
    n_theta = n
    n_phi = max(1, 2 * n - 1)
    z_init, _ = np.polynomial.legendre.leggauss(n_theta)
    with mp.workdps(dps + 15):
        z_mp = []
        w_mp = []
        for z0 in z_init:
            z = mp.mpf(float(z0))
            for _ in range(6):
                pn = mp.legendre(n_theta, z)
                pnm1 = mp.legendre(n_theta - 1, z)
                dpn = n_theta * (pnm1 - z * pn) / (1 - z * z)
                z = z - pn / dpn
            pn = mp.legendre(n_theta, z)
            pnm1 = mp.legendre(n_theta - 1, z)
            dpn = n_theta * (pnm1 - z * pn) / (1 - z * z)
            w = mp.mpf(2) / ((1 - z * z) * dpn * dpn)
            z_mp.append(z)
            w_mp.append(w)

        two_pi = 2 * mp.pi
        phis = [two_pi * k / n_phi for k in range(n_phi)]
        s = mp.mpf(n - 1) / 2
        binom_sqrt = [mp.sqrt(mp.mpf(comb(n - 1, a))) for a in range(n)]
        u_hat = []
        rho = []
        for zr, wr in zip(z_mp, w_mp):
            t = (1 + zr) / 2
            omt = (1 - zr) / 2
            ch = mp.sqrt(max(mp.mpf(0), t))
            sh = mp.sqrt(max(mp.mpf(0), omt))
            w_tot = wr * (two_pi / n_phi)
            rq = mp.sqrt((2 * n - 1) * w_tot / (4 * mp.pi))
            mags = [binom_sqrt[a] * (ch ** (n - 1 - a)) * (sh ** a) for a in range(n)]
            for pk in phis:
                row = [mags[a] * mp.expj(pk * (mp.mpf(a) - s)) for a in range(n)]
                u_hat.append(row)
                rho.append(rq)
        return u_hat, rho


@lru_cache(maxsize=32)
def _mpmath_orbital_bands(n, dps):
    """High-precision F_d factors aligned with binary64 model.orbital_bands(n) basis."""
    import mpmath as mp
    from .model import _check_n, orbital_bands
    n = _check_n(n)
    f64_bands = orbital_bands(n)
    with mp.workdps(dps + 15):
        out = []
        for d in range(n):
            width = n - d
            c = mp.matrix(width, width)
            for i in range(width):
                for j in range(width):
                    c[i, j] = mp.sqrt(
                        mp.mpf(comb(n - 1, i + d) * comb(n - 1, j))
                        / mp.mpf(comb(2 * n - 2, i + d + j))
                    )
            k_mat = mp.matrix(width, width)
            for i in range(width):
                for j in range(width):
                    k_mat[i, j] = c[i, j] * c[j, i]
            # Project f64 eigenvectors of K_d and refine via high-prec symmetric eigensolver
            evals, evecs = mp.eigsy(k_mat)
            # Align each mpmath eigenvector column with np.linalg.eigh basis in f64_bands[d]
            # Recall f64_bands[d][r, :] = sqrt(lam_r) * v_f64[:, r]
            f_ref = f64_bands[d]
            factor = mp.matrix(width, width)
            used = [False] * width
            for r in range(width):
                ref_norm = float(np.linalg.norm(f_ref[r]))
                # Find matching eigenvalue index
                best_k = min(
                    (k for k in range(width) if not used[k]),
                    key=lambda k: abs(float(mp.sqrt(max(mp.mpf(0), evals[k]))) - ref_norm),
                )
                used[best_k] = True
                lam_k = max(mp.mpf(0), evals[best_k])
                if lam_k == 0:
                    continue
                vk = [evecs[i, best_k] for i in range(width)]
                dot = sum(float(vk[i]) * float(f_ref[r, i]) for i in range(width))
                sgn = mp.mpf(-1 if dot < 0 else 1)
                scale = sgn * mp.sqrt(lam_k)
                for j in range(width):
                    factor[r, j] = scale * vk[j]
            out.append(factor)
        return tuple(out)


def mpmath_layers_from_fields(fields_single, propagator_obj, dps=70):
    """Construct exact dps-digit slice propagators directly from raw binary64 fields xi."""
    import mpmath as mp
    from .propagator import QuadratureStrang2, Strang2Sym
    f_arr = np.asarray(fields_single, dtype=np.float64)
    if f_arr.ndim != 2 or f_arr.shape[1] != propagator_obj.n_fields:
        raise ValueError("fields_single must have shape (slices, n_fields)")
    n = propagator_obj.n
    dim = 2 * n
    with mp.workdps(dps + 10):
        g_mp = mp.mpf(float(propagator_obj.g))
        dt_mp = mp.mpf(float(propagator_obj.dt))
        couplings = [1 - g_mp / 4, -g_mp / 4, -g_mp / 4, g_mp / 4]

        if isinstance(propagator_obj, QuadratureStrang2):
            u_hat, rho = _mpmath_lll_quadrature(n, dps)
            u_hat_c = [[mp.conj(v) for v in uq] for uq in u_hat]
            idx_even = [2 * a for a in range(n)]
            idx_odd = [2 * a + 1 for a in range(n)]
            m_pts = len(rho)
            act = propagator_obj.active_channels
            act_rev = act[::-1]
            half_dt = dt_mp / 2
            s_c = {
                c: (mp.sqrt(2 * half_dt * couplings[c]) if c in (0, 3) else mp.sqrt(-2 * half_dt * couplings[c]))
                for c in act
            }
            zero_mp = mp.mpf(0)
            one_mp = mp.mpf(1)
            j_mp = mp.mpc(0, 1)
            layers_mp = []
            for s_idx in range(len(f_arr)):
                row_x = f_arr[s_idx]
                L_rows = [[one_mp if r == c_i else zero_mp for c_i in range(dim)] for r in range(dim)]
                pos = 0
                for visit in range(2 * m_pts):
                    q = visit if visit < m_pts else (2 * m_pts - 1 - visit)
                    ch_seq = act if visit < m_pts else act_rev
                    rq = rho[q]
                    m00, m01, m10, m11 = one_mp, zero_mp, zero_mp, one_mp
                    for c in ch_seq:
                        val = s_c[c] * rq * mp.mpf(float(row_x[pos]))
                        pos += 1
                        if c == 0:
                            e = mp.expj(val)
                            m00, m01, m10, m11 = m00 * e, m01 * e, m10 * e, m11 * e
                        elif c == 3:
                            ep = mp.expj(val)
                            em = mp.conj(ep)
                            m00, m01, m10, m11 = m00 * ep, m01 * em, m10 * ep, m11 * em
                        elif c == 1:
                            ch = mp.cosh(val); sh = mp.sinh(val)
                            m00, m01, m10, m11 = (
                                m00 * ch + m01 * sh, m00 * sh + m01 * ch,
                                m10 * ch + m11 * sh, m10 * sh + m11 * ch,
                            )
                        else:
                            ch = mp.cosh(val); sh = mp.sinh(val)
                            m00, m01, m10, m11 = (
                                m00 * ch + j_mp * m01 * sh, -j_mp * m00 * sh + m01 * ch,
                                m10 * ch + j_mp * m11 * sh, -j_mp * m10 * sh + m11 * ch,
                            )
                    d00, d01, d10, d11 = m00 - 1, m01, m10, m11 - 1
                    uq = u_hat[q]
                    uqc = u_hat_c[q]
                    for r in range(dim):
                        r_row = L_rows[r]
                        p0 = zero_mp
                        p1 = zero_mp
                        for a in range(n):
                            ua = uq[a]
                            p0 += r_row[idx_even[a]] * ua
                            p1 += r_row[idx_odd[a]] * ua
                        y0 = p0 * d00 + p1 * d10
                        y1 = p0 * d01 + p1 * d11
                        for a in range(n):
                            uca = uqc[a]
                            r_row[idx_even[a]] += y0 * uca
                            r_row[idx_odd[a]] += y1 * uca
                layers_mp.append(mp.matrix(L_rows))
            return layers_mp

        if isinstance(propagator_obj, Strang2Sym):
            bands_mp = _mpmath_orbital_bands(n, dps)
            inv_sqrt2 = 1 / mp.sqrt(mp.mpf(2))
            pauli_mp = (
                mp.matrix([[1, 0], [0, 1]]),
                mp.matrix([[0, 1], [1, 0]]),
                mp.matrix([[0, mp.mpc(0, -1)], [mp.mpc(0, 1), 0]]),
                mp.matrix([[1, 0], [0, -1]]),
            )
            layers_mp = []
            for s_idx in range(len(f_arr)):
                row_x = f_arr[s_idx]
                L = mp.eye(dim)
                for k_st, (ch, h_f) in enumerate(zip(propagator_obj.stages, propagator_obj.stage_dt)):
                    h_mp = dt_mp if ch == 3 else dt_mp / 2
                    sub_x = [mp.mpf(float(v)) for v in row_x[k_st * n * n : (k_st + 1) * n * n]]
                    orb = mp.matrix(n, n)
                    pos = 0
                    for d, f_mat in enumerate(bands_mp):
                        width = n - d
                        if d == 0:
                            for j in range(width):
                                orb[j, j] = sum(sub_x[pos + r] * f_mat[r, j] for r in range(width))
                            pos += width
                        else:
                            for j in range(width):
                                val = sum(
                                    (sub_x[pos + 2 * r] + mp.mpc(0, 1) * sub_x[pos + 2 * r + 1]) * f_mat[r, j]
                                    for r in range(width)
                                ) * inv_sqrt2
                                orb[j + d, j] = val
                                orb[j, j + d] = mp.conj(val)
                            pos += 2 * width
                    z_sc = mp.sqrt(mp.mpc(-2 * h_mp * couplings[ch]))
                    evals, u_mat = mp.eighe(orb)
                    uh_mat = u_mat.H
                    d_plus = mp.diag([mp.exp(z_sc * ev) for ev in evals])
                    plus = u_mat * d_plus * uh_mat
                    fac = mp.matrix(dim, dim)
                    if ch == 0:
                        for a in range(n):
                            for b_i in range(n):
                                pv = plus[a, b_i]
                                fac[2 * a, 2 * b_i] = pv
                                fac[2 * a + 1, 2 * b_i + 1] = pv
                    elif ch == 3:
                        for a in range(n):
                            for b_i in range(n):
                                fac[2 * a, 2 * b_i] = plus[a, b_i]
                                fac[2 * a + 1, 2 * b_i + 1] = mp.conj(plus[b_i, a])
                    else:
                        d_minus = mp.diag([mp.exp(-z_sc * ev) for ev in evals])
                        minus = u_mat * d_minus * uh_mat
                        for a in range(n):
                            for b_i in range(n):
                                ev_ij = (plus[a, b_i] + minus[a, b_i]) / 2
                                od_ij = (plus[a, b_i] - minus[a, b_i]) / 2
                                fac[2 * a, 2 * b_i] = ev_ij
                                fac[2 * a + 1, 2 * b_i + 1] = ev_ij
                                if ch == 1:
                                    fac[2 * a, 2 * b_i + 1] = od_ij
                                    fac[2 * a + 1, 2 * b_i] = od_ij
                                else:
                                    fac[2 * a, 2 * b_i + 1] = mp.mpc(0, -1) * od_ij
                                    fac[2 * a + 1, 2 * b_i] = mp.mpc(0, 1) * od_ij
                    L = L * fac
                layers_mp.append(L)
            return layers_mp
    raise TypeError(f"unsupported propagator type for raw-field mpmath check: {type(propagator_obj)!r}")


def _split_mpmath_layers_to_dd(layers_mp):
    """Split mpmath matrices into (layers_hi, layers_lo) complex128 pairs (106-bit total)."""
    import mpmath as mp
    steps = len(layers_mp)
    dim = layers_mp[0].rows
    hi = np.empty((steps, dim, dim), dtype=np.complex128)
    lo = np.empty((steps, dim, dim), dtype=np.complex128)
    with mp.workdps(50):
        for s, mat in enumerate(layers_mp):
            for i in range(dim):
                for j in range(dim):
                    re_v = mp.re(mat[i, j]); im_v = mp.im(mat[i, j])
                    rh = float(re_v); rl = float(re_v - mp.mpf(rh))
                    ih = float(im_v); il = float(im_v - mp.mpf(ih))
                    hi[s, i, j] = complex(rh, ih)
                    lo[s, i, j] = complex(rl, il)
    return hi, lo


def _eval_mpmath(layers_mp, trial, t1, t2, dps):
    import mpmath as mp
    dim = layers_mp[0].rows
    n_occ = trial.shape[1]
    with mp.workdps(dps + 10):
        t_mp = mp.matrix([[complex(z) for z in row] for row in trial])
        r = t_mp.copy()
        l = t_mp.copy()
        u = mp.eye(dim)
        for b in layers_mp[:t1]:
            r = b * r
        for b in reversed(layers_mp[t2:]):
            l = b.H * l
        for b in layers_mp[t1:t2]:
            u = b * u
        ov = l.H * u * r
        # Partial-pivoted LU determinant + inverse in dps digits
        det_ov = mp.det(ov)
        log_w = 2 * mp.log(abs(det_ov))
        inv_ov = ov ** (-1)
        hole = r * inv_ov * l.H
        d1 = hole * u
        d2 = u * hole
        green = u - d2 * u
        return {
            "G_t2_t1": green,
            "H_t1_t2": hole,
            "density_t1": d1,
            "density_t2": d2,
            "log_weight": log_w,
        }


def end_to_end_field_check(
    fields_single,
    propagator_obj,
    trial,
    t1,
    t2,
    *,
    precision=50,
    tolerance=1e-10,
    max_condition=1e10,
    promote_layers_dd_threshold=400.0,
):
    """End-to-end M2 verification starting from RAW auxiliary fields xi.

    Independently builds slice exponentials in 50 and 70 decimal digits from
    the raw binary64 field array `fields_single` (closing the layer-construction
    blindspot of `decimal_check`), and verifies stabilized Green functions and
    log_weight against the 70-digit reference, requiring 50-vs-70 difference
    < tolerance / 100. When path overlap condition exceeds promote_layers_dd_threshold,
    promotes layer construction to 106-bit (hi, lo) so layer roundoff cannot
    degrade ill-conditioned paths.
    """
    import mpmath as mp
    x = np.asarray(fields_single, dtype=np.float64)
    t = np.asarray(trial, dtype=np.complex128)
    if x.ndim != 2 or x.shape[1] != propagator_obj.n_fields or t.ndim != 2 or not (0 <= t1 <= t2 <= len(x)):
        raise ValueError("invalid single-chain raw fields or endpoints")
    if precision < 30 or tolerance <= 0:
        raise ValueError("invalid precision or tolerance")

    try:
        layers_f64 = np.stack([propagator_obj.layer(x[k : k + 1])[0] for k in range(len(x))])
        _, diag = stabilization.stabilized_cut_greens(layers_f64[:, None], t[None], max_condition=max_condition)

        layers_50 = mpmath_layers_from_fields(x, propagator_obj, dps=precision)
        layers_70 = mpmath_layers_from_fields(x, propagator_obj, dps=precision + 20)

        layers_lo = None
        layers_used = layers_f64
        layer_dd_promoted = False
        if promote_layers_dd_threshold is not None and diag.max_condition > promote_layers_dd_threshold:
            layers_used, layers_lo = _split_mpmath_layers_to_dd(layers_50)
            layer_dd_promoted = True

        qr = stabilization.unequal_time_greens_qr(
            layers_used[:, None],
            t[None],
            t1,
            t2,
            max_condition=max_condition,
            layers_lo=None if layers_lo is None else layers_lo[:, None],
        )
        if layer_dd_promoted:
            from ._dd_linalg import _dd_cut_greens_kernel
            _, logs_dd, *_ = _dd_cut_greens_kernel(
                np.ascontiguousarray(layers_used.real),
                np.ascontiguousarray(layers_lo.real),
                np.ascontiguousarray(layers_used.imag),
                np.ascontiguousarray(layers_lo.imag),
                np.ascontiguousarray(t.real),
                np.zeros_like(t.real),
                np.ascontiguousarray(t.imag),
                np.zeros_like(t.imag),
            )
            qr_log = float(2.0 * logs_dd[len(x) // 2])
        else:
            frames, volume, _ = stabilization.qr_transport(layers_f64[:, None], t[None], max_condition=max_condition)
            overlap = t.conj().T @ frames[-1, 0]
            qr_log = float(2.0 * (volume[0] + np.linalg.slogdet(overlap)[1]))

        ref50 = _eval_mpmath(layers_50, t, t1, t2, precision)
        ref70 = _eval_mpmath(layers_70, t, t1, t2, precision + 20)
    except Exception as exc:
        return {"status": "UNRESOLVED_HIGH_PREC", "reason": str(exc)}

    keys = ("G_t2_t1", "H_t1_t2", "density_t1", "density_t2")
    errors = {}
    precision_delta = {}
    with mp.workdps(precision + 30):
        for k in keys:
            obs = qr[k][0]
            dim = len(obs)
            errors[k] = float(
                max(
                    abs(mp.mpf(float(obs[r, c].real)) - mp.re(ref70[k][r, c]))
                    + abs(mp.mpf(float(obs[r, c].imag)) - mp.im(ref70[k][r, c]))
                    for r in range(dim)
                    for c in range(dim)
                )
            )
            precision_delta[k] = float(
                max(
                    abs(mp.re(ref50[k][r, c]) - mp.re(ref70[k][r, c]))
                    + abs(mp.im(ref50[k][r, c]) - mp.im(ref70[k][r, c]))
                    for r in range(dim)
                    for c in range(dim)
                )
            )
        errors["log_weight"] = float(abs(mp.mpf(qr_log) - ref70["log_weight"]))
        precision_delta["log_weight"] = float(abs(ref50["log_weight"] - ref70["log_weight"]))

    if max(precision_delta.values()) >= 0.01 * tolerance and precision < 80:
        return end_to_end_field_check(
            fields_single,
            propagator_obj,
            trial,
            t1,
            t2,
            precision=80,
            tolerance=tolerance,
            max_condition=max_condition,
            promote_layers_dd_threshold=promote_layers_dd_threshold,
        )

    passed = (
        max(errors.values()) < tolerance
        and max(precision_delta.values()) < 0.01 * tolerance
        and diag.max_cut_logdet_spread < tolerance
        and diag.max_condition < max_condition
    )
    return {
        "status": "EMPIRICALLY_VERIFIED_HIGH_PREC" if passed else "UNRESOLVED_HIGH_PREC",
        "precision_digits": precision,
        "comparison_digits": precision + 20,
        "max_abs_discrepancy": errors,
        "precision_difference": precision_delta,
        "max_condition": diag.max_condition,
        "max_cut_logdet_spread": diag.max_cut_logdet_spread,
        "layer_dd_promoted": layer_dd_promoted,
        "scope": "end-to-end from raw binary64 fields xi through 50/70-digit layer exponentials and Green functions",
    }
