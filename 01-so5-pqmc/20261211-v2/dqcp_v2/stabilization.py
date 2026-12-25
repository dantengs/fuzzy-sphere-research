"""Conservative QR transport and cut checks; not a long-product certificate.

The return status distinguishes finite numerical diagnostics from the stronger
projector-transport error bound needed for certified production work.
"""
from dataclasses import dataclass
import os

import numpy as np
from scipy.linalg.lapack import ztrtrs


class UnresolvedNumerics(FloatingPointError):
    """A numerical result failed an explicit conditioning or residual gate."""


@dataclass(frozen=True)
class Diagnostics:
    max_condition: float
    max_qr_residual: float
    max_cut_logdet_spread: float
    status: str = "UNRESOLVED_LONG_PRODUCT_CERTIFICATE"


def adjoint(a):
    return np.asarray(a).conj().swapaxes(-1,-2)


def _qr_history(layers, frame, max_condition, max_residual, upper_factors=None, *, initial_log_volume=None):
    b=np.asarray(layers,dtype=complex);q=np.asarray(frame,dtype=complex)
    if b.ndim!=4 or q.ndim!=3 or b.shape[1]!=q.shape[0] or b.shape[2:]!=(q.shape[1],q.shape[1]):
        raise ValueError("incompatible batched layers/frames")
    if not np.isfinite(b).all() or not np.isfinite(q).all():
        raise UnresolvedNumerics("nonfinite inputs")
    eye=np.eye(q.shape[-1]);orth=adjoint(q)@q-eye
    if np.max(np.abs(orth))>max_residual:
        raise UnresolvedNumerics("initial frame is not orthonormal")
    vols=np.zeros(q.shape[0]) if initial_log_volume is None else np.array(initial_log_volume, dtype=float, copy=True)
    if vols.shape != (len(q),) or not np.isfinite(vols).all():
        raise ValueError("invalid initial log volume")
    history=[vols.copy()];worst_cond=1.;worst_res=0.; frames=[q.copy()]
    for layer in b:
        raw=layer@q
        q,r=np.linalg.qr(raw,mode='reduced')
        singular=np.linalg.svd(r,compute_uv=False)
        if np.any(singular[:,-1] <= 0):raise UnresolvedNumerics("singular QR factor")
        cond=singular[:,0]/singular[:,-1]
        res=np.linalg.norm(raw-q@r,axis=(-2,-1))/np.maximum(np.linalg.norm(raw,axis=(-2,-1)),np.finfo(float).tiny)
        worst_cond=max(worst_cond,float(np.max(cond)));worst_res=max(worst_res,float(np.max(res)))
        if worst_cond>max_condition or worst_res>max_residual or not np.isfinite(cond).all():
            raise UnresolvedNumerics("QR condition or residual gate failed")
        if upper_factors is not None:
            upper_factors.append(r)
        vols+=np.linalg.slogdet(r)[1]
        frames.append(q.copy())
        history.append(vols.copy())
    return np.asarray(frames),np.asarray(history),worst_cond,worst_res


def qr_transport(layers, frame, *, max_condition=1e10, max_residual=1e-12):
    """Batched occupied-frame propagation. Layers (time,chain,dim,dim).

    Returns orthonormal frames and log absolute volume. It cannot certify
    accumulated transverse errors; callers must treat status as unresolved.
    """
    frames,logs,cond,res=_qr_history(layers,frame,max_condition,max_residual)
    return frames,logs[-1],Diagnostics(cond,res,float('nan'))


def stabilized_cut_greens(layers, trial, *, max_condition=1e10, max_residual=1e-11, adaptive_dd_threshold=400.0):
    """Two-sided QR Green matrices with cross-cut log-volume diagnostics.

    This avoids forming full products but does not bound accumulated loss of
    transverse information. Results remain UNRESOLVED until a rigorous
    transport-error certificate has been implemented.
    """
    b=np.asarray(layers,dtype=complex);t=np.asarray(trial,dtype=complex)
    rh=_qr_history(b,t,max_condition,max_residual)
    lh=_qr_history(adjoint(b[::-1]),t,max_condition,max_residual)
    greens,diag,per_chain_cond,per_chain_spread,cut_residual=_cut_greens_from_history(
        rh,lh,max_condition,max_residual,defer_cut_checks=adaptive_dd_threshold is not None
    )
    if adaptive_dd_threshold is not None:
        from ._dd_linalg import refine_cut_greens_dd_single
        refined_spreads=per_chain_spread.copy()
        for c in _dd_candidates(per_chain_cond, per_chain_spread, cut_residual,
                                adaptive_dd_threshold, max_residual):
            dens_c,logs_c=refine_cut_greens_dd_single(b[:,c],t[c])
            cut_residual[c],refined_spreads[c]=_validate_dd_cuts(dens_c,logs_c,t.shape[-1],max_residual,c)
            greens[:,c]=dens_c
        diag=Diagnostics(diag.max_condition,max(rh[3],lh[3],float(np.max(cut_residual))),
                         float(np.max(refined_spreads)))
    return greens,diag


def _dd_candidates(condition, spread, projector_residual, dd_threshold, max_residual):
    needs_dd = ((condition > dd_threshold) | (spread > min(1e-12, max_residual))
                | (projector_residual > max_residual))
    return np.flatnonzero(needs_dd)


def _validate_dd_cuts(density, logs, n_occupied, max_residual, chain):
    """Validate the actual rounded matrices used by Wick contractions."""
    from ._dd_linalg import dd_matmul

    if not np.isfinite(density).all() or not np.isfinite(logs).all():
        raise UnresolvedNumerics(f"DD cut result nonfinite on batch chain {chain}")
    norm = np.linalg.norm(density, axis=(-2, -1))
    error = np.linalg.norm(density @ density - density, axis=(-2, -1))
    scale = np.maximum(norm, 1.0)
    # Oblique D can have ||D|| >> 1. Binary64 multiplication then introduces
    # O(n eps ||D||^2) error in D^2 even when D itself is accurate. Recheck
    # borderline cuts in DD, using exactly the rounded D and the same gate.
    roundoff = (4 * density.shape[-1] + 2) * np.finfo(float).eps * scale
    for cut in np.flatnonzero(error / scale + roundoff >= max_residual):
        re = np.ascontiguousarray(density[cut].real)
        im = np.ascontiguousarray(density[cut].imag)
        zero = np.zeros_like(re)
        rh, rl, ih, il = dd_matmul(re, zero, im, zero, re, zero, im, zero)
        error[cut] = np.linalg.norm(((rh - re) + rl) + 1j * ((ih - im) + il))
    residual = float(np.max(error / scale))
    spread = float(np.ptp(logs))
    if not np.isfinite(residual) or residual > max_residual:
        raise UnresolvedNumerics(f"DD projector residual {residual:.4g} on batch chain {chain}")
    particle_error = np.abs(np.trace(density, axis1=-2, axis2=-1) - n_occupied)
    if np.any(particle_error > max_residual * np.maximum(norm, 1.0)):
        raise UnresolvedNumerics(f"DD particle-number trace failed on batch chain {chain}")
    if not np.isfinite(spread) or spread > max_residual:
        raise UnresolvedNumerics(f"DD cross-cut logdet spread {spread:.4g} on batch chain {chain}")
    return residual, spread


def _validate_dd_pairs(result, pairs, max_residual, chain):
    """Check endpoint subspaces and the equal-time canonical anticommutator."""
    holes = result["H_t1_t2"]
    particles = result["G_t2_t1"]
    if not np.isfinite(holes).all() or not np.isfinite(particles).all():
        raise UnresolvedNumerics(f"DD unequal-time Green nonfinite on batch chain {chain}")
    starts, ends = np.asarray(pairs, dtype=int).T
    d1, d2 = result["density"][starts], result["density"][ends]
    def norm(x):
        return np.linalg.norm(x, axis=(-2, -1))
    n1, n2, nh, ng = (norm(x) for x in (d1, d2, holes, particles))
    # Endpoint projectors can be oblique. Normalize the consistency checks
    # to the scale of the operands, as in the pseudo-unitarity check.
    for error, scale in (
        (d1 @ holes - holes, n1 * nh),
        (holes @ d2 - holes, nh * n2),
        (d2 @ particles, n2 * ng),
        (particles @ d1, ng * n1),
    ):
        rel = norm(error) / np.maximum(scale, 1.0)
        if not np.isfinite(rel).all() or np.any(rel > max_residual):
            raise UnresolvedNumerics(f"DD endpoint subspace residual on batch chain {chain}")
    eq = starts == ends
    if np.any(eq):
        scale = np.maximum(n1[eq], 1.0)
        identity = np.eye(d1.shape[-1])
        if (np.any(norm(holes[eq] - d1[eq]) > max_residual * scale)
                or np.any(norm(particles[eq] + d1[eq] - identity) > max_residual * scale)):
            raise UnresolvedNumerics(f"DD equal-time Green identity failed on batch chain {chain}")


def _cut_greens_from_history(rh,lh,max_condition,max_residual,*,defer_cut_checks=False):
    right,rv,rc,rr=rh;left,lv,lc,lr=lh
    greens=[];logs=[];worst=max(rc,lc);resmax=max(rr,lr);steps=len(right)-1
    chain_cond=np.ones(right.shape[1],dtype=float)
    chain_residual=np.zeros(right.shape[1],dtype=float)
    for i in range(steps+1):
        qright=right[i];qleft=left[steps-i]
        overlap=adjoint(qleft)@qright
        sv=np.linalg.svd(overlap,compute_uv=False)
        if np.any(sv[:,-1]<=64*qright.shape[-2]*np.finfo(float).eps):
            raise UnresolvedNumerics("orthonormal-frame overlap unresolved")
        cond=sv[:,0]/sv[:,-1];worst=max(worst,float(np.max(cond)))
        chain_cond=np.maximum(chain_cond,cond)
        if not np.isfinite(cond).all() or worst>max_condition:
            raise UnresolvedNumerics("overlap condition gate failed")
        g=qright@np.linalg.solve(overlap,adjoint(qleft))
        residual=np.linalg.norm(g@g-g,axis=(-2,-1))/np.maximum(np.linalg.norm(g,axis=(-2,-1)),1.)
        resmax=max(resmax,float(np.max(residual)))
        chain_residual=np.maximum(chain_residual,np.where(np.isfinite(residual),residual,np.inf))
        if not defer_cut_checks and np.any(chain_residual>max_residual):
            raise UnresolvedNumerics("projector residual gate failed")
        greens.append(g);logs.append(rv[i]+lv[steps-i]+np.linalg.slogdet(overlap)[1])
    logs_arr=np.asarray(logs)
    per_chain_spread=np.ptp(logs_arr,axis=0)
    per_chain_spread=np.where(np.isfinite(per_chain_spread),per_chain_spread,np.inf)
    spread=float(np.max(per_chain_spread))
    if not defer_cut_checks and spread>max_residual:
        raise UnresolvedNumerics("cross-cut logdet gate failed")
    out_greens=np.asarray(greens);out_diag=Diagnostics(worst,resmax,spread)
    return out_greens,out_diag,chain_cond,per_chain_spread,chain_residual


def cut_greens(layers, trial, *, max_condition=1e10, max_residual=1e-11):
    """Direct, moderate-depth reference Green functions at every projector cut.

    Explicit full products can lose information in long ill-conditioned runs;
    results are always labelled UNRESOLVED_LONG_PRODUCT_CERTIFICATE.
    """
    b=np.asarray(layers,dtype=complex);t=np.asarray(trial,dtype=complex)
    if b.ndim!=4 or t.ndim!=3 or b.shape[1]!=t.shape[0] or b.shape[2:]!=(t.shape[1],t.shape[1]):
        raise ValueError("incompatible batched layers/trial")
    if not np.isfinite(b).all() or not np.isfinite(t).all():raise UnresolvedNumerics("nonfinite input")
    time,chains,dim,_=b.shape
    rights=[t]
    for z in b:rights.append(z@rights[-1])
    lefts=[None]*(time+1);lefts[-1]=t
    for i in reversed(range(time)):lefts[i]=adjoint(b[i])@lefts[i+1]
    greens=[];logs=[];worst=0.;resmax=0.
    for left,right in zip(lefts,rights):
        overlap=adjoint(left)@right
        sv=np.linalg.svd(overlap,compute_uv=False)
        scale=np.linalg.norm(left,axis=(-2,-1))*np.linalg.norm(right,axis=(-2,-1))
        if np.any(sv[:,-1] <= 64*dim*np.finfo(float).eps*scale):
            raise UnresolvedNumerics("overlap unresolved relative to operand scale")
        cond=sv[:,0]/sv[:,-1];worst=max(worst,float(np.max(cond)))
        if worst>max_condition:raise UnresolvedNumerics("overlap condition gate failed")
        solution=np.linalg.solve(overlap,adjoint(left));g=right@solution
        residual=np.linalg.norm(g@g-g,axis=(-2,-1))/np.maximum(np.linalg.norm(g,axis=(-2,-1)),1.)
        resmax=max(resmax,float(np.max(residual)))
        if resmax>max_residual or not np.isfinite(g).all():raise UnresolvedNumerics("projector residual gate failed")
        greens.append(g);logs.append(np.linalg.slogdet(overlap)[1])
    logs=np.asarray(logs);spread=float(np.max(np.ptp(logs,axis=0)))
    if not np.isfinite(spread) or spread>max_residual:raise UnresolvedNumerics("cross-cut logdet gate failed")
    return np.asarray(greens),Diagnostics(worst,resmax,spread)


def dual_green(h_up):
    """Apply J H_up^dagger J, with J=diag(1,-1,...) in valley ordering."""
    h=np.asarray(h_up)
    if h.ndim<2 or h.shape[-1]!=h.shape[-2] or h.shape[-1]%2:
        raise ValueError("expected even-dimensional square matrix")
    j=np.tile([1.,-1.],h.shape[-1]//2)
    return j[:,None]*adjoint(h)*j[None,:]


def unequal_time_greens(layers, trial, t1, t2, *, max_condition=1e10, max_residual=1e-11):
    """Return G(t2,t1), H(t1,t2), and densities at t1,t2.

    Contract: G_ij=<c_i(t2)c_j^dagger(t1)> and
    H_ij=<c_j^dagger(t2)c_i(t1)> on the normalized projector path.
    t1,t2 are slice indices counted from the right end, 0<=t1<=t2<=T.
    The interval product is explicit and can lose long-path information:
    the returned status therefore remains UNRESOLVED; no certificate is implied.
    """
    b=np.asarray(layers,dtype=complex);t=np.asarray(trial,dtype=complex)
    if b.ndim!=4 or t.ndim!=3 or b.shape[1]!=t.shape[0] or b.shape[2:]!=(t.shape[1],t.shape[1]):raise ValueError('incompatible layers/trial')
    if not isinstance(t1,int) or not isinstance(t2,int) or not 0<=t1<=t2<=len(b):raise ValueError('invalid time indices')
    if not np.isfinite(b).all() or not np.isfinite(t).all():raise UnresolvedNumerics('nonfinite input')
    right,_,_,_=_qr_history(b[:t1],t,max_condition,max_residual)
    left,_,_,_=_qr_history(adjoint(b[t2:][::-1]),t,max_condition,max_residual)
    r=right[-1];l=left[-1];dim=t.shape[-2]
    u=np.broadcast_to(np.eye(dim,dtype=complex),(len(t),dim,dim)).copy()
    for layer in b[t1:t2]:u=layer@u
    if not np.isfinite(u).all():raise UnresolvedNumerics('nonfinite interval product')
    svu=np.linalg.svd(u,compute_uv=False)
    if np.any(svu[:,-1]<=0) or np.any(svu[:,0]/svu[:,-1]>max_condition):raise UnresolvedNumerics('interval condition gate failed')
    overlap=adjoint(l)@u@r;sv=np.linalg.svd(overlap,compute_uv=False)
    scale=np.linalg.norm(l,axis=(-2,-1))*np.linalg.norm(u,axis=(-2,-1))*np.linalg.norm(r,axis=(-2,-1))
    if np.any(sv[:,-1]<=64*dim*np.finfo(float).eps*scale) or np.any(sv[:,0]/sv[:,-1]>max_condition):raise UnresolvedNumerics('unequal-time overlap unresolved')
    hole=r@np.linalg.solve(overlap,adjoint(l))
    d1=hole@u;d2=u@hole
    particle=u-d2@u
    if not all(np.isfinite(x).all() for x in (particle,hole,d1,d2)):raise UnresolvedNumerics('nonfinite Green function')
    return {'G_t2_t1':particle,'H_t1_t2':hole,'density_t1':d1,'density_t2':d2,
            'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE',
            'interval_condition':float(np.max(svu[:,0]/svu[:,-1]))}


def unequal_time_greens_qr(layers,trial,t1,t2,*,max_condition=1e10,max_residual=1e-11,adaptive_dd_threshold=400.0,layers_lo=None,measurement_backend=None):
    """Two-sided QR plus interval triangular solves and J-dual particle Green.

    Applies only to half-filled paths with B^dagger J B=J, J=diag(1,-1,...).
    G(t2,t1)=J H_dual(t1,t2)^dagger J uses the J-orthogonal complementary
    trial frame. When overlap conditioning exceeds adaptive_dd_threshold,
    promotes that chain to 106-bit Double-Double stabilization without dropping samples.
    """
    many=unequal_time_greens_qr_many(
        layers,trial,((t1,t2),),max_condition=max_condition,max_residual=max_residual,
        adaptive_dd_threshold=adaptive_dd_threshold,layers_lo=layers_lo,measurement_backend=measurement_backend
    )
    res=many['pairs'][0].copy()
    res['method']='QR_J_dual_adaptive_dd' if res.get('dd_promoted') else 'QR_J_dual'
    return res


def _interval_endpoint(left, right, max_condition, chain_conditions):
    left_adjoint = adjoint(left)
    overlap = left_adjoint @ right
    singular = np.linalg.svd(overlap, compute_uv=False)
    if np.any(singular[:, -1] <= 64 * right.shape[-2] * np.finfo(float).eps):
        raise UnresolvedNumerics("interval endpoint overlap unresolved")
    condition = singular[:, 0] / singular[:, -1]
    if np.any(condition > max_condition) or not np.isfinite(condition).all():
        raise UnresolvedNumerics("interval endpoint overlap unresolved")
    np.maximum(chain_conditions, condition, out=chain_conditions)
    return np.linalg.solve(overlap, left_adjoint)


def _reference_interval_holes(layers, right, left, pairs, max_condition, max_residual, chain_conditions):
    """Original interval QR and dense solves, retained for fixed-field replay."""
    holes = {}
    for start in sorted({i for i, _ in pairs}):
        targets = sorted({j for i, j in pairs if i == start})
        q = right[start].copy()
        factors = []
        current = start
        for end in targets:
            while current < end:
                raw = layers[current] @ q
                q, r = np.linalg.qr(raw, mode="reduced")
                sv = np.linalg.svd(r, compute_uv=False)
                if np.any(sv[:, -1] <= 0) or np.any(sv[:, 0] / sv[:, -1] > max_condition):
                    raise UnresolvedNumerics("interval QR factor unresolved")
                scale = np.maximum(np.linalg.norm(raw, axis=(-2, -1)), 1.)
                if np.any(np.linalg.norm(raw - q @ r, axis=(-2, -1)) > max_residual * scale):
                    raise UnresolvedNumerics("interval QR residual failed")
                factors.append(r)
                current += 1
            x = _interval_endpoint(left[len(layers) - end], q, max_condition, chain_conditions)
            for r in reversed(factors):
                x = np.linalg.solve(r, x)
            h = right[start] @ x
            if not np.isfinite(h).all():
                raise UnresolvedNumerics("nonfinite interval hole")
            holes[start, end] = h
    return holes


def _cached_interval_holes(right, left, upper, pairs, max_condition, chain_conditions):
    """Use B[t] Q[t] = Q[t+1] R[t] and share each endpoint's back-substitution."""
    starts_by_end = {}
    for start, end in pairs:
        starts_by_end.setdefault(end, set()).add(start)
    holes = {}
    for end, starts in starts_by_end.items():
        # For fixed end, X(end) is independent of start. Stepping backwards
        # applies the same ordered triangular solves as each individual pair.
        x = _interval_endpoint(left[-1 - end], right[end], max_condition, chain_conditions)
        earliest = min(starts)
        for cut in range(end, earliest - 1, -1):
            if cut in starts:
                h = right[cut] @ x
                if not np.isfinite(h).all():
                    raise UnresolvedNumerics("nonfinite interval hole")
                holes[cut, end] = h
            if cut > earliest:
                for chain, r in enumerate(upper[cut - 1]):
                    solution, info = ztrtrs(r, x[chain])
                    if info != 0:
                        raise UnresolvedNumerics(f"interval triangular solve failed (info={info})")
                    x[chain] = solution
    return holes


def unequal_time_greens_qr_many(layers,trial,pairs,*,max_condition=1e10,max_residual=1e-11,adaptive_dd_threshold=400.0,layers_lo=None,interval_qr=None,measurement_backend=None):
    """Shared forward/backward QR histories with chain-selective DD refinement.

    interval_qr="cached" retains validated forward R factors for all starts.
    "reference" repeats interval QR and dense solves. DQCP_V2_GREEN_QR selects
    the default at run time. Both modes return pairs in the caller's order.
    """
    from .native.runtime import resolve_measurement
    history = _qr_history
    if resolve_measurement(measurement_backend) == "cpp":
        from .native.transport import history
    mode = interval_qr if interval_qr is not None else os.getenv("DQCP_V2_GREEN_QR", "cached")
    if mode not in ("reference", "cached"):
        raise ValueError("DQCP_V2_GREEN_QR / interval_qr must be 'reference' or 'cached'")
    b=np.asarray(layers,complex);t=np.asarray(trial,complex);pairs=tuple(tuple(p) for p in pairs)
    if b.ndim!=4 or t.ndim!=3 or b.shape[1]!=t.shape[0] or b.shape[2:]!=(t.shape[1],t.shape[1]) or t.shape[1]!=2*t.shape[2]:raise ValueError('expected half-filled batched path')
    if not pairs or any(len(p)!=2 or not all(isinstance(x,int) for x in p) or not 0<=p[0]<=p[1]<=len(b) for p in pairs):raise ValueError('invalid pairs')
    dim=t.shape[1];metric=np.tile([1.,-1.],dim//2);jmat=np.diag(metric)
    for layer in b:
        if not np.isfinite(layer).all():raise UnresolvedNumerics('nonfinite layer')
        err=np.linalg.norm(adjoint(layer)@jmat@layer-jmat,axis=(-2,-1))
        scale=np.maximum(np.linalg.norm(layer,axis=(-2,-1))**2,1.)
        if np.any(err>max_residual*scale):raise UnresolvedNumerics('J-pseudo-unitarity gate failed')
    if np.max(abs(adjoint(t)@t-np.eye(t.shape[-1])))>max_residual:raise UnresolvedNumerics('initial trial not orthonormal')
    complete=np.linalg.qr(t,mode='complete')[0];dual=metric[None,:,None]*complete[:,:,t.shape[-1]:]
    histories=[]
    forward_factors=[]
    for frame in (t,dual):
        factors = [] if mode == "cached" else None
        forward_factors.append(factors)
        histories.append((history(b,frame,max_condition,max_residual,factors),
                          history(adjoint(b[::-1]),frame,max_condition,max_residual)))
    density,diagnostics,per_chain_cond,per_chain_spread,cut_residual=_cut_greens_from_history(
        *histories[0],max_condition,max_residual,defer_cut_checks=adaptive_dd_threshold is not None
    )
    holes=[]
    interval_chain_cond=per_chain_cond.copy()
    for index,(rh,lh) in enumerate(histories):
        if mode == "cached":
            # _qr_history already checked every R's singular values and each
            # BQ-QR residual (with a scale no larger than the interval gate).
            by_pair = _cached_interval_holes(rh[0], lh[0], forward_factors[index],
                                             pairs, max_condition, interval_chain_cond)
        else:
            by_pair = _reference_interval_holes(b, rh[0], lh[0], pairs, max_condition,
                                                max_residual, interval_chain_cond)
        holes.append(by_pair)

    g_list=[dual_green(holes[1][p]).copy() for p in pairs]
    h_list=[holes[0][p].copy() for p in pairs]
    promoted_chains=[]
    refined_spreads=per_chain_spread.copy()
    if adaptive_dd_threshold is not None:
        from ._dd_linalg import refine_unequal_greens_dd_single
        for c in _dd_candidates(interval_chain_cond,per_chain_spread,cut_residual,
                                adaptive_dd_threshold,max_residual):
            dd_out=refine_unequal_greens_dd_single(
                b[:,c],t[c],pairs,layers_lo=None if layers_lo is None else layers_lo[:,c]
            )
            cut_residual[c],refined_spreads[c]=_validate_dd_cuts(
                dd_out['density'],dd_out['logs'],t.shape[-1],max_residual,c
            )
            _validate_dd_pairs(dd_out,pairs,max_residual,c)
            density[:,c]=dd_out['density']
            for p_idx in range(len(pairs)):
                g_list[p_idx][c]=dd_out['G_t2_t1'][p_idx]
                h_list[p_idx][c]=dd_out['H_t1_t2'][p_idx]
            promoted_chains.append(int(c))
        qr_residual=max(hist[3] for histories_pair in histories for hist in histories_pair)
        diagnostics=Diagnostics(diagnostics.max_condition,max(qr_residual,float(np.max(cut_residual))),
                                float(np.max(refined_spreads)))

    method='shared_QR_J_dual_adaptive_dd' if promoted_chains else 'shared_QR_J_dual'
    results=[{'G_t2_t1':g_list[i],'H_t1_t2':h_list[i],
              'density_t1':density[p[0]],'density_t2':density[p[1]],
              'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE','method':method,
              'dd_promoted':bool(promoted_chains),'diagnostics':diagnostics} for i,p in enumerate(pairs)]
    return {'pairs':results,'density':density,'diagnostics':diagnostics,
            'chain_max_condition':interval_chain_cond.copy(),
            'chain_max_cut_logdet_spread':refined_spreads.copy(),
            'dd_promoted_chains':tuple(promoted_chains),
            'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE'}


def certify_unequal_exact(layers,trial,t1,t2,*,absolute_tolerance=1e-10,max_slices=32,max_bits=4096):
    """Certify a bounded-size path against exact arithmetic on binary64 input.

    Uses rational complex matrices: the returned infinity-norm bound includes
    all discrepancies in the returned G,H and endpoint densities relative to
    the exact mathematical product of the *supplied floating-point layers*.
    It does not bound error in constructing those layers, stochastic error,
    Trotter error or finite-Theta bias. To prevent uncontrolled exact-arithmetic
    cost this verifier handles one chain, dimension <=4, at most max_slices,
    at most three layers when dimension >2, and bounded intermediate integer
    sizes. Anything else is UNRESOLVED. It is not a scalable production proof.
    """
    import sympy as sp
    b=np.asarray(layers,dtype=complex);t=np.asarray(trial,dtype=complex)
    if b.ndim!=4 or t.ndim!=3 or b.shape[1]!=t.shape[0] or b.shape[2:]!=(t.shape[1],t.shape[1]):raise ValueError('incompatible layers/trial')
    if not isinstance(t1,int) or not isinstance(t2,int) or not 0<=t1<=t2<=len(b):raise ValueError('invalid times')
    if not np.isfinite(absolute_tolerance) or absolute_tolerance<=0:raise ValueError('positive tolerance required')
    if not np.isfinite(b).all() or not np.isfinite(t).all():raise UnresolvedNumerics('nonfinite input')
    if len(t)!=1 or t.shape[1]>4 or len(b)>max_slices or (t.shape[1]>2 and len(b)>3):
        return {'certificate_status':'UNRESOLVED_EXACT_RESOURCE_BOUND','scope':'supplied_binary64_layers'}
    try:
        candidate=unequal_time_greens(b,t,t1,t2)
    except (UnresolvedNumerics,np.linalg.LinAlgError) as exc:
        return {'certificate_status':'UNRESOLVED_NUMERICS','reason':str(exc),'scope':'supplied_binary64_layers'}
    def rational(x):
        p,q=float(x).as_integer_ratio();return sp.Rational(p,q)
    def exact_matrix(a):
        return sp.Matrix([[rational(x.real)+sp.I*rational(x.imag) for x in row] for row in a])
    def within_budget(mat):
        for x in mat:
            re,im=x.as_real_imag()
            for y in (re,im):
                num,den=y.as_numer_denom()
                if int(abs(num)).bit_length()>max_bits or int(den).bit_length()>max_bits:return False
        return True
    trial_exact=exact_matrix(t[0]);right=trial_exact;left=trial_exact
    for layer in b[:t1,0]:
        right=exact_matrix(layer)*right
        if not within_budget(right):return {'certificate_status':'UNRESOLVED_EXACT_RESOURCE_BOUND','scope':'supplied_binary64_layers'}
    for layer in b[t2:,0][::-1]:
        left=exact_matrix(layer).conjugate().T*left
        if not within_budget(left):return {'certificate_status':'UNRESOLVED_EXACT_RESOURCE_BOUND','scope':'supplied_binary64_layers'}
    interval=sp.eye(t.shape[1])
    for layer in b[t1:t2,0]:
        interval=exact_matrix(layer)*interval
        if not within_budget(interval):return {'certificate_status':'UNRESOLVED_EXACT_RESOURCE_BOUND','scope':'supplied_binary64_layers'}
    try:
        hole=right*(left.conjugate().T*interval*right).inv()*left.conjugate().T
    except (ValueError,ZeroDivisionError,sp.matrices.exceptions.NonInvertibleMatrixError):
        return {'certificate_status':'UNRESOLVED_SINGULAR_EXACT_OVERLAP','scope':'supplied_binary64_layers'}
    if not within_budget(hole):return {'certificate_status':'UNRESOLVED_EXACT_RESOURCE_BOUND','scope':'supplied_binary64_layers'}
    d1=hole*interval;d2=interval*hole
    exact={'G_t2_t1':interval-d2*interval,'H_t1_t2':hole,'density_t1':d1,'density_t2':d2}
    bounds={};threshold=rational(absolute_tolerance)
    for key,reference in exact.items():
        observed=exact_matrix(candidate[key][0]);error=reference-observed
        # |z| <= |Re z|+|Im z|; sum row bounds the infinity operator norm.
        row_bounds=[]
        for i in range(error.rows):
            value=sp.Rational(0)
            for j in range(error.cols):
                re,im=error[i,j].as_real_imag();value+=abs(re)+abs(im)
            row_bounds.append(value)
        bound=max(row_bounds)
        if bound>threshold:
            return {'certificate_status':'UNRESOLVED_ERROR_BOUND','matrix':key,'scope':'supplied_binary64_layers'}
        bounds[key]=float(np.nextafter(float(bound),np.inf))
    return {'certificate_status':'CERTIFIED','scope':'supplied_binary64_layers_only',
            'absolute_infinity_norm_bounds':bounds,'max_slices':max_slices,'max_bits':max_bits,
            't1':t1,'t2':t2,'greens':candidate}


def certify_unequal_exact_labeled(*args,**kwargs):
    """Return the unchanged exact oracle with a distinct rational status label.

    The bound applies to the supplied binary64 inputs, not to their
    construction or the accuracy of a full Monte Carlo simulation.
    """
    result=certify_unequal_exact(*args,**kwargs).copy()
    if result['certificate_status']=='CERTIFIED':
        result['certificate_status']='CERTIFIED_EXACT_RATIONAL'
    return result
