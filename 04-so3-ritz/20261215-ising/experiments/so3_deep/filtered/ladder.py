"""Filtered continuation of so3_deep/validation/ladder.py for small shells.

The initial states enter analytically. External eigensystems, measured values,
fitted energy shifts and previously computed roots are never used.
"""
from math import isfinite
from hashlib import sha256

import numpy as np
from filters import Projector

DEPTHS = (1,2,4,8,12,16,24,32,48,64)
LABEL_CUT = 1.e-10
PIVOT = 1.e-11


def krylov(shell,initial,channel):
    """Fully reorthogonalize every new block before the next multiplication."""
    count = len(initial)
    norms = np.linalg.norm(initial,axis=0)
    if not np.all(np.isfinite(norms)) or min(norms)<=0:
        raise ValueError("seed norm")
    a = initial/norms
    if np.finfo(np.longdouble).nmant<=np.finfo(float).nmant:
        raise ArithmeticError("extended precision required for production filters")
    project = Projector(shell,channel)
    if any(np.linalg.norm(y)>=1.e-10 for y in shell.differences(a,channel)):
        raise ArithmeticError('normalized seed labels')
    current,z,_ = np.linalg.svd(a,full_matrices=False)
    if any(np.linalg.norm(y)>=1.e-10 for y in shell.differences(current,channel)):
        raise ArithmeticError("initial column labels")
    if min(z)<1.e-9:
        raise ArithmeticError("seed rank")
    stop = min(count,initial.shape[1]*max(DEPTHS))
    basis = np.empty((count,stop),order="F")
    little = np.zeros((stop,stop))
    ranks = {}
    log = []
    termination = "requested"
    size = 0
    for d in range(1,max(DEPTHS)+1):
        prev = size
        size += current.shape[1]
        if size>stop:
            raise ArithmeticError("block size")
        basis[:,prev:size] = current
        q = basis[:,:size]
        w = shell.h(current)
        h = q.T@w
        little[:size,prev:size] = h
        little[prev:size,:prev] = h[:prev].T
        ranks[d] = size
        if size==stop or d==max(DEPTHS):
            if size==count:
                termination = "ambient_rank"
            break
        w -= q@h
        w -= q@(q.T@w)
        unfiltered = w
        w = project(unfiltered)
        w -= q@(q.T@w)
        w -= q@(q.T@w)
        change = float(np.linalg.norm(w-unfiltered))
        raw = np.linalg.svd(unfiltered,compute_uv=False)
        if not isfinite(change) or change>=1.e-9:
            raise ArithmeticError("correction exceeds roundoff budget")
        v,z,_ = np.linalg.svd(w,full_matrices=False)
        scale = max(1.,float(np.linalg.norm(h)))
        log.append(dict(depth=d,singular=z.tolist(),scale=scale,
                        unfiltered=raw.tolist(),correction=change,
                        relative=(z/scale).tolist(),discarded=int((z<=PIVOT).sum())))
        current = v[:,z>PIVOT]
        if current.shape[1] and any(np.linalg.norm(r)>=1.e-10
                                    for r in shell.differences(current,channel)):
            raise ArithmeticError("loss of normalized column labels")
        if not current.shape[1]:
            termination = "numerical_deflation"
            break
    q = basis[:,:size]
    if np.linalg.norm(q.T@q-np.eye(size))>1.e-9:
        raise ArithmeticError("loss of orthogonality")
    t = little[:size,:size]
    # Reapply H on all columns. This directly checks both triangles of the
    # recurrence matrix and supplies an independent closure residual.
    action = np.empty_like(t)
    tail2 = 0.
    for start in range(0,size,8):
        sl = slice(start,min(size,start+8))
        x = shell.h(q[:,sl])
        action[:,sl] = q.T@x
        tail2 += float(np.linalg.norm(x-q@action[:,sl]))**2
    if np.linalg.norm(action-action.T)>1.e-9 or np.linalg.norm(t-action)>1.e-9:
        raise ArithmeticError("projected Hermiticity")
    info = dict(termination=termination,completed=max(ranks),rank=size,
                closure_residual=tail2**.5,pivots=log)
    return q,(action+action.T)/2,[ranks[min(depth,max(ranks))] for depth in DEPTHS],info


def defects(shell,q,channel):
    """Triangular compression of stacked full defects without normal equations."""
    r = None
    for a in shell.differences(q,channel):
        block = np.linalg.qr(a,mode="r")
        r = block if r is None else np.linalg.qr(np.vstack((r,block)),mode="r")
        del a
    return r


def _extend(r,prior,size):
    """Keep the old subspace and add only orthogonal symmetry-pure directions."""
    if prior is None:
        keep = np.empty((size,0))
        complement = np.eye(size)
    else:
        keep = np.pad(prior,((0,size-len(prior)),(0,0)))
        complement = np.linalg.qr(keep,mode="complete")[0][:,keep.shape[1]:]
    if complement.shape[1]:
        _,singular,vh = np.linalg.svd(r[:,:size]@complement,full_matrices=False)
        keep = np.column_stack((keep,complement@vh[singular<LABEL_CUT].T))
    if not keep.shape[1] or np.linalg.norm(keep.T@keep-np.eye(keep.shape[1]))>1.e-10:
        raise ArithmeticError("symmetry rank")
    if np.linalg.norm(r[:,:size]@keep,ord=2)>4*LABEL_CUT:
        raise ArithmeticError("lost symmetry")
    return keep


def _residual(x):
    return np.linalg.norm(x,axis=0).tolist()


def track(shell,initial,channel):
    """Calculate nested lowest roots. Keep unstable and missing levels visible."""
    target = 2 if channel=="S" else 1
    if any(np.linalg.norm(y)>1.e-9 for y in shell.differences(initial,channel)):
        raise ArithmeticError("seed quantum numbers")
    q,h,ranks,info = krylov(shell,initial,channel)
    r = defects(shell,q,channel)
    info["basis_hash"] = sha256(memoryview(q.T).cast("B")).hexdigest()
    certificates = {}
    history = []
    keep = None
    previous = None
    for depth,size in zip(DEPTHS,ranks):
        keep = _extend(r,keep,size)
        if keep.shape[1]!=size or keep.shape[1]<initial.shape[1]:
            raise ArithmeticError("lost starting block")
        local = keep.T@h[:size,:size]@keep
        roots,vectors = np.linalg.eigh(local)
        if previous is not None:
            if len(roots)<len(previous) or np.max(roots[:len(previous)]-previous)>1.e-9:
                raise ArithmeticError("nested ordering")
        previous = roots
        # Report an extra root to identify a possibly unresolved cluster.
        coeff = keep@vectors[:,:target+1]
        certificates[channel+"_frame_"+str(depth)] = keep
        certificates[channel+"_ritz_"+str(depth)] = coeff
        psi = q[:,:size]@coeff
        retained = roots[:psi.shape[1]]
        hx = shell.h(psi)
        if np.linalg.norm(psi.T@hx-np.diag(retained))>1.e-9:
            raise ArithmeticError("full Rayleigh check")
        residual = hx-psi*retained
        galerkin = float(np.linalg.norm(keep.T@(q[:,:size].T@residual)))
        if galerkin>=1.e-9:
            raise ArithmeticError("Galerkin residual")
        errors = _residual(residual)
        lerr,cerr,pherr = [_residual(d) for d in shell.differences(psi,channel)]
        if max(lerr+cerr+pherr)>1.e-8:
            raise ArithmeticError("state labels")
        history.append(dict(depth=depth,actual=min(depth,info["completed"]),
                            reached=depth<=info["completed"],galerkin=galerkin,
                            raw_rank=size,label_rank=keep.shape[1],
                            roots=retained.tolist(),H=errors,L2=lerr,C2=cerr,PH=pherr))
    return history,psi,info,certificates


def _connected(ground,x,states):
    """Subtract the exact component along the estimated normalized ground."""
    for _ in range(2):
        x = x-ground*((ground@x)/(ground@ground))
    norm = np.linalg.norm(x)
    if not isfinite(norm):
        raise ArithmeticError("connected norm")
    return dict(norm=float(norm),
                weights=((states.T@(x/norm))**2).tolist() if norm>1.e-12 else None)


def diagnostic(shell):
    n = shell.n
    columns = shell.seeds()
    paths,psi,info = {},{},{}
    for sector in ("S","J","T"):
        paths[sector],psi[sector],info[sector],certs = track(shell,columns[sector],sector)
        psi.update(certs)
    vac = psi["S"][:,0]
    probes = {"S":shell.potential(vac),"J":vac*shell.current,
              "T":shell.quadrupole(vac),"Tpair":shell.stress(vac)}
    connected = {k:_connected(vac,p,psi["T" if k=="Tpair" else k])
                 for k,p in probes.items()}
    full,pair = (v-vac*((v@vac)/(vac@vac)) for v in (probes["T"],probes["Tpair"]))
    a = shell.a
    initial_defect = float(np.linalg.norm(shell.quadrupole(a)+shell.stress(a)))
    if initial_defect>1.e-10:
        raise ArithmeticError("filled shell quadrupole")
    quadrupoles = dict(initial_defect=initial_defect,dot=float(full@pair),
                       density_norm=float(np.linalg.norm(full+pair)))
    x = shell.potential(a)
    if np.linalg.norm(shell.h(a)+x-2*(2*n-1)*a)>1.e-9:
        raise ArithmeticError("vacuum identity")
    return dict(n=n,dim=len(a),paths=paths,connected=connected,termination=info,
                quadrupoles=quadrupoles),psi
