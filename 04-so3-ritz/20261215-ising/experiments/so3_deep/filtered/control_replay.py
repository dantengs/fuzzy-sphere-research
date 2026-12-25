"""Replay only the Krylov coordinates, then check them with a different H.

Bit identity prevents a numerical replay from certifying a different subspace.
The compressed maps are certificates, never substituted for independent actions.
"""
from hashlib import sha256

import numpy as np

from ladder import krylov, defects as trial_defects
from neutral import Shell
from filters import coefficients


DEPTHS = (1,2,4,8,12,16,24,32,48,64)
LABELS = {"S":(0,0,1),"T":(6,0,1),"J":(2,3,-1)}
PIVOT = 1.e-11


def require(x):
    if not x:
        raise ArithmeticError("Krylov certificate")


def compare(x,y,tol=1.e-9):
    a,b = np.asarray(x),np.asarray(y)
    require(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all())
    require(np.all(np.abs(a-b)<=tol*np.maximum(1.,np.abs(b))))


def singular_values(x,y):
    a,b = np.asarray(x),np.asarray(y)
    require(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all())
    require(np.all(np.abs(a-b)<=1.e-12))


def filters_for(c,tag):
    """Use other generator matrices, an independent grid and Clenshaw evaluation."""
    n = c.n
    maxj = sum(sorted([2*i-n+1 for i in range(n)]*4)[-2*n:])//2
    linear = tuple(i*i+i for i in range(maxj+1))
    charge = tuple(sorted({(u*u+v*v+4*u+2*v)//4 for u in range(2*n+1)
                           for v in range(min(u,2*n-u)+1) if not (u-v)%2}))
    if not hasattr(c,"filter_matrices"):
        c.filter_matrices = ((c.l.T@c.l).tocsr(),
                             sum(w*(m.T@m) for w,m in c.casimir).tocsr())
        for mat,action in zip(c.filter_matrices,c.actions(np.ones((len(c.basis),1)))):
            compare(mat@np.ones((len(c.basis),1)),action,1.e-11)
    for mat,grid,target in zip(c.filter_matrices,(linear,charge),LABELS[tag][:2]):
        coeff = coefficients(grid,target)
        nodes = np.asarray(grid)
        scaled = 2.*nodes/grid[-1]-1
        card = 1.-(nodes-target)*(np.cos(np.outer(np.arccos(scaled),np.arange(len(coeff))))@coeff)
        require(np.linalg.norm(coeff,1)<=8 and np.max(abs(card-(nodes==target)))<1.e-10)
        yield mat,coeff,2./grid[-1],target


def repaired(c,operators,sign,w):
    y = .5*(w+sign*w[c.ph])
    for mat,coeff,s,target in operators:
        d = mat@y-target*y
        b0 = np.zeros_like(y)
        b1 = np.zeros_like(y)
        for a in coeff[:0:-1]:
            b0,b1 = a*d+2*(s*(mat@b0)-b0)-b1,b0
        y -= coeff[0]*d+s*(mat@b0)-b0-b1
    return .5*(y+sign*y[c.ph])


def validated_blocks(start,c,q,info,tag):
    """Independently reconstruct retained and lost block dimensions."""
    d,r = q.shape
    k = start.shape[1]
    compare(q.T@q,np.eye(r))
    require(1<=k<=r==info["rank"]<=min(d,k*64))
    norms = np.linalg.norm(start,axis=0)
    require(np.all(np.isfinite(norms)) and np.all(norms>0))
    seed = start/norms
    generators = tuple(c.actions(seed))
    require(len(generators)==len(LABELS[tag])==3)
    for image,t in zip(generators,LABELS[tag]):
        require(np.linalg.norm(image-t*seed)<1.e-10)
    v = q[:,:k]
    require(np.linalg.norm(seed-v@(v.T@seed))<1.e-9)
    require(min(np.linalg.svd(v.T@seed,compute_uv=False))>1.e-9)
    offset = 0
    sizes = []
    rank_sensitive = False
    operators = list(filters_for(c,tag))
    for index,log in enumerate(info["pivots"],1):
        upto = offset+k
        require(0<k and upto<=r and index==log["depth"]<64 and upto<d)
        frame = q[:,:upto]
        w = c.h(q[:,offset:upto])
        h = frame.T@w
        scale = max(1.,float(np.linalg.norm(h)))
        compare(scale,log["scale"])
        w -= frame@h
        w -= frame@(frame.T@w)
        raw = w
        original = np.linalg.svd(raw,compute_uv=False)
        singular_values(original,log["unfiltered"])
        w = repaired(c,operators,LABELS[tag][2],raw)
        w -= frame@(frame.T@w)
        w -= frame@(frame.T@w)
        change = float(np.linalg.norm(w-raw))
        require(0<=change<1.e-9 and 0<=log["correction"]<1.e-9)
        compare(change,log["correction"],1.e-12)
        z = np.linalg.svd(w,compute_uv=False)
        saved = np.asarray(log["singular"])
        singular_values(z,saved)
        singular_values(z/scale,log["relative"])
        require((saved>=0).all() and (np.diff(saved)<=0).all())
        require(int((saved<=PIVOT).sum())==log["discarded"])
        if int((z<=PIVOT).sum())!=log["discarded"]:
            rank_sensitive = True
        # No loss of an independent unmodified H direction at this cutoff.
        require(int((original<=PIVOT).sum())==int((np.asarray(log["unfiltered"])<=PIVOT).sum())
                ==log["discarded"])
        sizes.append(upto)
        k -= log["discarded"]
        offset = upto
        if k:
            require(offset+k<=r)
            later = q[:,offset:offset+k]
            singular_values(np.linalg.svd(later.T@w,compute_uv=False),saved[:k])
            w -= later@(later.T@w)
            raw -= later@(later.T@raw)
        require(np.linalg.norm(w,ord=2)<=PIVOT+1.e-12)
        require(np.linalg.norm(raw,ord=2)<=PIVOT+1.e-12)
    if k:
        require(offset+k==r)
        sizes.append(r)
        reason = "ambient_rank" if r==d else "requested"
        require(reason=="ambient_rank" or len(sizes)==64)
    else:
        reason = "numerical_deflation"
        require(offset==r)
    require(info["completed"]==len(sizes)<=64 and info["termination"]==reason)
    return sizes,rank_sensitive


def reapply(c,q,tag,sizes):
    """A separate operator, decomposition, chunk length and norm summation."""
    r = q.shape[1]
    h = np.empty((r,r))
    tail = np.empty(r)
    for i in range(0,r,4):
        part = slice(i,i+4)
        y = c.h(q[:,part])
        h[:,part] = q.T@y
        tail[part] = np.linalg.norm(y-q@h[:,part],axis=0)
    require(np.linalg.norm(h-h.T)<1.e-9)
    # Compress each full symmetry residual independently from the trial.
    pieces = []
    for image,t in zip(c.actions(q),LABELS[tag]):
        image -= q*t
        start = 0
        for end in sizes:
            require(np.linalg.norm(image[:,start:end])<1.e-10)
            start = end
        pieces.append(np.linalg.qr(image,mode="r"))
        del image
    return (h+h.T)/2,float(np.linalg.norm(tail)),np.vstack(pieces)


def verify_path(c,shell,seed,tag,trial,states,cert):
    # Re-executing the recurrence here only reconstructs Q. Its hash binds it
    # to the producer. None of the small projected operators are trusted.
    q,_,_,aux = krylov(shell,seed,tag)
    require(aux["pivots"]==trial["termination"][tag]["pivots"])
    info = trial["termination"][tag]
    require(sha256(memoryview(q.T).cast("B")).hexdigest()==info["basis_hash"])
    sizes,sensitive = validated_blocks(seed,c,q,info,tag)
    h,closure,defects = reapply(c,q,tag,sizes)
    compare(closure,info["closure_residual"],1.e-10)
    flags = []
    if sensitive:
        flags.append(tag+"_PIVOT_SENSITIVE")
    if (closure<1.e-8)!=(info["closure_residual"]<1.e-8):
        flags.append(tag+"_CLOSURE_SENSITIVE")
    # Replay the exact producer convention as a separate check. Its rounded
    # stacked QR is never used as the second operator's symmetry action.
    same = trial_defects(shell,q,tag)
    previous = None
    angles = []
    for row,depth in zip(trial["paths"][tag],DEPTHS):
        size = sizes[min(depth,len(sizes))-1]
        require(row["depth"]==depth and row["raw_rank"]==size)
        keep = cert[tag+"_frame_"+str(depth)]
        coeff = cert[tag+"_ritz_"+str(depth)]
        cols = keep.shape[1]
        need = min(cols,3 if tag=="S" else 2)
        require(keep.shape==(size,row["label_rank"]) and cols==size>=seed.shape[1])
        require(coeff.shape==(size,need) and len(row["roots"])==need)
        compare(keep.T@keep,np.eye(cols))
        compare(coeff.T@coeff,np.eye(need))
        compare(coeff,keep@(keep.T@coeff))
        if previous is not None:
            old = np.vstack([previous,np.zeros((size-len(previous),previous.shape[1]))])
            compare(old,keep@(keep.T@old))
            complement = np.linalg.qr(old,mode="complete")[0][:,old.shape[1]:]
        else:
            complement = np.eye(size)
        a = defects[:,:size]
        require(np.linalg.norm(a@keep,ord=2)<4.01e-10)
        prior = old@old.T if previous is not None else np.zeros((size,size))
        certified = keep@keep.T-prior
        gap = 0.
        if complement.shape[1]:
            def projector(matrix):
                _,z,vh = np.linalg.svd(matrix@complement,full_matrices=False)
                basis = complement@vh[z<1.e-10].T
                return basis@basis.T,z,basis.shape[1]
            # Exact numerical eligibility from the reconstructed producer
            # problem. Check the projector, never the signs of its columns.
            replayed,z1,count1 = projector(same[:,:size])
            more = cols-(previous.shape[1] if previous is not None else 0)
            require(count1==more and np.linalg.norm(certified-replayed,ord=2)<1.e-9)
            # Reconstruct again from the independent action and a different
            # QR compression. An unstable split cannot certify a low mode.
            check,z2,count2 = projector(a)
            gap = float(np.linalg.norm(check-certified,ord=2))
            if count1!=count2 or np.any((z1<1.e-10)!=(z2<1.e-10)):
                flags.append(tag+"_LABEL_SENSITIVE")
            if gap>1.e-5:
                flags.append(tag+"_PROJECTOR_SENSITIVE")
            if np.any(np.abs(z1-1.e-10)<=1.e-12) or np.any(np.abs(z2-1.e-10)<=1.e-12):
                flags.append(tag+"_CUTOFF_AMBIGUOUS")
        else:
            require(np.linalg.norm(certified)<1.e-9)
        angles.append(gap)
        previous = keep
        local = h[:size,:size]
        e = np.asarray(row["roots"])
        compare(np.linalg.eigvalsh(keep.T@local@keep)[:need],e)
        compare(coeff.T@local@coeff,np.diag(e))
        psi = q[:,:size]@coeff
        err = c.h(psi)-psi*e
        def certify(name,actual):
            compare(actual,row[name])
            end = 2 if tag=="S" else 1
            if depth==DEPTHS[-1]:
                for idx,(a,b) in enumerate(zip(actual,row[name])):
                    if (a<1.e-8)!=(b<1.e-8):
                        flags.append(tag+"_"+name+"_"+str(idx)+"_RESIDUAL_SENSITIVE")
                    if idx<end and a>=1.e-8:
                        flags.append(tag+"_"+name+"_"+str(idx)+"_RESIDUAL")
        certify("H",np.linalg.norm(err,axis=0))
        gal = np.linalg.norm(keep.T@(q[:,:size].T@err))
        require(gal<1.e-9)
        compare(gal,row["galerkin"])
        for name,op,v in zip(("L2","C2","PH"),c.actions(psi),LABELS[tag]):
            certify(name,np.linalg.norm(op-psi*v,axis=0))
    compare(psi,states)
    return dict(closure=closure,blocks=sizes,basis_hash=info["basis_hash"],
                projector_differences=angles,flags=sorted(set(flags)))


def replay(c,n,trial,states,archive):
    shell = Shell(n)
    require(np.array_equal(shell.states,c.basis))
    initial = shell.seeds()
    a = shell.a
    vac = states["S"][:,0]
    pair,energy = shell.stress(vac),shell.quadrupole(vac)
    compare(c.probe(vac,"Tpair"),pair)
    compare(c.probe(vac,"T"),energy)
    compare(c.probe(vac,"Tdensity"),pair+energy)
    require(np.linalg.norm(c.probe(a,"Tdensity"))<=1.e-10)
    require(np.linalg.norm(c.probe(a,"T")+initial["T"][:,0])<=1.e-10)
    expected = {"basis","S","J","T"}
    expected.update(k+"_"+key+"_"+str(depth) for k in LABELS for depth in DEPTHS
                    for key in ("frame","ritz"))
    with np.load(archive,allow_pickle=False) as z:
        require(sorted(z.files)==sorted(expected))
        return {k:verify_path(c,shell,initial[k],k,trial,states[k],z) for k in LABELS}
