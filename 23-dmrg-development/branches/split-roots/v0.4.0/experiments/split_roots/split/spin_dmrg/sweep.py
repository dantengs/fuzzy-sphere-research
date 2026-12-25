"""Two complete orbitals per local search. Both roots share every outer basis."""
from time import monotonic
import resource
import numpy as np

from .action import prepare
from .expand import directions, lift, restrict
from .fastenv import grow
from .channels import Model
from .environment import VAC,Block,layout,partner
from .fusion import recouple
from .truncate import select
from .davidson import solve


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def reachable(N):
    counts = []
    for rev in (False,True):
        a = {N if rev else 0:{VAC:1}}
        for i in (range(N-1,-1,-1) if rev else range(N)):
            a[i+int(not rev)] = layout(a[i+int(rev)],i,N)[1]
        counts.append(a)
    return counts


def initial(N,cap,seed,filled=False):
    """Independent suffix isometries. Never seed from measured wave functions."""
    from .seed import Filled, insert
    paired = Filled(N) if filled else None
    left,right = reachable(N)
    rng = np.random.default_rng(seed)
    basis = {VAC:1}
    frames = {}
    for k in range(N-1,1,-1):
        possible = {q for q in right[k] if partner(q,N) in left[k]}
        paths,sizes = layout(basis,k,N,possible)
        first = paired.add(k,paths,sizes) if paired else {}
        if len(first)>cap:
            raise ValueError("initial budget too small for filled pair")
        best = {q:min(m,2*left[k][partner(q,N)]) for q,m in sizes.items()}
        # Cover feasible irreps before a second copy. When squeezed, favor
        # typical half filling and the largest compatible degeneracies.
        order = sorted(best,key=lambda q:(abs(q[0]-2*(N-k)),-best[q],q))
        keep = {q:1 for q in first}
        while sum(keep.values())<cap:
            before = len(keep),sum(keep.values())
            count = before[1]
            for q in order:
                if keep.get(q,0)<best[q]:
                    keep[q] = keep.get(q,0)+1
                    count += 1
                    if count==cap:
                        break
            if count==before[1]:
                break
        frames[k] = {q:(np.eye(m) if sizes[q]==m else
                        np.linalg.qr(rng.standard_normal((sizes[q],m)))[0])
                     for q,m in keep.items()}
        for q,direction in first.items():
            frames[k][q] = insert(frames[k][q],direction)
        basis = keep
    return frames


def unpack(plan,rows):
    return {q:rows[:,i:i+a*b].reshape(len(rows),a,b)
            for q,(a,b) in plan.sizes.items() for i in (plan._offset[q],)}


def pack(plan,x):
    nr = next(iter(x.values())).shape[0] if x else 2
    return np.stack([plan.pack({q:x[q][i] if q in x else np.zeros(s)
                                for q,s in plan.sizes.items()}) for i in range(nr)])


def transport(N,x,frame,depart,arrive,opposite,rev):
    """Move the singlet center across one orbital without expanding magnetic legs.

    depart is the current free site's coupling to the outer block; arrive is
    its opposite coupling after the move. The only loss is from frame.
    """
    y = {}
    for q,m in x.items():
        r = partner(q,N)
        key = r if rev else q
        if key not in frame:
            continue
        a = m @ frame[r] if rev else frame[q].T @ m
        for (p,n,h),sl in depart[q if rev else r].items():
            u = p if rev else partner(p,N)
            target = partner(p,N)
            if p not in opposite or target not in arrive:
                continue
            path = arrive[target]
            if u not in y:
                z = max(v.stop for v in path.values())
                shape = (opposite[p].shape[1],z) if rev else (z,opposite[p].shape[1])
                y[u] = np.zeros((len(m),*shape))
            if rev:
                for j,c in enumerate(recouple(u[1:3],n,q[1:3])[:,h]):
                    y[u][:,:,path[r,n,j]] += c*a[:,sl,:]
            else:
                for j,c in enumerate(recouple(q[1:3],n,u[1:3])[h]):
                    y[u][:,path[q,n,j],:] += c*a[:,:,sl]
    return {u:(opposite[u] @ m if rev else m @ opposite[partner(u,N)].T) for u,m in y.items()}


def end_sites(N,frames,x,rev):
    """Canonical tensors in the direction of travel.

    On reverse sweeps rotate orbitals by pi_y. Magnetic phases are global
    at total Lz=0. Reordering occupied blocks needs their fermion parity.
    """
    dims = {VAC:1}
    sites = []
    for i in range(N-2):
        k = N-i-1 if rev else i+1
        w = frames[k]
        rows,_ = layout(dims,N-1-i if rev else i,N,w)
        sites.append({(p,n,q,h):w[q][sl] for q,v in rows.items() for (p,n,h),sl in v.items()})
        dims = {q:b.shape[1] for q,b in w.items()}
    outer = {partner(q,N):m.transpose(0,2,1)*(-1)**q[0] for q,m in x.items()} if rev else x
    rows,sizes = layout(dims,1 if rev else N-2,N,outer)
    last,_ = layout({VAC:1},0 if rev else N-1,N)
    sites.append({(p,n,q,h):np.eye(sizes[q])[sl] for q,v in rows.items() for (p,n,h),sl in v.items()})
    site = {}
    for q,m in outer.items():
        for (_,n,j),sl in last[partner(q,N)].items():
            c = recouple(q[1:3],n,(0,0))[j,0]
            site[q,n,(2*N,0,0,0),0] = c*m[:,:,sl.start].T
    sites.append(site)
    if rev:
        def flip(p):
            return (*p[:3],-p[-1])
        sites = [{(flip(p),n,flip(q),h):((-1)**(n*p[0]))*v
                  for (p,n,q,h),v in site.items()} for site in sites]
    return sites


class Sweeps:
    def __init__(self,N,g,threads,seed,init_cap,extra,tol=1e-9,space=32,state=None,strategy="expand",filled=False,krylov=False,
                 joint=False,joint_full=False,cover=False,*,share_environment=False,share_tables=False,
                 reuse_support=False,local_only=False,keep_boundary=False,coupling_bytes=0,
                 single=False,vacuum=None,iterative_only=False,per_cut=False):
        if strategy not in ("expand","replace"):
            raise ValueError(strategy)
        if (joint or joint_full) and (extra or N not in (4,6,7,8)):
            raise ValueError("joint prototype requires extra=0 and released N=4,6,7,8")
        if joint_full and (filled or krylov or N>6):
            raise ValueError("full outer frames only for unseeded N=4,6 controls")
        if cover and (extra or joint_full):
            raise ValueError("coverage control needs an unprojected two-site search")
        self.joint,self.joint_full,self.cover = joint,joint_full,cover
        if single and (joint or joint_full or cover or strategy!="expand" or not extra):
            raise ValueError("one-root mode requires the ordinary pre-expanded search")
        if vacuum is not None and not single:
            raise ValueError("vacuum exclusion requires a single root")
        self.nroots = 1 if single else 2
        if per_cut and (single or joint or strategy!="expand"):
            raise ValueError("two local solves require the ordinary shared search")
        self.per_cut = per_cut
        self.iterative_only = iterative_only
        self.exclusion = None
        self.strategy = strategy
        self.N,self.threads,self.extra,self.tol,self.space = N,threads,extra,tol,space
        self.models = [Model(N,None,1.) if joint else Model(N,g,8.)]
        if extra or joint:
            self.models.append(Model(N,g,0.))
        self.shared = None
        # Boundary measurements and g-transfer checks read both H and A
        # at the outermost cut. Preserve them after restore and either sweep.
        if keep_boundary and (not extra or strategy!="expand" or joint):
            raise ValueError("physical boundary requires the dual expansion model")
        self.skip_edge = share_environment and not keep_boundary
        if reuse_support and (not extra or strategy!="expand" or joint):
            raise ValueError("full incoming support requires pre-solve expansion")
        self.reuse_support = reuse_support
        if local_only and (strategy!="expand" or not extra or joint or joint_full or cover):
            raise ValueError("one-sided growth requires the standard two-root sweep")
        self.local_only = local_only
        if coupling_bytes and not share_tables:
            raise ValueError("coupling cache requires a shared pair of coefficient tables")
        if share_tables:
            from .fastenv import pair_tables
            if not extra or joint:
                raise ValueError("expected a physical and an auxiliary model")
            pair_tables(*self.models,coupling_bytes=coupling_bytes)
        if share_environment:
            if strategy!="expand" or not extra or joint or joint_full or cover:
                raise ValueError("shared environments require regular pre-solve expansion")
            from .env_share import Advancing
            self.shared = Advancing(*self.models)
        physical = {}
        if state is None and joint_full:
            from .joint import complete_frames
            self.rev,self.frames,self.x = False,complete_frames(N,init_cap,reachable(N)),None
        elif state is None and krylov:
            from .seed import response
            if filled:
                raise ValueError("choose one initial basis")
            h = self.models[1] if len(self.models)>1 else Model(N,g,0.)
            self.frames,physical,_ = response(h,init_cap,reachable(N)[0],seed,skip_last=self.skip_edge)
            if len(self.models)==1:
                physical.clear()
            self.rev,self.x = False,None
        elif state is None:
            self.rev,self.frames,self.x = False,initial(N,init_cap,seed,filled),None
        else:
            self.rev,self.frames,self.x = state
            if any(len(a)!=self.nroots for a in self.x.values()):
                raise ValueError("changed number of roots")
        if vacuum is not None:
            from .exclusion import Exclusion
            self.exclusion = Exclusion(N,vacuum,self.frames,self.rev)
        self.blocks = {0:[Block() for _ in self.models],N:[Block() for _ in self.models]}
        rev = not self.rev
        for k in (range(N-1,1,-1) if rev else range(1,N-1)):
            s = k if rev else k-1
            old = self.blocks[k+1 if rev else k-1]
            w = self.frames[k]
            paths,dims = layout(old[0].dims,s,N,w)
            self.blocks[k] = [physical[k] if i==1 and k in physical else
                              grow(B,h,s,rev,paths,dims,frames=w)
                              for i,(B,h) in enumerate(zip(old,self.models))
                              if not (i==1 and self.skip_edge and k==(2 if rev else N-2))]

    @staticmethod
    def grow(B,h,s,rev,paths,dims):
        return grow(B,h,s,rev,paths,dims)

    def state(self):
        return self.rev,self.frames,self.x

    def sweep(self,cap):
        N,rev = self.N,self.rev
        cuts = range(N-1,0,-1) if rev else range(1,N)
        records = []
        t0 = monotonic()
        for k in cuts:
            t = monotonic()
            left,right = self.blocks[k-1],self.blocks[k+1]
            al,dl = layout(left[0].dims,k-1,N)
            ar,dr = layout(right[0].dims,k,N)
            valid = {q for q in dl if partner(q,N) in dr}
            valid_r = {partner(q,N) for q in valid}
            al,dl = [{q:d[q] for q in sorted(valid)} for d in (al,dl)]
            ar,dr = [{q:d[q] for q in sorted(valid_r)} for d in (ar,dr)]
            pre = self.extra and self.strategy=="expand" and self.x is not None and 1<k<N-1
            diagnostics = {}
            U = V = None
            if pre:
                U,V,diagnostics = directions(self.x,self.extra,self.models[1],k,left[1],right[1],al,ar,dl,dr,
                                            reuse_support=self.reuse_support)
            factors = []
            active = self.models if self.joint or self.strategy=="replace" else self.models[:1]
            for l,r,h in zip(left,right,active):
                # The advancing side will still be projected for future cuts.
                # The last cut has no successor and discards both blocks.
                L = grow(l,h,k-1,False,al,dl,frames=U,local_only=self.local_only and (rev or k==cuts[-1]))
                R = grow(r,h,k,True,ar,dr,frames=None if V is None else {partner(q,N):v for q,v in V.items()},
                         local_only=self.local_only and (not rev or k==cuts[-1]))
                factors.append((L,R))
            te = monotonic()
            index = int(self.joint)
            model = self.models[index]
            plan,diag = prepare(model,k,*factors[index],self.threads)
            guess = None if self.x is None else pack(plan,restrict(self.x,U,V) if pre else self.x)
            blocker = (self.exclusion.vector(k,al,ar,dl,dr,U,V,plan)
                       if self.exclusion is not None else None)
            if self.joint:
                from .joint import basis,constrained
                z,joint_stats = basis(self.models[0],k,factors[0],plan)
            tp = monotonic()
            def apply(u):
                return plan.apply(u)+model.shift*u
            if self.joint:
                e,v,info = constrained(plan,diag,guess,z,model.shift,self.tol,self.space)
                info["joint"] = joint_stats
                del z
            else:
                if self.nroots==1:
                    from .exclusion import single_solve
                    e,v,info = single_solve(apply,diag+model.shift,guess,blocker,tol=self.tol,space=self.space)
                elif self.per_cut:
                    from .exclusion import two_singles
                    e,v,info = two_singles(apply,diag+model.shift,guess,tol=self.tol,space=self.space)
                elif self.iterative_only:
                    e,v,info = solve(apply,diag+model.shift,guess,tol=self.tol,space=self.space,iterative_only=True)
                else:
                    e,v,info = solve(apply,diag+model.shift,guess,tol=self.tol,space=self.space)
            ts = monotonic()
            x = unpack(plan,v)
            if pre:
                x = lift(x,U,V)
            row = dict(k=k,expansion=diagnostics,size=plan.size,npaths=plan.npaths,env=te-t,setup=tp-te,
                       solve=ts-tp,aux=e.tolist(),**info)
            del plan,diag,guess
            if k==cuts[-1]:
                self.x = x
            else:
                residual = None
                if self.extra and self.strategy=="replace":
                    physical,_ = prepare(self.models[1],k,*factors[1],self.threads)
                    y = np.stack([physical.apply(u) for u in v])
                    residual = unpack(physical,y-(y@v.T)@v)
                    row["physical"] = np.diag(y@v.T).tolist()
                    del y,physical
                # A zero Schmidt coefficient can carry a necessary orbital
                # channel into the next local problem. Keep all reachable
                # columns whenever this fits the common, post-solve budget.
                available = dr if rev else dl
                if self.joint_full or (self.cover and sum(available.values())<=cap):
                    from .joint import identity
                    w = identity(available,cap)
                    row["complete_frame"] = True
                    stats = dict(used=sum(f.shape[1] for f in w.values()),added=0,loss=[0.,0.])
                else:
                    w,stats = select(x,cap,right=rev,residual=residual,extra=self.extra,_roots=self.nroots)
                    if self.joint and max(stats["loss"])>1e-20:
                        raise ArithmeticError(f"joint cutoff would lose weight {stats['loss']}")
                    if rev:
                        w = {partner(q,N):m for q,m in w.items()}
                row.update(stats)
                self.frames[k] = w
                if self.exclusion is not None:
                    self.exclusion.advance(k,rev,w,ar if rev else al)
                small = w
                if pre:
                    small = {q:(V[partner(q,N)] if rev else U[q]).T@F for q,F in w.items()}
                self.blocks[k] = [pair[int(rev)].project(small) for pair in factors]
                if self.extra and self.strategy=="expand":
                    # The outermost retained block is only read at the edge
                    # where pre-expansion is disabled in both directions.
                    if self.skip_edge and k==(2 if rev else N-2):
                        self.shared.skipped += 1
                    else:
                        h = self.models[1]
                        args = (right[1],h,k,True,ar,dr) if rev else (left[1],h,k-1,False,al,dl)
                        if self.shared:
                            basis = ({partner(q,N):v for q,v in V.items()}
                                     if pre and rev else U)
                            physical_block = self.shared.advance(grow,args,w,basis,small,self.blocks[k][0])
                        else:
                            physical_block = grow(*args,frames=w)
                        self.blocks[k].append(physical_block)
                step = -1 if rev else 1
                nxt = k+step
                site = k-1 if rev else k
                arrival,_ = layout(self.blocks[k][0].dims,site,N,
                                   {partner(q,N) for q in self.frames[nxt]})
                self.x = transport(N,x,w,al if rev else ar,arrival,self.frames[nxt],rev)
                if nxt not in (0,N):
                    del self.blocks[nxt],self.frames[nxt]
                del residual
            row.update(time=monotonic()-t,peak_kib=peak())
            print("cut",k,row["size"],info["napply"],"aux",row["aux"],"used",row.get("used"),
                  "times",*(round(row[p],3) for p in ("env","setup","solve","time")),"peak",peak(),flush=True)
            records.append(row)
            del x,v,L,R,factors
        self.rev = not rev
        return dict(direction="left" if rev else "right",cap=cap,elapsed=monotonic()-t0,
                    peak_kib=peak(),records=records,aux=row["aux"])
