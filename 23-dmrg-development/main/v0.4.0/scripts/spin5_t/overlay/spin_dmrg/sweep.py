"""Two complete orbitals per search, with shared outer bases for a root pair."""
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


def boundary(charge):
    """One virtual right multiplet, with no fermions and only the identity."""
    if charge[0]!=0:
        raise ValueError("a virtual right multiplet must have zero particle number")
    return Block(dims={charge:1},mat={(charge,charge):np.ones((1,1,1))})


def reachable(N,*,right_charge=VAC):
    counts = []
    for rev in (False,True):
        a = {N if rev else 0:{right_charge if rev else VAC:1}}
        for i in (range(N-1,-1,-1) if rev else range(N)):
            a[i+int(not rev)] = layout(a[i+int(rev)],i,N)[1]
        counts.append(a)
    return counts


def initial(N,cap,seed,filled=False,*,right_charge=VAC,nroots=2):
    """Independent suffix isometries. Never seed from measured wave functions."""
    from .seed import Filled, insert
    paired = Filled(N) if filled else None
    left,right = reachable(N,right_charge=right_charge)
    rng = np.random.default_rng(seed)
    basis = {right_charge:1}
    frames = {}
    for k in range(N-1,1,-1):
        possible = {q for q in right[k] if partner(q,N) in left[k]}
        paths,sizes = layout(basis,k,N,possible)
        first = paired.add(k,paths,sizes) if paired else {}
        if len(first)>cap:
            raise ValueError("initial budget too small for filled pair")
        best = {q:min(m,nroots*left[k][partner(q,N)]) for q,m in sizes.items()}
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
    nroots = next(iter(x.values())).shape[0]
    return np.stack([plan.pack({q:x[q][i] if q in x else np.zeros(s)
                                for q,s in plan.sizes.items()}) for i in range(nroots)])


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
                y[u] = np.zeros((m.shape[0],*shape))
            if rev:
                for j,c in enumerate(recouple(u[1:3],n,q[1:3])[:,h]):
                    y[u][:,:,path[r,n,j]] += c*a[:,sl,:]
            else:
                for j,c in enumerate(recouple(q[1:3],n,u[1:3])[h]):
                    y[u][:,path[q,n,j],:] += c*a[:,:,sl]
    return {u:(opposite[u] @ m if rev else m @ opposite[partner(u,N)].T) for u,m in y.items()}


def end_sites(N,frames,x,rev,*,boundary=VAC):
    """Canonical tensors in the direction of travel.

    On reverse sweeps rotate orbitals by pi_y. The magnetic phase is global
    at fixed particle number and Lz. Reordering occupied blocks needs their
    fermion parity. A T suffix contains a spectator 2Lz=-4. Strip it before
    reflection and put it on the opposite end, leaving every amplitude intact.
    """
    if boundary!=VAC and boundary!=(0,0,0,-4) and (rev or boundary!=(0,2,0,-2)):
        raise ValueError("a non-singlet J spectator requires a right-ending sweep")

    def strip(q):
        return (*q[:3],q[3]-boundary[3])
    dims = {VAC:1}
    sites = []
    for i in range(N-2):
        k = N-i-1 if rev else i+1
        w = frames[k]
        if rev and boundary!=VAC:
            w = {strip(q):m for q,m in w.items()}
        rows,_ = layout(dims,N-1-i if rev else i,N,w)
        sites.append({(p,n,q,h):w[q][sl] for q,v in rows.items() for (p,n,h),sl in v.items()})
        dims = {q:b.shape[1] for q,b in w.items()}
    outer = {strip(partner(q,N)):m.transpose(0,2,1)*(-1)**q[0] for q,m in x.items()} if rev else x
    rows,sizes = layout(dims,1 if rev else N-2,N,outer)
    last,_ = layout({boundary:1},0 if rev else N-1,N)
    sites.append({(p,n,q,h):np.eye(sizes[q])[sl] for q,v in rows.items() for (p,n,h),sl in v.items()})
    site = {}
    target = (2*N,*boundary[1:3],-boundary[3])
    for q,m in outer.items():
        for (_,n,j),sl in last[partner(q,N)].items():
            # Resolve the spectator into the normalized physical multiplet.
            # For n=2 and q=(...,2,0,...) both input and output copies matter.
            for h,c in enumerate(recouple(q[1:3],n,boundary[1:3])[j]):
                key = q,n,target,h
                v = c*m[:,:,sl.start].T
                if key in site:
                    site[key] += v
                else:
                    site[key] = v
    sites.append(site)
    if rev:
        def flip(p):
            return (*p[:3],-p[-1])
        sites = [{(flip(p),n,flip(q),h):((-1)**(n*p[0]))*v
                  for (p,n,q,h),v in site.items()} for site in sites]
    return sites


class Sweeps:
    def __init__(self,N,g,threads,seed,init_cap,extra,tol=1e-9,space=32,state=None,strategy="expand",filled=False,krylov=False,
                 joint=False,joint_full=False,cover=False,*,single=None):
        # With a fixed dual multiplet on the right boundary the enlarged
        # system is still a singlet at total projection zero. The orbital
        # Hamiltonian acts as the identity on this spectator.
        self.single = single
        self.nroots = 1 if single is not None else 2
        if single is not None and (single not in ((0,0,0,-4),(0,2,0,-2))
                or joint or joint_full or cover or filled or krylov or strategy!="expand"):
            raise ValueError("single-root mode requires the T or J dual boundary and physical H")
        right_charge = VAC if single is None else single
        if strategy not in ("expand","replace"):
            raise ValueError(strategy)
        if (joint or joint_full) and (extra or N not in (4,6,7,8)):
            raise ValueError("joint prototype requires extra=0 and released N=4,6,7,8")
        if joint_full and (filled or krylov or N>6):
            raise ValueError("full outer frames only for unseeded N=4,6 controls")
        if cover and (extra or joint_full):
            raise ValueError("coverage control needs an unprojected two-site search")
        self.joint,self.joint_full,self.cover = joint,joint_full,cover
        self.strategy = strategy
        self.N,self.threads,self.extra,self.tol,self.space = N,threads,extra,tol,space
        if single is not None:
            self.models = [Model(N,g,0.)]
        else:
            self.models = [Model(N,None,1.) if joint else Model(N,g,8.)]
            if extra or joint:
                self.models.append(Model(N,g,0.))
        physical = {}
        if state is None and joint_full:
            from .joint import complete_frames
            self.rev,self.frames,self.x = False,complete_frames(N,init_cap,reachable(N)),None
        elif state is None and krylov:
            from .seed import response
            if filled:
                raise ValueError("choose one initial basis")
            h = self.models[1] if len(self.models)>1 else Model(N,g,0.)
            self.frames,physical,_ = response(h,init_cap,reachable(N)[0],seed)
            if len(self.models)==1:
                physical.clear()
            self.rev,self.x = False,None
        elif state is None:
            self.rev,self.frames,self.x = False,initial(
                N,init_cap,seed,filled,right_charge=right_charge,nroots=self.nroots),None
        else:
            self.rev,self.frames,self.x = state
        if self.x is not None and any(a.shape[0]!=self.nroots for a in self.x.values()):
            raise ValueError("checkpoint root count disagrees with requested sector")
        self.blocks = {0:[Block() for _ in self.models],N:[boundary(right_charge) for _ in self.models]}
        rev = not self.rev
        for k in (range(N-1,1,-1) if rev else range(1,N-1)):
            s = k if rev else k-1
            old = self.blocks[k+1 if rev else k-1]
            w = self.frames[k]
            paths,dims = layout(old[0].dims,s,N,w)
            self.blocks[k] = [physical[k] if i==1 and k in physical else
                              grow(B,h,s,rev,paths,dims,frames=w)
                              for i,(B,h) in enumerate(zip(old,self.models))]

    @staticmethod
    def grow(B,h,s,rev,paths,dims):
        return grow(B,h,s,rev,paths,dims)

    def state(self):
        return self.rev,self.frames,self.x

    def sweep(self,cap,*,expanded_cuts=None):
        """Optionally compress only selected interior cuts of a single-root run."""
        if expanded_cuts is not None:
            expanded_cuts = frozenset(expanded_cuts)
            if self.single is None or not self.extra or not expanded_cuts<=set(range(2,self.N-1)):
                raise ValueError("selective expansion requires a single root and interior cuts")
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
            pre = (self.extra and self.strategy=="expand" and self.x is not None and 1<k<N-1
                   and (expanded_cuts is None or k in expanded_cuts))
            diagnostics = {}
            U = V = None
            if pre:
                U,V,diagnostics = directions(self.x,self.extra,self.models[-1],k,left[-1],right[-1],al,ar,dl,dr)
            factors = []
            active = self.models if self.joint or self.strategy=="replace" else self.models[:1]
            for l,r,h in zip(left,right,active):
                L = grow(l,h,k-1,False,al,dl,frames=U)
                R = grow(r,h,k,True,ar,dr,frames=None if V is None else {partner(q,N):v for q,v in V.items()})
                factors.append((L,R))
            te = monotonic()
            index = int(self.joint)
            model = self.models[index]
            plan,diag = prepare(model,k,*factors[index],self.threads)
            guess = None if self.x is None else pack(plan,restrict(self.x,U,V) if pre else self.x)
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
                e,v,info = solve(apply,diag+model.shift,guess,tol=self.tol,space=self.space,
                                 nroots=self.nroots)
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
                    w,stats = select(x,cap,right=rev,residual=residual,extra=self.extra)
                    if self.joint and max(stats["loss"])>1e-20:
                        raise ArithmeticError(f"joint cutoff would lose weight {stats['loss']}")
                    if rev:
                        w = {partner(q,N):m for q,m in w.items()}
                row.update(stats)
                self.frames[k] = w
                small = w
                if pre:
                    small = {q:(V[partner(q,N)] if rev else U[q]).T@F for q,F in w.items()}
                self.blocks[k] = [pair[int(rev)].project(small) for pair in factors]
                if self.extra and self.strategy=="expand" and self.single is None:
                    h = self.models[1]
                    physical_block = (grow(right[1],h,k,True,ar,dr,frames=w) if rev else
                                      grow(left[1],h,k-1,False,al,dl,frames=w))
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
