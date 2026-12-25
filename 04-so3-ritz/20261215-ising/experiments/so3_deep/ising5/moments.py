"""Spin-resolved Lambda matrices. Rows are targets. Columns are sources."""
import numpy as np

LINKS = ((3,1),(4,0),(2,4),(5,2),(6,3),(2,2),(3,3),(4,4))
ELL = (0,0,2,1,1,3,2)
GUARD = 1e-8
KAPPA = 0.042169650342858224
NAMES = ("E0 Es Ee Et Eds Ede gs ge gt gds gde h he Ds De Dt he_h "
         "Et2 Dt2 split Dp shift gain P1 P2 F1 F2 qlow qhigh "
         "q11 q12 q21 q22 q31 q32 Pe Fde Fds Fp vac cA2 cV2 cAV Dfamily "
         "Pdse Pdee Ps").split()
WIDTH = len(NAMES)


def calibrate(energies,moments,h):
    scalar,vector = energies[0],energies[4]
    order = np.argsort(abs(vector-scalar[1]-h),kind="stable")
    partner = order[0]
    d = abs(vector-scalar[1]-h)
    unique = len(order)<2 or d[order[1]]-d[partner]>GUARD
    delta = (scalar[1]-scalar[0])/h
    a = moments[4,0][:,partner,1]
    z = moments[4,0][:,:,0].T
    norm = a @ a
    if norm <= 1e-20 or delta <= 0:
        return np.zeros(2),False,False
    c = a*(np.sqrt(2*delta)/norm)
    tangent = np.array([-a[1],a[0]])/np.sqrt(norm)
    b = z @ tangent
    identified = b @ b > 1e-20*max(1.,np.sum(z*z))
    if identified:
        c -= tangent*((b @ (z @ c))/(b @ b))
    return c, bool(unique and identified), bool(partner==0)


def matrices(moments,c):
    # CG for m=q=0 (adjacent); m=1,q=0 (same ell).
    z = {}
    for (i,j),(a,v) in moments.items():
        l = ELL[j]
        raw = c[0]*a+c[1]*v
        if i==j:
            z[i,j] = raw*np.sqrt(l*(l+1))
        else:
            z[i,j] = raw*np.sqrt((2*l+1)/(l+1))
            z[j,i] = -raw.T*np.sqrt((2*l+3)/(l+1))
    return z


def gram(source,energies,z,top=None,trim=0.):
    src = energies[source][:top]
    channels = {}
    for (i,j),v in z.items():
        if j!=source:
            continue
        tgt = energies[i][:,None]
        keep = (tgt < src-GUARD) & (tgt <= tgt[-1]-trim)
        k = np.where(keep,v[:,:top],0.)
        channels[i] = (2*ELL[i]+1)/(2*ELL[j]+1) * (k.T @ k)
    return channels


def weights(q):
    lam,u = np.linalg.eigh(q)
    if lam[0] < -1e-9*max(1.,lam[-1]):
        raise ArithmeticError("indefinite KK")
    return lam,u,(u[:,lam<=.25]**2).sum(axis=1)


def normalized(x):
    size = x @ x
    return (x/np.sqrt(size),True) if size>1e-20 else (x*0,False)


def primary(q,tensor):
    lam,u,p = weights(q)
    v = u[:,lam<=.25]
    if not v.size:
        return lam,u,p,np.zeros(len(q)),False
    h = v.T @ (tensor[:len(q),None]*v)
    e,y = np.linalg.eigh(h)
    return lam,u,p,v@y[:,0],True


def observables(n,energies,moments,detail=None):
    a,b,t,u,v,w,_ = energies
    e = np.array([a[0],b[0],a[1],t[0],u[0],v[0]])
    gaps = e[1:]-e[0]
    h,he = e[4:]-e[1:3]
    if h==0:
        raise ArithmeticError("zero calibration spacing")
    flags = {}
    c,flags["calibration"],flags["cal_partner"] = calibrate(energies,moments,h)
    z = matrices(moments,c)
    parts = gram(2,energies,z,2)
    lam,U,p,mode,flags["mode"] = primary(sum(parts.values()),t)
    dt = (t-a[0])/h
    dp = mode**2 @ dt[:2]  # zero placeholder if no mode, always flagged
    shift = dp-dt[0]
    gain = abs(dt[0]-3)-abs(dp-3)

    def up(i,j):
        return np.where(energies[i][:,None]>energies[j]+GUARD,z[i,j],0.)
    ds,sigma_ok = normalized(up(3,1)[:,0])
    de,eps_ok = normalized(up(4,0)[:,1])
    # Two coherent raises through *all* intermediate energies, before taking weights.
    image,family_ok = normalized(up(2,4) @ up(4,0)[:,1])
    flags["family"] = family_ok and sigma_ok and eps_ok
    f = image[:2]**2
    flags["frontier"] = all(x[-1] > t[1]+GUARD for x in (v,t,w))
    flags["resolved"] = min((x[j+1]-x[j] for x,j in
        ((a,0),(a,1),(b,0),(t,0),(t,1),(u,0),(v,0)) if len(x)>j+1),default=1.)>GUARD
    flags["resolved"] &= bool(all(np.all(np.abs(x[:,None]-t[:2])>GUARD) for x in (v,w)))
    flags["unique"] = lam[0]<=.25 and lam[1]>.25
    flags["separate"] = p[0]>=.90 and f[0]<.90 and p[1]<.90 and f[1]>=.90
    kappa = lam/(2*((U**2).T @ dt[:2])) if np.all(dt[:2]>0) else np.full(2,1.)
    kp = np.array([(U[:,kappa<=r*KAPPA]**2).sum(axis=1) for r in (1/3,1,3)])
    flags["strict"] = bool(np.all(kp[:,0]>=.90) and np.all(kp[:,1]<.90))
    lower_rows = sum(int(np.sum(x<t[1]-GUARD)) for x in (v,t,w))
    active_rows = sum(int(np.sum(np.linalg.norm(
        np.where(x[:,None]<t[:2]-GUARD,z[i,2][:,:2],0.),axis=1)>1e-10))
        for x,i in ((v,4),(t,2),(w,5)))
    flags["sufficient_rows"] = active_rows>=2
    flags["parent_frontier"] = all(
        energies[k][-1]>energies[j][p0]+GUARD
        for j,p0 in ((0,1),(1,0),(3,0),(4,0)) for k,j2 in z if j2==j)
    flags["parent_resolved"] = all(np.all(abs(energies[k]-energies[j][p0])>GUARD)
        for j,p0 in ((0,1),(1,0),(3,0),(4,0)) for k,j2 in z if j2==j and k!=j)
    variants = []
    for top,trim in ((2,.25*abs(h)),(2,.5*abs(h)),(3,0.)):
        other = sum(gram(2,energies,z,top,trim).values())
        _,_,p2,m2,present = primary(other,t)
        overlap = (mode @ m2[:2])**2
        change = abs(m2**2 @ dt[:len(m2)]-dp)
        covered = len(t)>=top and all(np.any((x<=x[-1]-trim)&(x>t[top-1]+GUARD))
                     for x in (v,t,w))
        if top==3 and len(t)>=3:
            covered &= all(np.all(abs(x-t[2])>GUARD) for x in (v,w))
            covered &= len(t)==3 or t[3]-t[2]>GUARD
        variants.append([float(overlap),float(change),bool(present),bool(covered),
                         bool(np.array_equal(p2[:2]>=.90,p>=.90))])
    flags["window_testable"] = all(r[3] for r in variants)
    flags["window"] = all(x>=.90 and d<.01 and alive and agree
                          for x,d,alive,covered,agree in variants if covered)
    parent = {i: weights(sum(gram(i,energies,z).values()))[2] for i in (0,1,3,4)}
    if detail is not None:
        raw = matrices(moments,np.full(2,4/((n+1)*h)))
        r = sum(gram(2,energies,raw,2).values())
        _,_,pr,mr,ok = primary(r,t)
        detail.update(lower_rows=lower_rows,active_rows=active_rows,
            structural_nullity=max(0,2-active_rows),
            frontier=[float(x[-1]-t[1]) for x in (v,t,w)],
            kappa=kappa.tolist(),strict_weights=kp.tolist(),windows=variants,
            mode2=(mode**2).tolist(),image2=(image**2).tolist(),
            spread=float(np.linalg.norm(mode*(dt[:2]-dp))),
            channels=[parts[i].tolist() for i in (4,2,5)],
            unimproved=dict(weights=pr.tolist(),dp=float(mr**2 @ dt[:2]),available=ok))
    out = np.r_[e,gaps,h,he,gaps[:3]/h,he/h,t[1],dt[1],dt[1]-dt[0],dp,shift,gain,
                p,f,lam,np.concatenate([np.diag(parts[i]) for i in (4,2,5)]),
                parent[0][1],de[0]**2,ds[0]**2,(mode @ image[:2])**2,
                3*(z[4,0][:,0] @ z[4,0][:,0]),c**2,c[0]*c[1],image**2 @ dt,
                parent[3][0],parent[4][0],parent[1][0]]
    if len(out)!=WIDTH or not np.isfinite(out).all():
        raise ArithmeticError("invalid diagnostics")
    return out, {k:bool(v) for k,v in flags.items()}
