"""Full real symmetric spectrum in fixed SU(2) charges, Lz=0. Write sealed energies and unlabeled curves separately."""
from pathlib import Path
import os, time, json, sys, resource
import numpy as np
from scipy.linalg import eigh
from basis import sector,contact,trial,current,quantum,particle_hole


def solve(n,spin):
    src,_,_=sector(n,n+spin,n-spin,0)
    H,ops=contact(n,src,(0,) if spin else (0,2,4))
    e,u=eigh(H.toarray(),driver='evd',overwrite_a=True)
    r=np.linalg.norm(H@u[:,:32]-u[:,:32]*e[None,:32],axis=0).max()
    ph=particle_hole(n,src)
    if (ph@H-H@ph).nnz and np.max(abs((ph@H-H@ph).data))>1.e-10: raise ValueError("PH")
    l,c=quantum(n,src)
    if r>1.e-9: raise RuntimeError("eigen-residual")
    return src,e,u,ops,(l,c,ph),dict(residual=float(r),size=len(e))


def target(e,u,ops,parity,spin,cas,skip):
    """Null space of the three symmetry constraints in each *complete* cluster."""
    a=0
    while a<len(e):
        b=int(np.searchsorted(e,e[a]+1e-9,side='right'))
        w=u[:,a:b]
        err=np.vstack([mat@w-lab*w for mat,lab in zip(ops,(spin,cas,parity))])
        sval=np.linalg.svd(err,compute_uv=False)
        if np.any((sval>1e-7)&(sval<1e-5)):raise RuntimeError("uncertain labels")
        rank=int(np.sum(sval<=1e-7))
        if rank:
            if skip:
                if a or rank!=1 or b!=1:raise RuntimeError("ground degeneracy")
                skip=False
            else:
                if b>32: raise RuntimeError("outside checked spectrum")
                return a,b,float(sval[-1])
        a=b
    raise RuntimeError("missing target")


def curves(n,directory):
    start=time.monotonic()
    src,e,u,ops,sym,obs=solve(n,0)
    dst,ej,uj,_,jsym,jobs=solve(n,1)
    q=current(n,src,dst,0)
    psi=u[:,0]; v=trial(n,src)
    ov=u.T@v
    if abs(ov[0])<1e-9: raise ValueError("ground")
    p=np.sign(psi@(sym[2]@psi))
    si,sb,serr=target(e,u,sym,p,0,0,True)
    ji,jb,jerr=target(ej,uj,jsym,p,2,3,False)
    a=np.array([o@psi for o in ops])
    sw=np.linalg.norm(u.T@a.T,axis=1)
    jw=abs(uj.T@(q@psi))
    check=[serr,jerr]
    if min(np.linalg.norm(sw[si:sb]),np.linalg.norm(jw[ji:jb]))<1e-8: raise RuntimeError("dark target")
    if max(np.linalg.norm(sw[1:si]),np.linalg.norm(jw[:ji]))>1e-8:raise RuntimeError("leakage")
    s_gap=e[si]-e[0]; j_gap=ej[ji]-e[0]
    t=time.monotonic()
    for L in (200,300):
        one=[]; two=[]; conn=[]; cc=[]
        for b in range(12):
            l=u@(ov*np.exp(-.04*(L/2-b)*(e-e[0])))
            mid=ov*np.exp(-.04*(L/2)*(e-e[0]))
            norm=np.linalg.norm(mid); mid/=norm
            m=(u.T@np.column_stack([o@l for o in ops]))*np.exp(-.04*b*(e-e[0]))[:,None]/norm
            z=mid@m
            pr=m-mid[:,None]*z[None,:]
            rm=uj.T@(q@l)*np.exp(-.04*b*(ej-e[0]))/norm
            one.append(z);two.append(m.T@m);conn.append(pr.T@pr);cc.append(rm@rm)
        one=np.array(one)
        conn=np.array(conn)
        if np.max(abs(conn-(np.array(two)-one[:,:,None]*one[:,None,:])))>2e-10:raise ValueError("VEV")
        np.savez(directory/f"curve{L}.npz",one=one,late=one,two=two,conn=conn,j=cc,energy=mid**2@e)
    path=directory/"truth.json"
    meta=dict(n=n,spin0=obs,spin1=jobs,overlap=float(ov[0]**2),state_indices=[int(si),int(ji)],
              S=s_gap,J=j_gap,Delta=2*s_gap/j_gap,E0=e[0],projected_S=np.linalg.norm(sw[si:sb]),projected_J=np.linalg.norm(jw[ji:jb]),
              quantum_error=max(check),diagonalize_s=t-start,wall_s=time.monotonic()-start,
              max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    path.write_text(json.dumps(meta,default=lambda x: x.tolist(),allow_nan=False,indent=2))
    (directory/"complete").touch()


if __name__=="__main__":
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=False,parents=True)
    curves(5,out)
