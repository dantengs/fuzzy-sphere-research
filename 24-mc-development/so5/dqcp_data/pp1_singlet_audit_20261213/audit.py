"""Exploratory singlet diagnostics; read only raw PP1 and depth sufficient statistics."""
from pathlib import Path
import numpy as np
import csv,hashlib,json,sys
from scipy.linalg import eigh

base=Path(__file__).resolve().parent
def write(out,name,rows):
    with (out/(name+'.csv')).open('x',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def load(n,L):
    path=base/f'blocks/n{n}_l{L}.npz'
    assert (hashlib.sha256(path.read_bytes()).hexdigest()+'  '+path.relative_to(base).as_posix()) in (base/'inputs.sha256').read_text().splitlines()
    return dict(np.load(path))

def get(z,ids,block=slice(None)):
    return tuple(z[k][ids][:,block].sum(axis=1) for k in ('weight','singlet_one','singlet_two','energy'))

def jk(x):
    return np.std(x[1:],axis=0)*np.sqrt(len(x)-2)

def assemble(raw,index=None,diag=False):
    w,p,b,e=raw
    m=len(w)
    if index is None:
        index=np.vstack([np.ones((1,m)),1.-np.eye(m)])
    def s(x):
        return (index@x.reshape(m,-1)).reshape((len(index),)+x.shape[1:])
    j=np.arange(17)
    a,l=p[:,16-j],p[:,16+j]
    if diag:
        b=b.diagonal(axis1=-2,axis2=-1)
    else:
        a,l=a[:,:,None,:],l[:,:,:,None]
    den=s(w).reshape((-1,)+(1,)*(b.ndim-1))
    prod=s(l)*s(a)
    two=s(b)/den
    direct=prod/den**2
    cross=(prod-s(l*a))/(den**2-s(w*w).reshape(den.shape))
    return two,direct,two-direct,two-cross,(s(e).ravel()/s(w)).real

def fits(c):
    y=np.lib.stride_tricks.sliding_window_view(c[...,1:],5,axis=-1)
    good=(y>0).all(-1)
    v=np.full(good.shape,np.nan)
    v[good]=-np.log(y[good])@np.arange(-2.,3.)/.8
    return v

def diag(x):
    return x.diagonal(axis1=-2,axis2=-1).real

def compare(n,L,z,points,summary,win,matrices,out):
    ids=np.arange(len(z['weight']))
    raw=get(z,ids)
    b,d,c,u,e=assemble(raw)
    drift=assemble(get(z,ids,slice(2,3)))[2]-assemble(get(z,ids,slice(0,1)))[2]
    np.savez_compressed(out/f'matrix{n}_{L}.npz',two=b,direct=d,c=c,cross=u,shift=drift,energy=e)
    for method,arr in [('direct',c),('cross',u)]:
        H=(arr+arr.swapaxes(-1,-2).conj())/2
        for a in [0,1]:
            v=np.linalg.eigvalsh(H[:,a])
            matrices.append(dict(N=n,slices=L,method=method,j=a,min_eig=v[0,0],min_se=jk(v[:,0]),
               nonpositive_deletions=int((v[1:,0]<=0).sum()),max_eig=v[0,-1]))
    if L==384:
        old=np.load(base.parent/f'pp1_ed_audit_20261213/readback/n{n}_all.npz')
        # Paired bootstrap of independent chains. Each resampled copy has its own draw slot.
        rng=np.random.default_rng(np.random.SeedSequence(2026121301,spawn_key=(n,)))
        counts=rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=8192)
        two_b,disc_b,c_b,u_b,e_b=assemble(raw,counts,diag=True)
        np.savez_compressed(out/f'bootstrap{n}.npz',counts=counts,direct=c_b.real,cross=u_b.real)
    for i in range(n//2):
        k=2*i
        x,bb,dd,cc,delta=(diag(a)[:,:,i] for a in (c,b,d,u,drift))
        if L==384:
            np.testing.assert_allclose(c[:,: ,i,i],old[f'singlet_{k}'],atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(fits(x),old[f'singlet_{k}_slopes'],atol=1e-8,rtol=1e-9,equal_nan=True)
        for j in range(17):
            a=x[:,j]
            h=(a[1:]-a[1:].mean())**2
            row=dict(N=n,slices=L,k=k,j=j,tau=.08*j,raw=bb[0,j],raw_se=jk(bb[:,j]),
                     disc=dd[0,j],disc_se=jk(dd[:,j]),corr_raw_disc=np.corrcoef(bb[1:,j],dd[1:,j])[0,1],
                     c=a[0],se=jk(a),snr=a[0]/jk(a),imag=c[0,j,i,i].imag,imag_se=jk(c[:,j,i,i].imag),
                     cross=cc[0,j],cross_se=jk(cc[:,j]),change=cc[0,j]-a[0],change_se=jk(cc[:,j]-a),
                     loo_min=a[1:].min(),loo_max=a[1:].max(),top_chain=h.argmax(),top_share=h.max()/h.sum(),
                     top5_share=np.sort(h)[-5:].sum()/h.sum(),energy_corr=np.corrcoef(a[1:],e[1:])[0,1],
                     b3_b1=delta[0,j],b3_b1_se=jk(delta[:,j]),
                     boot_nonpositive=(c_b[:,j,i].real<=0).sum() if L==384 else '')
            points.append(row)
        if L!=384: continue
        for name,curve,boot in [('direct',x,c_b[:,:,i].real),('cross',cc,u_b[:,:,i].real)]:
            v=fits(curve)
            q=fits(boot)
            for a in range(12):
                win.append(dict(N=n,k=k,method=name,j=a+1,mean=v[0,a],se=jk(v[:,a]),min_snr=np.min((curve[0]/jk(curve))[a+1:a+6]),
                       missing_jk=np.isnan(v[1:,a]).sum(),missing_boot=np.isnan(q[:,a]).sum(),nonpositive_gap_boot=(q[:,a]<=0).sum()))
            summary.append(dict(N=n,k=k,method=name,nonpositive_points=(curve[0,1:]<=0).sum(),
                missing_center=np.isnan(v[0]).sum(),missing_se=np.isnan(jk(v)).sum(),negative_center=(v[0]<0).sum(),
                ever_missing_boot=np.isnan(q).any(axis=1).sum(),ever_nonpositive_boot=(q<=0).any(axis=1).sum(),
                max_change_se=np.max(abs(cc[0]-x[0])/jk(x))))
if __name__=='__main__':
    out=Path(sys.argv[1]); out.mkdir(exist_ok=False)
    a,b,c,d=[],[],[],[]
    for n in (8,12):
        for L in (384,192):
            compare(n,L,load(n,L),a,b,c,d,out)
    for name,rows in zip(['points','summary','windows','metrics'],[a,b,c,d]):
        write(out,name,rows)
        print(name,len(rows))
