"""Descriptive backgrounds and calibration sensitivity after the blind comparison."""
from pathlib import Path
import sys
from paths import save,read,verify,operators
from estimate import *
out=Path(sys.argv[1])
with np.load('lock1/vectors.npz') as z, np.load('fit1/trained.npz') as tr:
    F=z['F']; op=z['op_A']@F; c=float(z['c']); cc=tr['c_loo']
    a=operators()
    D=a[1]-c*a[0]
    data={}
    for name,f in [('observed',z),('ground',np.load('reference/job-43354/sealed/ground.npz')),('step',np.load('reference/job-43354/sealed/discrete200.npz'))]:
        d={}
        for k,v,h in [('A',op,0),('B',D[:8],D[8]),('S1',a[0,:8],a[0,8]),('S2',a[1,:8],a[1,8])]:
            disc=((f['late']@v+h)*(f['one']@v+h)).real
            C=v@sym(f['C' if name=='observed' else 'conn'])@v
            d[k]=dict(C0=C[0],disc0=disc[0],disc_over_conn_0=disc[0]/C[0],
                   disc_over_conn_32=disc[4]/C[4],disc_over_conn_M2=(wt@disc[2:6])/(wt@C[2:6]))
        data[name]=d
    def gaps(C):
        v=a[1,:8]-np.r_[c,cc][:,None]*a[0,:8]
        mat=series(C)
        M=np.einsum('ik,jkl,il->ij',v,mat,v)
        return -np.log(M[:,2]/M[:,0])/.16
    gg=gaps(z['C'])
    data['B_training_se']=float(se(gg[1:]))
# Ratio-of-sums in the original V,D basis to propagate only the effect of calibration deletions.
y0=0.; z0=0.
for i in range(32):
    with np.load(f'paths{i%5}/p{i:02}/paths.npz') as r, np.load(f'swap{i%5}/p{i:02}/swap.npz') as y:
        row=conditional(dict(r),dict(y))
    y0=y0+row['R'].sum(axis=0);z0+=row['r'].sum()
br=gaps(sym(y0/z0))
verify(br[0],read('lock1/predictions.json')['methods']['BR']['candidate_gap'],'BR')
data['BR_training_se']=float(se(br[1:]))
save(out/'background.json',data)
