from pathlib import Path
import numpy as np,csv
p=Path(__file__).resolve().parent
with (p/'../n12a_3888_20261023/out/per_N_scalars.csv').open(encoding='utf-8-sig') as f:
 d={int(a['N']):float(a['Delta_S']) for a in csv.DictReader(f)}
assert set(d)==set(range(5,13))
def fit(lo,end,ps,h,q):
 n=np.arange(lo,end+1)
 y=np.array([d[i] for i in n])
 def A(z):return (np.asarray(z)[:,None]-1.)**(-np.array(([0] if h is None else [])+ps)/2)
 a=A(n)
 if len(n)<=a.shape[1]:return None
 c,_,rank,_=np.linalg.lstsq(a,y-(h or 0),rcond=None)
 assert rank==len(c)
 pred=A(q)@c+(h or 0)
 assert np.max(abs(pred-(A(q)@np.linalg.pinv(a)@(y-(h or 0))+(h or 0))))<1e-9
 return [c[0] if h is None else h,np.mean((y-a@c-(h or 0))**2)**.5,*pred,c.tolist()]
with (p/'targets.csv').open('w',newline='') as f:
 w=csv.writer(f);q=list(range(14,33,2))
 w.writerow(['model','start','constraint','limit','rms','err10','err11','err12',*q,'coef'])
 for m,ps in zip('ABCDL',[[1,2],[2,4],[1,2,3],[2,4,6],[.2,1,2]]):
  for lo in range(5,9):
   for h in [None,2.258,2.273,2.269,2.277]:
    z=fit(lo,12,ps,h,q)
    err=[b[2]-d[t] if (b:=fit(lo,t-1,ps,h,[t])) else np.nan for t in range(10,13)]
    w.writerow([m,lo,h or 'free',*z[:2],*err,*z[2:]])
    if lo==6 and h not in [2.269,2.277]:print(m,np.round([*z[:2],*err,z[2],z[3],z[5],z[7]],6))
