from pathlib import Path
import numpy as np,csv
from scipy.optimize import curve_fit
p=Path(__file__).resolve().parent
with (p/'../n12a_3888_20261023/out/per_N_scalars.csv').open(encoding='utf-8-sig') as f:r=list(csv.DictReader(f))
def exp(n,a,b,k):return a+b*np.exp(-k*(n-6))
q=np.arange(12,41)
def predict(field,lo):
 n=np.arange(lo,13,dtype=float)
 y=np.array([float(a[field]) for a in r if int(a['N'])>=lo])
 def proj(z,ps):
  A=z[:,None]**ps
  return A[len(n):]@np.linalg.lstsq(A[:len(n)],y,rcond=None)[0]
 z=np.r_[n,q]
 v=[proj((z-1)**-.5,m) for m in [(0,1,2),(0,2,4),(0,1,2,3),(0,2,4,6)]]
 v.append(proj(z,(0,1,-1)))
 if field=='Delta_S':v.append(exp(q,*curve_fit(exp,n,y,p0=[2.8,.14,.36])[0]))
 return np.array(v).T
with (p/'separation.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['field','start','N','A','B','C','D','linear_plus_inverse','exponential'])
 for field in ['Delta_S','Delta_phi','Delta_T']:
  a=np.array([predict(field,l) for l in (5,6,7,8)])
  for lo,u in enumerate(a,5):
   for n,v in zip(q,u):w.writerow([field,lo,n,*v,*([''] if len(v)==5 else [])])
  for i in [2,4,6,8,10,12,16,20]:
   v=a[1,i]
   print(field,q[i],np.round(v,5),round(min(np.diff(sorted(v[:4]))),5))
   if field=='Delta_S':print('range',np.round(a[:,i,:4].min(0),5),np.round(a[:,i,:4].max(0),5))
