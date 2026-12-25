from pathlib import Path
import numpy as np,csv
p=Path(__file__).resolve().parent
with (p/'../n12a_3888_20261023/out/per_N_scalars.csv').open(encoding='utf-8-sig') as f:r=list(csv.DictReader(f))
with (p/'radius.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['field','first','shift','powers','err12','N20','limit'])
 for name in ['Delta_S','Delta_phi','Delta_T']:
  for lo in [5,6,7,8]:
   n=np.arange(lo,13,dtype=float)
   y=np.array([float(a[name]) for a in r if int(a['N'])>=lo])
   for shift in [1,0]:
    for powers in [(0,1,2),(0,2,4),(0,1,2,3),(0,2,4,6)]:
     x=(np.r_[n,20]-shift)**(-.5)
     A=x[:,None]**powers
     def fit(k):return np.linalg.lstsq(A[:k],y[:len(A)+k],rcond=None)[0]
     c=fit(-1)
     z=[A[-2]@fit(-2)-y[-1] if len(n)-1>len(c) else np.nan,A[-1]@c,c[0]]
     w.writerow([name,lo,shift,powers,*z])
     if lo==6 and (name=='Delta_S' or shift==1):print(name,shift,powers,np.round(z,6))
