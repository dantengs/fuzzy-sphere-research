from pathlib import Path
import csv,numpy as np
from scipy.optimize import curve_fit
here=Path(__file__).resolve().parent
def rows(path):
 with (here/path).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
g={int(r['N']):float(r['g']) for r in rows('ED.csv')}
d={}
for r in rows('../n12a_3888_20261023/out/per_N_scalars.csv'):
 n=int(r['N'])
 assert g[n]==float(r['g']) and float(r['Delta_J'])==2 and abs(float(r['Delta_stress'])-3)<1e-5
 d[n]=float(r['Delta_S'])
raw=rows('../paper_tables_ope_spectrum_audit_20261012/all_sizes_spectrum_audit/raw_distinct_levels_Delta_le5p5.csv')
for n in d:
 def energy(l,c,k):
  a,=[float(r['energy']) for r in raw if tuple(int(r[i]) for i in ('N','L','C2','energy_rank'))==(n,l,c,k)]
  return a
 e=energy(0,0,1)
 assert abs(2*(energy(0,0,2)-e)/(energy(1,3,1)-e)-d[n])<1e-9
def exp(n,a,b,k):return a+b*np.exp(-k*(n-6))
def run(m,start,end,t):
 x=np.arange(start,end+1,dtype=float)
 y=np.array([d[i] for i in x])
 if m=='exp':
  c=curve_fit(exp,x,y,p0=[2.80,.14,.36])[0]
  return exp(t,*c),c
 def A(z):return np.column_stack([np.asarray(z,dtype=float)**p for p in m])
 c=np.linalg.lstsq(A(x),y,rcond=None)[0]
 return (A(t)@c)[0],c
with (here/'delta_s.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['model','start','err10','err11','err12','train_to_9_err12','N14','N16','N18','N20','coeff'])
 for m in [(0,1,-1),(0,-1),(0,-1,-2),(0,-.5,-1),(0,1,-1,-2),(0,-1,-2,-3),'exp']:
  for s in [5,6,7,8]:
   v=[run(m,s,t-1,t)[0]-d[t] if t-s>len(m) else np.nan for t in [10,11,12]]
   v+=[run(m,s,9,12)[0]-d[12] if 10-s>len(m) else np.nan]
   v+=[run(m,s,12,t)[0] for t in (14,16,18,20)]
   c=run(m,s,12,20)[1]
   w.writerow([m,s,*v,c.tolist()])
   if s==6 or s==8:print(m,s,np.round(v,6),np.round(c,6))
