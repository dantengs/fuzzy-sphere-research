from pathlib import Path
import csv,numpy as np
p=Path(__file__).resolve().parent
with (p/'ED.csv').open() as f:g={int(r['N']):float(r['g']) for r in csv.DictReader(f)}
assert set(g)==set(range(5,13))
def basis(m,k,n):
 x=(n-1.)**-.5
 if m in ('R2','R3','area3'):
  return np.vander(x*x if m=='area3' else x,int(m[-1])+1,increasing=True)
 u={'linear':lambda:n,'rat':lambda:n/(1+n/k),'exp':lambda:-k*np.expm1(-n/k),'atan':lambda:k*np.arctan(n/k)}[m]()
 return np.column_stack([n**0,u,1/n])
def fit(m,k,l,h):
 n=np.arange(l,h+1,dtype=float)
 y=np.array([g[i] for i in n])
 a=basis(m,k,n)
 if len(n)<=a.shape[1]+(k=='profile'):return
 if k=='profile':raise ValueError
 c=np.linalg.lstsq(a,y,rcond=None)[0]
 return np.mean((a@c-y)**2)**.5,c
def solve(m,k,l,h):
 if k=='profile':
  if h-l+1<=4:return
  k=min(np.logspace(0,6,601),key=lambda t:fit(m,t,l,h)[0])
 z=fit(m,k,l,h)
 if z is None:return
 r,c=z
 pred=basis(m,k,np.arange(13.,41.))@c
 q,_=np.linalg.qr(basis(m,k,np.arange(l,h+1,dtype=float)))
 assert abs(np.linalg.norm(q.T@q-np.eye(len(c))))<1e-10
 lim=c[0]+(k*c[1]*(np.pi/2 if m=='atan' else 1) if k else 0)
 return r,c,pred,k,lim if m!='linear' else np.inf
with (p/'g_finite.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['model','start','K','fit_K','limit','rms','err10','err11','err12','err9to12',*range(13,41),'coeff'])
 for l in [5,6,7,8]:
  for m in ['linear','R2','R3','area3','rat','exp','atan']:
   for k in ([10,20,50,100,200,500,1000,10000,'profile'] if m in ['rat','exp','atan'] else [0]):
    r,c,v,t,b=solve(m,k,l,12)
    es=[]
    for h,j in [(9,10),(10,11),(11,12),(9,12)]:
     a=solve(m,k,l,h)
     es.append(basis(m,a[3],np.array([float(j)]))[0]@a[1]-g[j] if a else np.nan)
    w.writerow([m,l,k,t,b,r,*es,*v,c.tolist()])
    if l==6 and k in [0,20,50,100,'profile']:print(m,k,round(t,2),np.round([b,r,*es[2:],*v[[1,3,5,7]]],6))
