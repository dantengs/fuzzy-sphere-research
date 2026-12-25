"""Retrospective diagnostics. Offline, no eigensolver or remote calls.
Uses the same gap convention, A/B response and fixed grid as cpt_1224/audit.py.
"""
import numpy as np
import scipy
from scipy.interpolate import CubicSpline,PchipInterpolator,interp1d
from scipy.optimize import brentq
import json, csv, gzip, hashlib, sys,math
from pathlib import Path
D=Path(__file__).resolve().parent
root=D.parents[4]
data=root/'analysis/cpt_1224'
old=root/'results/local/cal14_16_20261224/figure'
snap=D.parent/'dmrg16_1224/snap_2026-12-24T173227.json.gz'
src=root.parent/'DQCP_vstmixing/dqcp-vst-mixing-data/comparison/fixed_coupling_singlet.csv'
files=[snap]
def read(p):
 files.append(p)
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def save(fn,rows):
 with (D/(fn+'.csv')).open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
fixed=read(data/'fixed.csv')
matched={int(x['N']):x for x in read(data/'matched.csv')}
evid={(int(x['N']),float(x['g'])):x for x in read(src) if x['panel']=='a'}
resp=read(data/'responses.csv')
old14={x['run']:x for x in read(old/'N14_points.csv') if x['matching_screen']=='True'}
snapdata=json.loads(gzip.decompress(snap.read_bytes()))
v={a['job']:a for a in snapdata['items'] if a['plan']['N']==14}
assert set(v)=={44825,44826,44827}
for a in v.values():
 assert a['timer']['returncode']==0 and a['terminal']==a['rows'][-1] and a['terminal']['action']=='finish'
 assert a['terminal']['labels'] and a['terminal']['stable']
p,j,t=[v[k]['terminal'] for k in (44827,44825,44826)]
g=p['g'];assert g==j['g']==t['g']
def gaps(e,d):
 a=np.array(e,dtype=float); b=np.array(d,dtype=float)
 y=2*(a-a[0])/(a[2]-a[0]);y1=(2*(b-b[0])-y*(b[2]-b[0]))/(a[2]-a[0])
 assert abs(y[3]-3-(2*a[3]-3*a[2]+a[0])/(a[2]-a[0]))<1e-12
 for h in [1e-5]:
  def fun(z):return 2*(z-z[0])/(z[2]-z[0])
  assert np.max(abs((fun(a+h*b)-fun(a-h*b))/(2*h)-y1))<1e-8
 return y[1], y[3], y1[1], y1[3]
def point(n,id,g,s,t,ds,dt):
 return dict(N=n,id=id,g=g,S=s,T=t,dS=ds,dT=dt,dSdT=ds/dt,g_at_T3=g+(3-t)/dt,S_at_T3=s+ds*(3-t)/dt)
high=point(14,'fine14',g,*gaps(*[p[k]+j[k]+t[k] for k in ['energy','slope']]))
dm=[]
for a in resp:
 if int(a['N'])<12:continue
 key=a['method'].split()[-1]
 row=point(int(a['N']),key,*[float(a[k]) for k in ('g0','S','stress','dS','dT')])
 if row['N']==14:
  w=old14[key]
  assert g==row['g'] and w['stable']==w['labels']=='True'
  assert abs(row['S']-float(w['Delta_S']))<1e-12 and abs(row['T']-float(w['Delta_stress']))<1e-12
 dm.append(row)
dm.append(high); save('response',dm)
print('DMRG estimates',*dm,sep='\n')
def field(n,kind='cubic',omit=None):
 grid=[r for r in fixed if int(r['N'])==n and .5<=float(r['g'])<=2.0 and float(r['g'])!=omit]
 grid.sort(key=lambda r:float(r['g']))
 for r in grid:assert abs(float(evid[n,float(r['g'])]['value'])-float(r['S']))<1e-10
 if kind=='cubic_A':grid=[r for r in grid if evid[n,float(r['g'])]['evidence']=='A']
 x=np.array([float(r['g']) for r in grid]); y=np.array([[float(r[k]) for k in ('S','stress','phi','t')] for r in grid])
 assert x[0]<=.8 and x[-1]>=g and np.isfinite(y).all()
 if kind=='linear': return interp1d(x,y,axis=0,bounds_error=True)
 return (PchipInterpolator if kind=='pchip' else CubicSpline)(x,y,axis=0,extrapolate=False)
def rootT(F,T):
 return brentq(lambda x:F(x)[1]-T,.8,1.2,xtol=1e-13)
def matched_at(n,k):return float(matched[n][k])
rows=[];chk=[];decomp=[];derivs=[]
for n in range(5,13):
 c=field(n); a=matched[n];gs=float(a['g'])
 r=rootT(c,3); S,T,P,U=c(g)
 ds,dt=c(r,1)[:2]
 rows.append(dict(N=n,g_path=gs,S_path=float(a['S']),T_path=float(a['stress']),phi_path=float(a['phi']),t_path=float(a['t']),
   g_fixed=g,S_fixed=S,T_fixed=T,phi_fixed=P,t_fixed=U,g_root_check=r,S_root_check=c(r)[0],dS=ds,dT=dt,dSdT=ds/dt,
   evidence_left=evid[n,1.]['evidence'],evidence_right=evid[n,1.1]['evidence']))
 for method in ['cubic','linear','pchip']:
  f=field(n,method);u=field(n,method,1.)
  raw=next(z for z in fixed if int(z['N'])==n and float(z['g'])==1.)
  for i,k in enumerate(['S','stress','phi','t']):
   chk.append(dict(N=n,method=method,key=k,err_matched=f(gs)[i]-float(a[k]),err_omit_1=u(1.)[i]-float(raw[k])))
rows.append(dict(N=14,g_path=g,S_path=high['S'],T_path=high['T'],phi_path=None,t_path=None,g_fixed=g,S_fixed=high['S'],T_fixed=high['T'],phi_fixed=None,t_fixed=None,g_root_check=high['g_at_T3'],S_root_check=high['S_at_T3'],dS=high['dS'],dT=high['dT'],dSdT=high['dSdT'],evidence_left='DMRG',evidence_right='fine14'))
save('paths',rows);save('checks',chk)
for a in chk:
 if a['N']==12 and a['key']=='S':print(a)
for k in ['S','stress','phi','t']:
 a=[r for r in chk if r['method']=='cubic' and r['key']==k]
 print(k,'max errors path and leave out g=1',*[max(abs(r[q]) for r in a) for q in ('err_matched','err_omit_1')])
for method in ['cubic','pchip','linear','cubic_A']:
 f=field(12,method)
 for res in dm[1:]:
  s,t1=res['S'],res['T']
  z=f(g); move=z[0]-matched_at(12,'S');size=s-z[0];net=s-matched_at(12,'S')
  assert abs(move+size-net)<1e-13
  geq=rootT(f,t1)
  decomp.append(dict(method=method,run=res['id'],g=g,S12=z[0],T12=z[1],S14=s,T14=t1,shift_g=move,shift_N=size,
      along=net,fraction=-move/size,g12equal=geq,S12equal=f(geq)[0],diff_equal=s-f(geq)[0],shift_N_Tunits=3*s/t1-3*z[0]/z[1]))
  if res['id']=='fine14':print(decomp[-1])
save('decomposition',decomp)
for left,right in [(8,10),(10,12),(8,12),(12,14)]:
 x,y=[next(r for r in rows if r['N']==i) for i in (left,right)]
 for k in (['S'] if right==14 else ['S','phi','t']):
  # If both endpoints change g, split the path at the same common coupling.
  l=x[k+'_path']; h=y[k+'_path']
  u=x[k+'_fixed']; w=y[k+'_fixed']
  derivs.append(dict(sizes=str(left)+'-'+str(right),key=k,net=h-l,fixed=w-u,retune=(u-l)+(h-w)))
save('steps',derivs)
print('8-12',derivs[-4:-1])
curv=[]
for offset in [0,1]:
 for col in ['g_path','g_root_check']:
  G={r['N']:r[col] for r in rows}
  slopes=[(G[n]-G[n-2])/math.log((n-offset)/(n-2-offset)) for n in [10,12,14]]
  lim=G[12]+slopes[1]*math.log((14-offset)/(12-offset))
  row=dict(offset=offset,method=col,slope_8_10=slopes[0],slope_10_12=slopes[1],slope_12_14=slopes[2],g14_limit=lim,excess=G[14]-lim)
  curv.append(row); print(row)
save('shape',curv)
tests=[]
for offset in [0,1]:
 for mode in ['cubic','pchip','linear','raw','DMRG12']:
  G={n: (matched_at(n,'g') if mode in ['raw','DMRG12'] else rootT(field(n,mode),3)) for n in [8,10,12]}
  if mode=='DMRG12':G[12]=dm[0]['g_at_T3']
  for res in dm[1:]:
   G[14]=res['g'] if mode=='raw' else res['g_at_T3']
   s1,s2,s3=[(G[n]-G[n-2])/math.log((n-offset)/(n-2-offset)) for n in [10,12,14]]
   pred=G[12]+s2*math.log((14-offset)/(12-offset))
   tests.append(dict(offset=offset,method=mode,run=res['id'],slope1=s1,slope2=s2,slope3=s3,g14_limit=pred,excess=G[14]-pred))
   assert s1<s2<s3
save("shape_sensitivity",tests)
for key in ('g14_limit','excess'):
 print(key,min(t[key] for t in tests),max(t[key] for t in tests))
print('fraction',min(a['fraction'] for a in decomp),max(a['fraction'] for a in decomp))
print('delta equal',min(a['diff_equal'] for a in decomp),max(a['diff_equal'] for a in decomp))
(D/'sources.json').write_text(json.dumps(dict(inputs={str(p):digest(p) for p in files},version=sys.version,numpy=np.__version__,scipy=scipy.__version__,cluster_snapshot=snapdata['at'],commit=snapdata['revision']),indent=2,ensure_ascii=False),encoding='utf8')

