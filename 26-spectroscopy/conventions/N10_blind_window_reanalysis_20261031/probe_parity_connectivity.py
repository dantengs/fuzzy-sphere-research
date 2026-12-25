"""Probe exact-symmetry sector label propagation; no classification threshold tuning."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
import csv,json,re
import numpy as np
R=Path(__file__).resolve().parent
OLD=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/inputs')
par=list(csv.DictReader((OLD/'physics_Nle11_20261023/N10/parity.csv').open(encoding='utf8')))

def load(tag):
 d=json.loads((R/'exports'/tag/'N10/meta.json').read_text(encoding='utf8'));co=np.array(d['calibration']['coefficients']);es={}
 for e in d['edges']:
  nt,ns=e['nt'],e['ns'];v=np.fromfile(R/'exports'/tag/'N10'/e['bin'],dtype='<f8');M=co[0]*v[:nt*ns].reshape(nt,ns,order='F')+co[1]*v[nt*ns:2*nt*ns].reshape(nt,ns,order='F')
  es[(e['a'],e['b'],e['li'],e['lf'])]=(e,M)
 return d,es
out=[]
for tag in ['S0','T2','W1','W2']:
 d,es=load(tag)
 for key,b in d['blocks'].items():
  a,bb,L=map(int,re.findall(r'\d+',key));E=np.array(b['energy']);C=np.array(b['c2']);X=np.array(b['x']);P=np.zeros(len(E),int)
  ref=[x for x in par if int(x['sA'])==a and int(x['sB'])==bb and int(x['L'])==L]
  for i,(en,c,x) in enumerate(zip(E,C,X)):
   v={int(q['P']) for q in ref if abs(float(q['energy'])-en)<1e-8 and abs(float(q['C2'])-c)<1e-5 and int(q['X'])==x}
   if len(v)==1:P[i]=next(iter(v))
  req=[1] if L==0 else [L-1,L,L+1]
  if any((a,bb,L,lf) not in es for lf in req):continue
  for c in sorted(set(np.round(C).astype(int))):
   g=np.array([i for i in np.where(abs(C-c)<1e-5)[0] if all(E[i]<(np.inf if es[(a,bb,L,lf)][0]['target_frontier'] is None else es[(a,bb,L,lf)][0]['target_frontier'])-es[(a,bb,L,lf)][0]['energy_atol'] for lf in req)])
   if not len(g):continue
   K2=np.zeros((len(g),len(g)))
   for lf in req:
    e,M=es[(a,bb,L,lf)];ti=np.where(abs(np.array(e['target_C2'])-c)<1e-5)[0];K=M[np.ix_(ti,g)]*(np.array(e['target_E'])[ti,None]<E[g][None,:]-e['energy_atol']);K2+=(2*lf+1)/(2*L+1)*(K.T@K)
   pp=P[g];xx=X[g];known=pp!=0;forbidden=known[:,None]&known[None,:]&(pp[:,None]!=pp[None,:]);noise=float(np.max(abs(K2[forbidden]),initial=0));tol=max(1e-8,100*noise)
   adj=(abs(K2)>tol)&(xx[:,None]==xx[None,:]);seen=set();assigned=pp.copy();conflicts=0;unanchored=0
   for i in range(len(g)):
    if i in seen:continue
    comp={i};stack=[i];seen.add(i)
    while stack:
     k=stack.pop()
     for n in np.where(adj[k])[0]:
      if int(n) not in seen:seen.add(int(n));comp.add(int(n));stack.append(int(n))
    anchors=set(pp[list(comp)])-{0}
    if len(anchors)>1:conflicts+=1
    elif len(anchors)==1:assigned[list(comp)]=next(iter(anchors))
    else:unanchored+=len(comp)
   if c in [2,3,5,9,14]:out.append(dict(tag=tag,block=key,C2=int(c),guarded=len(g),anchor_known=int(known.sum()),derived_known=int(np.sum(assigned!=0)),unanchored=unanchored,conflicts=conflicts,known_cross_P_noise=noise,propagation_tolerance=tol))
(R/'parity_connectivity_probe.json').write_text(json.dumps(out,indent=2)+'\n')
for x in out:
 if x['C2'] in [5,9,14] and x['block'] in ['s0_s0_L2','s1_s1_L2','s1_s1_L1']:print(x)
print('all conflicts',sum(x['conflicts'] for x in out),'unanchored',sum(x['unanchored'] for x in out),flush=True)
