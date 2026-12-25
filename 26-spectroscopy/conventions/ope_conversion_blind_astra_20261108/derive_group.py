from pathlib import Path
import numpy as np, sympy as sy, json, csv
from scipy.linalg import eigh
OUT=Path(__file__).parent
N=5
# Orthonormal real symmetric-traceless basis under Frobenius inner product.
T=[]
for i in range(N):
 for j in range(i+1,N):
  q=np.zeros((N,N)); q[i,j]=q[j,i]=1/np.sqrt(2); T.append(q)
for k in range(1,N):
 q=np.zeros((N,N)); q[range(k),range(k)]=1/np.sqrt(k*(k+1)); q[k,k]=-k/np.sqrt(k*(k+1)); T.append(q)
T=np.array(T); Gv=[]; Gt=[]
for i in range(N):
 for j in range(i+1,N):
  g=np.zeros((N,N)); g[i,j]=1; g[j,i]=-1; Gv.append(g)
  Gt.append(np.einsum('aij,bij->ab',T,np.einsum('ij,bjk->bik',g,T)-np.einsum('bij,jk->bik',T,g)))
reps={'s':[np.zeros((1,1)) for g in Gv],'v':Gv,'t':Gt}
projectors={}; checks={}
for a,b in [('s','s'),('s','v'),('s','t'),('v','v'),('v','t'),('t','t')]:
 da=reps[a][0].shape[0]; db=reps[b][0].shape[0]
 gs=[np.kron(x,np.eye(db))+np.kron(np.eye(da),y) for x,y in zip(reps[a],reps[b])]
 cas=-sum(g@g for g in gs); vals,vecs=eigh(cas); items=[]
 for c in sorted(set(np.rint(vals).astype(int))):
  w=vecs[:,abs(vals-c)<1e-7]; p=w@w.T; d=w.shape[1]
  parity=None
  if a==b:
   swap=np.eye(da*db).reshape(da,db,da,db).transpose(1,0,2,3).reshape(da*db,da*db)
   parity=int(round(np.trace(swap@p)/d))
  projectors[a+b,c]=(p,d)
  items.append({'C2_standard':int(c),'dimension':d,'exchange':parity,'projector_idempotency':float(np.max(abs(p@p-p))),'casimir_error':float(np.max(abs(cas@p-c*p)))})
 checks[a+b]=items
# Compare crossing row spaces against author fixed equations, no old tables.
# Author's F/H coefficient matrices read directly from frozen AutoEqu.
r=sy.sqrt
AvF=sy.Matrix([[1,2*r(sy.Rational(2,7)),0],[0,r(sy.Rational(5,7)),1]])
AvH=sy.Matrix([[1,-r(sy.Rational(7,2))/2,r(sy.Rational(5,2))/2]])
AtF=sy.Matrix([[1,0,-r(10)/7,-sy.Rational(9,7),0,0],[0,1,-r(sy.Rational(5,7)),4*r(sy.Rational(2,7))/3,0,0],[0,0,-r(sy.Rational(2,7)),r(sy.Rational(5,7)),1,0],[0,0,2*r(22)/7,r(55)/21,0,1]])
AtH=sy.Matrix([[1,0,4*r(sy.Rational(2,5))/5,sy.Rational(3,5),-r(sy.Rational(7,5))/5,-3*r(sy.Rational(11,5))/5],[0,1,27/(5*r(35)),-3*r(sy.Rational(2,7))/5,6*r(sy.Rational(2,5))/5,-r(sy.Rational(154,5))/5]])
# actual vv A projector orientation can add an overall minus sign for real antisymmetric CGs
for pair,cs,AF,AH in [('vv',[0,10,6],AvF,AvH),('tt',[0,10,6,20,16,28],AtF,AtH)]:
 d=reps[pair[0]][0].shape[0]
 qs=[]
 for c in cs:
  p,dr=projectors[pair,c]; qs.append(p.reshape(d,d,d,d)/np.sqrt(dr))
 for kind,A,sign in [('F',AF,1),('H',AH,-1)]:
  # tensor C maps ijkl -> ilkj; only tensor permutation, no convention assumptions
  B=np.array([(q+sign*q.transpose(0,3,2,1)).reshape(-1) for q in qs]).T
  An=np.array(A,dtype=float)
  from itertools import product
  best=None
  for ss in product([1,-1],repeat=len(cs)-1):
   s=np.array([1,*ss]); Bs=B*s
   residual=np.linalg.norm(An-An@np.linalg.pinv(Bs,rcond=1e-10)@Bs)/np.linalg.norm(An)
   if best is None or residual<best[0]: best=(residual,s.tolist())
  checks[pair+'_'+kind+'_crossing_rowspace']={'relative_residual':best[0],'orientation_signs':best[1]}
(OUT/'group_projector_checks.json').write_text(json.dumps(checks,indent=2))
np.savez_compressed(OUT/'orthonormal_group_tensors.npz',T=T,**{f'{ab}_C2_{c}':p for (ab,c),(p,d) in projectors.items()})
print(json.dumps(checks,indent=2))


# Mixed v t v t crossing, with the two identical v legs exchanged.
AvtF=sy.Matrix([[1,5/(2*r(6)),0],[0,r(sy.Rational(7,6))/2,1]])
AvtH=sy.Matrix([[1,-2*r(6)/5,r(7)/5]])
qs=[projectors['vt',c][0].reshape(5,14,5,14)/np.sqrt(projectors['vt',c][1]) for c in [4,18,12]]
for kind,A,sign in [('F',AvtF,1),('H',AvtH,-1)]:
 B=np.array([(q+sign*q.transpose(2,1,0,3)).reshape(-1) for q in qs]).T
 An=np.array(A,dtype=float)
 checks['vt_'+kind+'_crossing_rowspace']={'relative_residual':float(np.linalg.norm(An-An@np.linalg.pinv(B,rcond=1e-10)@B)/np.linalg.norm(An))}
(OUT/'group_projector_checks.json').write_text(json.dumps(checks,indent=2))
print({k:v for k,v in checks.items() if k.startswith('vt_')})
