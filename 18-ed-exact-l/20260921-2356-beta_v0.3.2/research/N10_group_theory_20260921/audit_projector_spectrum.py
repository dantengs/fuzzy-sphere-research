"""Exact small tensor-representation X checks, then full N10 spectrum ledger."""
from pathlib import Path
from itertools import product,combinations
from fractions import Fraction as Q
from collections import defaultdict
import json
HERE=Path(__file__).resolve().parent
# Vector5 basis: e12,e14,e23,e34,e13-e24 in wedge^2(spinor4).
wt=[(1,1),(1,-1),(-1,1),(-1,-1),(0,0)]
T={2:(0,-1),3:(1,1)};A={1:(0,1),3:(2,-1)}
X={0:(0,-1),1:(2,1),2:(1,1),3:(3,-1),4:(4,-1)}
metric={(0,3):1,(3,0):1,(1,2):1,(2,1):1,(4,4):2}
# This metric is the SO5-invariant contraction in the stated vector basis.
F={2:(4,1),4:(1,-2)}
for op in (T,A,F):
    for i,j in product(range(5),repeat=2):
        left=op[i][1]*metric.get((op[i][0],j),0) if i in op else 0
        right=op[j][1]*metric.get((i,op[j][0]),0) if j in op else 0
        assert left+right==0
def kernel(mat,n):
    M=[[Q(x) for x in r] for r in mat if any(r)];piv=[];r=0
    for j in range(n):
        p=next((i for i in range(r,len(M)) if M[i][j]),None)
        if p is None:continue
        M[r],M[p]=M[p],M[r];v=M[r][j];M[r]=[x/v for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][j]:
                v=M[i][j];M[i]=[x-v*y for x,y in zip(M[i],M[r])]
        piv.append(j);r+=1
    out=[]
    for f in set(range(n))-set(piv):
        v=[Q(0)]*n;v[f]=1
        for i,p in enumerate(piv):v[p]=-M[i][f]
        out.append(v)
    return out
def check_rep(kind,k,q):
    n=k if kind=='spherical' else k+1
    basis=[w for w in product(range(5),repeat=n) if tuple(sum(wt[i][a] for i in w) for a in (0,1))==q]
    idx={w:i for i,w in enumerate(basis)};rows=[]
    def relation(items):
        row=[0]*len(basis)
        for w,c in items:row[idx[w]]+=c
        rows.append(row)
    for w in basis:
        for i in range((n-1) if kind=='spherical' else (k-1)):
            v=list(w);v[i],v[i+1]=v[i+1],v[i];relation([(w,1),(tuple(v),-1)])
        if kind=='hook':
            assert k==2
            relation([(w,1),((w[0],w[2],w[1]),1),((w[1],w[2],w[0]),1)])
    for i,j in combinations(range(n),2):
        rr=defaultdict(lambda:[0]*len(basis))
        for c,w in enumerate(basis):
            v=metric.get((w[i],w[j]),0)
            if v:rr[tuple(a for l,a in enumerate(w) if l not in (i,j))][c]+=v
        rows.extend(rr.values())
    for op in (T,A):
        rr=defaultdict(lambda:[0]*len(basis))
        for c,w in enumerate(basis):
            for i,a in enumerate(w):
                if a in op:
                    b,s=op[a];v=list(w);v[i]=b;rr[tuple(v)][c]+=s
        rows.extend(rr.values())
    ker=kernel(rows,len(basis));assert len(ker)==1,(kind,k,q,len(ker))
    v=ker[0];xv=[Q(0)]*len(v)
    for c,w in enumerate(basis):
        out=tuple(X[a][0] for a in w);sgn=1
        for a in w:sgn*=X[a][1]
        xv[idx[out]]+=sgn*v[c]
    expected=(-1)**k if kind=='spherical' else (-1)**(k+1)
    assert xv==[expected*a for a in v],(kind,k,q)
    return dict(kind=kind,k=k,q=list(q),weight_space_columns=len(basis),exact_local_highest_dimension=1,X_eigenvalue=expected)
checks=[check_rep('spherical',k,q) for k in (1,2,3) for q in ((0,0),(1,1))]
checks.append(check_rep('hook',2,(1,1)))
data=json.loads((HERE/'local_branching.json').read_text());spectra={}
for name,block in data.items():
    vector=name.startswith('vector');L=int(name[-1]);C=-1 if vector or L==1 else 1
    field='C_plus_multiplicity' if C==1 else 'C_minus_multiplicity';rows=[];grouped=defaultdict(int)
    for row in block['components']:
        a,b=row['highest_weight'];assert row['local_branch_multiplicity']==1
        assert (a==b) or (vector and a==b+2)
        x=(-1)**a;keep=x==(-1 if vector else 1);m=row[field] if keep else 0
        c=Q(a*(a+4)+b*(b+2),4)
        rows.append(dict(highest_weight=[a,b],X=x,C=C,C_multiplicity=row[field],retained_multiplicity=m,Casimir=str(c)))
        if m:grouped[str(c)]+=m
    spectra[name]=dict(C=C,X=-1 if vector else 1,total=sum(grouped.values()),casimir_multiplicities=dict(sorted(grouped.items(),key=lambda z:Q(z[0]))),all_irrep_checks=rows)
result=dict(status='PASS_EXACT_SMALL_REPRESENTATIONS_AND_FULL_SPECTRUM_LEDGER',small_representation_checks=checks,spectra=spectra,
    scope='No global matrices or solver; small exact tensor models and complete per-irrep N10 branching ledger')
(HERE/'projector_spectrum_audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:{'total':v['total'],'spectrum':v['casimir_multiplicities']} for k,v in spectra.items()},indent=2))
