"""Read-only bootstrap source use; independent component and exact invariant norms."""
from pathlib import Path
import sys, json, csv, hashlib
from itertools import combinations, combinations_with_replacement, permutations
import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parent
SOURCE=Path('X:/research/simBootstrap/tools')
sys.dont_write_bytecode=True
sys.path.insert(0,str(SOURCE))
import o5_stt_crossing as exact

# Orthonormal component STT2 basis.
E=[]
for i,j in combinations(range(5),2):
    e=np.zeros((5,5));e[i,j]=e[j,i]=1/np.sqrt(2);E.append(e)
for k in range(1,5):
    e=np.zeros((5,5))
    for i in range(k):e[i,i]=1/np.sqrt(k*(k+1))
    e[k,k]=-k/np.sqrt(k*(k+1));E.append(e)
E=np.array(E)
S=[]
for inds in combinations_with_replacement(range(5),4):
    perms=set(permutations(inds));e=np.zeros((5,5,5,5))
    for p in perms:e[p]=1/np.sqrt(len(perms))
    S.append(e)
S=np.array(S)
trace=np.trace(S,axis1=1,axis2=2).reshape(70,25).T
_,sing,vh=np.linalg.svd(trace,full_matrices=True)
assert np.sum(sing>1e-12)==15
U=np.einsum('as,sijkl->aijkl',vh[15:],S)
assert np.max(abs(U.reshape(55,625)@U.reshape(55,625).T-np.eye(55)))<1e-12
assert np.max(abs(np.trace(U,axis1=1,axis2=2)))<1e-12
K222=np.einsum('aij,bjk,cki->abc',E,E,E,optimize=True)
K224=np.einsum('aij,bkl,cijkl->abc',E,E,U,optimize=True)
K442=np.einsum('aijkd,bijke,cde->abc',U,U,E,optimize=True)
G=np.einsum('aijkl,bij,ckl->abc',U,E,E,optimize=True)
K444=np.einsum('aij,bjk,cki->abc',G,G,G,optimize=True)
norms_numeric={'112':14.,'222':float(np.sum(K222*K222)),
    '224':float(np.sum(K224*K224)),'442':float(np.sum(K442*K442)),
    '444':float(np.sum(K444*K444)),'044':55.,'022':14.,'011':5.,'000':1.}
rows=[]
dim={0:1,1:5,2:14,4:55}
baseline=sp.root(14,4)/sp.sqrt(5)
for channel in ['112','011','000','022','222','044','442','224','444']:
    a,b,c=map(int,channel)
    powers=((a+b-c)//2,(a+c-b)//2,(b+c-a)//2)
    poly=exact.x(1,2)**powers[0]*exact.x(1,3)**powers[1]*exact.x(2,3)**powers[2]
    norm2=exact.tensor_norm_squared(poly,(a,b,c,0))
    assert abs(float(norm2)-norms_numeric[channel])<1e-9
    # The actual generator's three-leg-plus-singlet channel fixes the remaining
    # invariant sign: its CN tensor must be +K/||K|| in our trace convention.
    channels=exact.default_projector_channels((a,b,c,0))
    assert len(channels)==1
    source_poly=exact.channel_polynomial(channels[0],exact.invariant_basis((a,b,c,0)))
    assert sp.simplify(source_poly/sp.sqrt(dim[c])-poly/sp.sqrt(norm2))==0
    factor=sp.sqrt(norm2)/sp.root(dim[a]*dim[b]*dim[c],4)
    ratio=sp.simplify(factor/baseline)
    rows.append({'channel':channel,'trace_invariant_norm_squared':str(norm2),
        'component_norm_squared':norms_numeric[channel],
        'absolute_beta_over_trace_f':str(sp.simplify(factor)),
        'ratio_conversion_over_vvt':str(ratio),'ratio_conversion_numeric':float(ratio)})
    print(channel,norm2,'ratio factor',ratio,float(ratio),flush=True)
report={'convention':'bootstrap component 2pt metric delta/sqrt(dim); identity block coefficient 1',
    'formula':'beta_abc=f_trace_abc*norm(K_abc)/(d_a*d_b*d_c)^(1/4)',
    'verification':'exact harmonic-polynomial Gaussian norm agrees with independent component STF bases; source three-leg-plus-singlet CN tensors have positive trace-invariant phase',
    'source_sha256':hashlib.sha256((SOURCE/'o5_stt_crossing.py').read_bytes()).hexdigest(),
    'channels':rows}
(ROOT/'bridge_verification.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
factors={r['channel']:r['ratio_conversion_numeric'] for r in rows}
# User-supplied rounded table: preserve its precision/source instead of claiming raw data.
raw=[(5,2.11197,5.49855,.78573,2.82354),(6,1.99422,4.99468,.89867,2.60353),
     (7,1.90912,4.66016,.97344,2.45903),(8,1.84818,4.42636,1.02677,2.35816),
     (9,1.80420,4.25670,1.06685,2.28461),(10,1.77230,4.13018,1.09819,2.22922),
     (11,1.74905,4.03369,1.12347,2.18640)]
converted=[]
for n,qs,qt,ttq,ttt in raw:
    converted.append(dict(N=n,t4t4s_over_vvt=qs*factors['044'],t4t4t_over_vvt=qt*factors['442'],
        abs_ttt4_over_vvt=ttq*factors['224'],ttt_over_vvt=ttt*factors['222']))
with (ROOT/'N5_N11_bootstrap_convention.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=converted[0]);w.writeheader();w.writerows(converted)
print(json.dumps(converted,indent=2))
import tomllib
stage1=ROOT.parent/'t4_operator_20261015'/'local_results'
new444=[]
for n in range(4,8):
    a=tomllib.loads((stage1/f'N{n}'/'stage1_audit.toml').read_text())
    new444.append({'N':n,'fuzzy_trace_ratio444':a['O_lambda444_over_vvt'],
        'bootstrap_ratio444':a['O_lambda444_over_vvt']*factors['444']})
with (ROOT/'N4_N7_444_bootstrap_convention.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=new444[0]);w.writeheader();w.writerows(new444)
print('new444',new444)
