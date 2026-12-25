"""Exact N10 internal branching counts via rank-two Kostant formula.
This checks which full SO5 irreps remain in the local-kernel intermediate space.
It does not build the final SO5 basis.
"""
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import csv,json

@lru_cache(None)
def partition(x,y):
    if x<0:return 0
    count=0
    # roots: (1,-1), (0,2), (1,1), (2,0)
    for a in range(x+1):
        for c in range(x-a+1):
            if (x-a-c)%2:continue
            rem=y+a-c
            if rem>=0 and rem%2==0:count+=1
    return count

@lru_cache(None)
def weight(a,b,x,y):
    lam=(a+2,b+1);ans=0
    for p in permutations((0,1)):
        parity=1 if p==(0,1) else -1
        for sx,sy in product((-1,1),repeat=2):
            ans+=parity*sx*sy*partition(sx*lam[p[0]]-x-2,sy*lam[p[1]]-y-1)
    assert ans>=0,(a,b,x,y,ans)
    return ans

def branching(a,b,m):
    r=weight(a,b,m,m)-weight(a,b,m+2,m)-weight(a,b,m,m+2)+weight(a,b,m+2,m+2)
    assert r>=0
    return r

here=Path(__file__).resolve().parent
with (here.parent/'all_so_blocks_N9_N12_20260921/all_blocks.csv').open(encoding='utf-8-sig') as f:
    rows=[r for r in csv.DictReader(f) if r['N']=='10']
result={}
expected={('singlet_local',0):160916,('singlet_local',1):469958,('singlet_local',2):773826,('vector_local',0):394570}
for (name,L),target in expected.items():
    m=0 if name=='singlet_local' else 1
    components=[]
    for r in rows:
        if int(r['L'])!=L:continue
        a,b=int(r['highest_weight_a']),int(r['highest_weight_b'])
        k=branching(a,b,m)
        if k:
            components.append(dict(highest_weight=[a,b],local_branch_multiplicity=k,
                SO5_casimir=(a*(a+4)+b*(b+2))/4,full_SO5_multiplicity=int(r['SO_only_matrix_dimension']),
                C_plus_multiplicity=int(r['C_plus_matrix_dimension']),C_minus_multiplicity=int(r['C_minus_matrix_dimension'])))
    total=sum(c['local_branch_multiplicity']*c['full_SO5_multiplicity'] for c in components)
    assert total==target,(name,L,total,target)
    result[f'{name}_L{L}']=dict(total=total,components=components)
    if name=='singlet_local':
        # X is the SO4-pair exchange. In the spherical (k,k) representation
        # its unique SO4 scalar has parity (-1)^k. Local coefficient code
        # independently checks the actual fermion convention.
        cfield='C_minus_multiplicity' if L==1 else 'C_plus_multiplicity'
        result[f'{name}_L{L}']['predicted_C_X_plus_dimension']=sum(c[cfield] for c in components if c['highest_weight'][0]%2==0)
        result[f'{name}_L{L}']['predicted_FdagF_trace_before_characters']=sum(c['full_SO5_multiplicity']*c['SO5_casimir'] for c in components)
(here/'local_branching.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
