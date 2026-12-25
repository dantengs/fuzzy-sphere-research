"""Independent integer N8 dimensions; no many-body matrix construction."""
from collections import Counter
from pathlib import Path
import json
N=8
weights=[Counter() for _ in range(N+1)]
for bits in range(1<<N):
    weights[bits.bit_count()][sum(2*i-(N-1) for i in range(N) if bits>>i&1)]+=1
multiplets=[{J:a[J]-a[J+2] for J in range(N*N+1) if a[J]>a[J+2]} for a in weights]
def dim(n,k,J):
    if not (0<=n<=N and 0<=k<=N):return 0
    return sum(a*b for j,a in multiplets[n].items() for l,b in multiplets[k].items()
        if abs(j-l)<=J<=j+l and (j+l-J)%2==0)
full={(n,J):dim(n,n,J) for n in range(N+1) for J in range(0,N*N+1,2)}
local={key:v-dim(key[0]+1,key[0]-1,key[1]) for key,v in full.items()}
def coupled(t):
    return sum(a*t.get((N-n,K),0) for (n,J),a in t.items()
        for K in range(0,N*N+1,2) if abs(J-K)<=4<=J+K)
assert coupled(full)==124068
assert all(v>=0 for v in local.values())
result=dict(N=N,L=2,old_exact_L_q00=coupled(full),local_SO4_singlet_before_C_X=coupled(local),
    largest_local_input=max(full.values()),largest_local_kernel=max(local.values()),
    blocks=[dict(n=n,two_J=J,input_dimension=d,singlet_dimension=local[n,J]) for (n,J),d in full.items() if d])
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print({k:v for k,v in result.items() if k!='blocks'})
