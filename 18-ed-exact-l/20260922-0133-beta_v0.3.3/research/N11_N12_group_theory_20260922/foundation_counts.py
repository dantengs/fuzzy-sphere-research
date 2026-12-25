"""Reuse verified integer irrep census; independently count local kernels and branching."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
import csv, hashlib, json, time
HERE=Path(__file__).resolve().parent
PRIOR=HERE.parent/'all_so_blocks_N9_N12_20260921'

@lru_cache(None)
def partition(x,y):
    if x<0:return 0
    return sum(1 for a in range(x+1) for c in range(x-a+1)
               if (x-a-c)%2==0 and y+a-c>=0 and (y+a-c)%2==0)

@lru_cache(None)
def irrep_weight(a,b,x,y):
    lam=(a+2,b+1)
    ans=sum((1 if p==(0,1) else -1)*sx*sy*
            partition(sx*lam[p[0]]-x-2,sy*lam[p[1]]-y-1)
            for p in permutations((0,1)) for sx,sy in product((-1,1),repeat=2))
    assert ans>=0
    return ans

def branch(a,b,m):
    r=irrep_weight(a,b,m,m)-irrep_weight(a,b,m+2,m)-irrep_weight(a,b,m,m+2)+irrep_weight(a,b,m+2,m+2)
    assert r>=0
    return r

def run(N,rows):
    weights=[Counter() for _ in range(N+1)]
    for mask in range(1<<N):
        weights[mask.bit_count()][sum(2*i-N+1 for i in range(N) if mask>>i&1)]+=1
    ms=[{J:a[J]-a[J+2] for J in range(N*N+1) if a[J]>a[J+2]} for a in weights]
    @lru_cache(None)
    def dim(a,b,J):
        if not(0<=a<=N and 0<=b<=N):return 0
        return sum(da*db for ja,da in ms[a].items() for jb,db in ms[b].items()
                   if abs(ja-jb)<=J<=ja+jb and (ja+jb-J)%2==0)
    def kernel(a,b,J,p=1):
        r=dim(a,b,J)-dim(a+p,b-p,J);assert r>=0
        return r
    blocks=[]
    for d in (0,1,2):
        for b in range(N-d+1):
            a=b+d
            for J in range(N*N+1):
                size=dim(a,b,J)
                if size:blocks.append(dict(key=[a,b,J],input=size,kernel=kernel(a,b,J),
                                           upto1=kernel(a,b,J,2) if d==0 else 0))
    def groups(L,rep,target=False):
        q1,q2,p1,p2=((1,1,1,1) if target else (0,0,1,1)) if rep=='singlet' else ((2,0,1,2) if target else (1,1,1,1))
        out=[]
        for n in range(N-q1+1):
            k=N-n-(q1+q2)//2
            if not 0<=k<=N-q2:continue
            for J in range(N*N+1):
                a=kernel(n+q1,n,J,p1)
                if not a:continue
                for K in range(max(0,J-2*L),min(N*N,J+2*L)+1):
                    if not abs(J-K)<=2*L<=J+K or (J+K-2*L)%2:continue
                    b=kernel(k+q2,k,K,p2)
                    if b:out.append(a*b)
        return out
    sectors=[];branching={}
    for name,L,rep,C in (('scalar',0,'singlet',1),('descendant',1,'singlet',-1),('stress',2,'singlet',1),('vector',0,'vector',-1)):
        comps=[];m=0 if rep=='singlet' else 1
        for r in rows:
            if int(r['N'])!=N or int(r['L'])!=L:continue
            a,b=int(r['highest_weight_a']),int(r['highest_weight_b']);k=branch(a,b,m)
            if k:comps.append(dict(highest_weight=[a,b],local_branch_multiplicity=k,
                full_SO5_multiplicity=int(r['SO_only_matrix_dimension']),
                C_plus_multiplicity=int(r['C_plus_matrix_dimension']),C_minus_multiplicity=int(r['C_minus_matrix_dimension']),
                casimir_numerator=a*(a+4)+b*(b+2),casimir_denominator=4))
        source=groups(L,rep);target=groups(L,rep,True)
        total=sum(c['local_branch_multiplicity']*c['full_SO5_multiplicity'] for c in comps)
        assert total==sum(source),(N,name,total,sum(source))
        wanted=next(r for r in rows if int(r['N'])==N and int(r['L'])==L and int(r['highest_weight_a'])==m and int(r['highest_weight_b'])==m)
        cfield='C_plus_multiplicity' if C==1 else 'C_minus_multiplicity'
        targetdim=int(wanted['C_plus_matrix_dimension' if C==1 else 'C_minus_matrix_dimension'])
        item=dict(sector=name,L=L,representation=rep,C=C,X=1 if rep=='singlet' else -1,
                  exact_final_target_dimension=targetdim,local_source_dimension=total,
                  root_target_dimension=sum(target),source_groups=len(source),target_groups=len(target),
                  max_source_group=max(source),max_target_group=max(target),branching_matches_local_integer_count=True)
        bd=dict(components=comps,total=total)
        if rep=='singlet':
            cx=sum(c[cfield] for c in comps if c['highest_weight'][0]%2==0)
            trace4=sum(c['full_SO5_multiplicity']*c['casimir_numerator'] for c in comps)
            assert trace4%4==0
            item['predicted_C_X_intermediate_dimension']=cx
            bd['predicted_FdagF_trace_before_characters']=trace4//4
        sectors.append(item);branching[f'{rep}_local_L{L}']=bd
    return dict(N=N,source='verified existing full SO5/C census plus independent local exterior-count and Kostant branch calculation',
        local_block_count=len(blocks),largest_local_input=max(b['input'] for b in blocks),
        largest_local_kernel=max(b['kernel'] for b in blocks),
        local_Q_payload_bytes=sum(8*b['input']*b['kernel'] for b in blocks),
        local_Q_upto1_payload_bytes=sum(8*b['input']*b['upto1'] for b in blocks),
        sectors=sectors,local_blocks=blocks,branching=branching)

def main():
    start=time.perf_counter()
    manifest=json.loads((PRIOR/'provenance.json').read_text(encoding='utf-8'))
    verified=[];missing=[]
    for f in manifest['files']:
        p=PRIOR/f['file']
        if not p.exists():
            missing.append(str(p));continue
        digest=hashlib.sha256(p.read_bytes()).hexdigest()
        assert digest==f['sha256'],str(p)
        verified.append(dict(file=str(p),sha256=digest,bytes=p.stat().st_size))
    with (PRIOR/'all_blocks.csv').open(encoding='utf-8-sig') as stream:rows=list(csv.DictReader(stream))
    result=dict(status='EXACT_COUNTS_AND_BRANCHING_ONLY',Hamiltonian_constructed=False,full_basis_constructed=False,
                reused_census_provenance=verified,missing_unused_prior_files=missing,
                cases=[run(N,rows) for N in (11,12)],seconds=time.perf_counter()-start)
    (HERE/'foundation_counts.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    for c in result['cases']:
        print({k:v for k,v in c.items() if k not in ('local_blocks','branching')},flush=True)
if __name__=='__main__':main()
