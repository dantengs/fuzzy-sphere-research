"""Independent exact integer census: no H, numerical rank, or eigenvectors."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
import importlib.util,json,time,hashlib
HERE=Path(__file__).resolve().parent
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj
support=load('contract_support',HERE.parent/'stress_singlet_dimensions_20260921/count_dimensions.py')
tables=load('contract_tables',HERE.parent/'all_so_blocks_N9_N12_20260921/build_tables.py')
trace=support.trace
N=10
orbital=[Counter() for _ in range(N+1)];orbital[0][0]=1
for mode,m in enumerate(range(1-N,N,2)):
    for k in range(mode+1,0,-1):
        for old,v in orbital[k-1].items():orbital[k][old+m]+=v
@lru_cache(None)
def weight(a,b):
    result=Counter()
    if (2*N-a-b)%2:return result
    for k3 in range(N+1):
        k4=(2*N-a-b)//2-k3;k1=k3+a;k2=k4+b
        if all(0<=k<=N for k in (k1,k2,k3,k4)):
            row=Counter({0:1})
            for k in (k1,k2,k3,k4):row=support.convolve(row,orbital[k])
            result.update(row)
    return result
def multiplicity(L,a,b):
    return sum(s*(weight(a+x,b+y)[2*L]-weight(a+x,b+y)[2*L+2]) for (x,y),s in support.denominator.items())

def main():
    start=time.perf_counter();cw=tables.c_weights(N)
    p,x1,x2,x,ry=trace.dqcp_generators(N);c=trace.compose(p,ry);mw=trace.mode_weights(N)
    rows=[]
    for name,L,q,C,irrep,want in [('scalar',0,(0,0),1,(0,0),8270),('stress',2,(0,0),1,(0,0),38579),('descendant',1,(0,0),-1,(0,0),23138),('vector',0,(1,1),-1,(1,1),22242)]:
        gs=(c,x) if name=='vector' else (c,x1,x2,x)
        chars=(C,-1) if name=='vector' else (C,1,1,1)
        records=[]
        for mask in range(1<<len(gs)):
            g=trace.group_transform(gs,mask);factor=1
            for k,ch in enumerate(chars):
                if mask>>k&1:factor*=ch
            values=[]
            for M in (2*L,2*L+2):
                target=(2*N,M,*q)
                if mask==0:v=weight(*q)[M]
                elif g.ph:
                    v=trace.particle_hole_trace(g,mw,target,'character_burnside')
                    v2=trace.particle_hole_trace(g,mw,target,'generating_function')
                    assert v==v2,(name,mask,M,v,v2)
                else:
                    v=trace.number_trace_recursive(g,mw,target)
                    v2=trace.number_trace_forward(g,mw,target)
                    assert v==v2,(name,mask,M,v,v2)
                values.append(v)
            records.append(dict(mask=mask,character=factor,trace_M=values[0],trace_Mplus1=values[1],trace_L=values[0]-values[1]))
        numerator=sum(r['character']*r['trace_L'] for r in records)
        assert numerator%(1<<len(gs))==0
        full=weight(*q)[2*L]-weight(*q)[2*L+2]
        m=multiplicity(L,*irrep);ct=tables.c_multiplicity(cw,L,*irrep)
        assert (m+C*ct)%2==0
        reduced=(m+C*ct)//2
        assert reduced==want,(name,reduced,want)
        row=dict(sector=name,N=N,Ne=20,L=L,q=list(q),C=C,X=-1 if name=='vector' else 1,
                 X1=None if name=='vector' else 1,X2=None if name=='vector' else 1,
                 irrep_highest_weight=list(irrep),irrep_dimension=5 if name=='vector' else 1,
                 exact_L_fixed_weight_dimension=full,production_compact_dimension=numerator//(1<<len(gs)),
                 irrep_multiplicity_before_C=m,C_trace_in_multiplicity=ct,target_dimension=reduced,
                 internal_weight_character_multiplicity=1,discrete_traces=records)
        rows.append(row);print({k:v for k,v in row.items() if k!='discrete_traces'},flush=True)
    # Spinor X sends f1->f2,f2->f1,f3->f4,f4->f3.
    # Vector highest weight (1,1) in wedge^2(4) is e1 wedge e2, hence X=-1.
    # This state is symplectic-traceless because J12=0, and its weight is unique.
    J=[[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]]
    perms=[([2,1,0,3],[-1,1,1,1]),([0,3,2,1],[1,-1,1,1]),([1,0,3,2],[1,1,1,1])]
    for perm,fac in perms:
        assert all(fac[i]*fac[j]*J[perm[i]][perm[j]]==J[i][j] for i in range(4) for j in range(4))
    assert J[0][1]==0 and perms[2][0][:2]==[1,0]
    result=dict(N=N,scope='Exact whole-sector dimensions; not low-energy state budgets',rows=rows,
                checks=dict(nonidentity_traces_two_algorithms_exact=True,fresh_Weyl_counts_match_expected=True,
                            internal_X_generators_preserve_J=True,vector_q11_Xminus_keeps_one_copy=True),
                seconds=time.perf_counter()-start,trace_source=str(support.SOURCE),
                trace_source_sha256=hashlib.sha256(support.SOURCE.read_bytes()).hexdigest())
    (HERE/'sector_contract.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print('PASS',result['seconds'],flush=True)
if __name__=='__main__':main()
