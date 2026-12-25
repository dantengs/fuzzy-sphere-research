"""Integer-only costs for proposed exact segmentations; not runtime benchmarks."""
from collections import defaultdict
from pathlib import Path
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'o5_v0.0.1'))
from count_irreps import weights,decompose


def local_counts(n,flavours):
    dp=[defaultdict(int) for _ in range(n+1)]
    dp[0][0,0,0]=1
    used=0
    for m in range(1-n,n,2):
        for charge,parity in flavours:
            for k in range(min(used,n-1),-1,-1):
                for (mz,q,p),count in dp[k].items():
                    dp[k+1][mz+m,q+charge,p^parity]+=count
            used+=1
    return [dp[k].get(((n-1)*k%2,0,0),0) for k in range(n+1)]


def main():
    local=[];global_rows=[]
    for n in (4,6,8,10):
        a2=local_counts(n,[(1,0),(-1,0)])
        c2=local_counts(n,[(0,1),(0,0)])
        a3=local_counts(n,[(1,0),(-1,0),(0,0)])
        c1=local_counts(n,[(0,0)])
        local.append(dict(Norb=n,two_plus_two_plus_two=dict(A_B_max_parent=max(a2),C_even_vector_parity_max_parent=max(c2)),
                 three_plus_two_plus_one=dict(A_SO3_Cartan_zero_max_parent=max(a3),B_SO2_zero_max_parent=max(a2),C_scalar_max_parent=max(c1)),
                 scope='Ne_seg0..Norb; representative lowest |M|; Q1=Q2=0,P=+; before local L/Casimir diagonalization'))
        w=weights(n)
        def fixed_l(q1,q2): return w.get((0,q1,q2,0),0)-w.get((2,q1,q2,0),0)
        _,summary=decompose(n)
        global_rows.append(dict(Norb=n,L=0,P=1,zero_Cartan_dim=fixed_l(0,0),
                      SO3_flavour_singlet_Q2_zero_dim=fixed_l(0,0)-fixed_l(1,0),
                      full_O5_singlet_dim=summary['S_L0']))
    root=Path(__file__).parent
    for name,rows in [('segment_parent_dimensions.json',local),('subgroup_dimensions.json',global_rows)]:
        (root/name).write_bytes((json.dumps(rows,indent=2)+'\n').encode())
    print(json.dumps(dict(local=local,global_dimensions=global_rows),indent=2))


if __name__=='__main__':main()
