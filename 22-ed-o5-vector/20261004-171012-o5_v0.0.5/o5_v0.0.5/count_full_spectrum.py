"""Exact integer inventory for the ENTIRE Ne=Norb=10 Hilbert space.
No eigensolver; counts must never be presented as computed eigenvalues.
"""
from pathlib import Path
import sys,json,math,time
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'o5_v0.0.1'))
from count_irreps import weights,DEN,dimension,check_full_character

def main():
    start=time.perf_counter();n=10;w=weights(n)
    maximum_L=max(k[0] for k in w)//2
    cartan=[];irreps=[]
    for L in range(maximum_L+1):
        for q1 in range(-n,n+1):
            for q2 in range(-n,n+1):
                for p in (0,1):
                    d=w.get((2*L,q1,q2,p),0)-w.get((2*L+2,q1,q2,p),0)
                    assert d>=0
                    if d:cartan.append(dict(L=L,q1=q1,q2=q2,p=p,dimension=d,magnetic_degeneracy=2*L+1))
        for a in range(n+1):
            for b in range(a+1):
                for p in (0,1):
                    m=sum(c*(w.get((2*L,a+x,b+y,p),0)-w.get((2*L+2,a+x,b+y,p),0)) for (x,y),c in DEN.items())
                    assert m>=0
                    if m:irreps.append(dict(Norb=n,L=L,lambda1=a,lambda2=b,parity=1-2*p,
                        irrep_dim=dimension(a,b),multiplicity=m))
    raw=math.comb(6*n,n)
    assert sum(r['dimension']*r['magnetic_degeneracy'] for r in cartan)==raw
    assert sum(r['multiplicity']*r['irrep_dim']*(2*r['L']+1) for r in irreps)==raw
    # Independent Kostant reconstruction checks EVERY (M,Q1,Q2,p), not just
    # the total dimension. Small integer dictionaries only; no Fock vectors.
    check_full_character(n,w,irreps)
    maximum_cartan=max(cartan,key=lambda r:r['dimension'])
    maximum_irrep=max(irreps,key=lambda r:r['multiplicity'])
    summary=dict(Norb=n,Ne=n,status='counted_not_diagonalized',full_hilbert_dimension=raw,
        L_range=[0,maximum_L],nonempty_cartan_blocks=len(cartan),nonempty_SO5_irrep_blocks=len(irreps),
        sum_cartan_block_dimensions=sum(r['dimension'] for r in cartan),
        sum_SO5_multiplicities=sum(r['multiplicity'] for r in irreps),
        largest_cartan_block=maximum_cartan,largest_SO5_multiplicity_block=maximum_irrep,
        largest_cartan_single_dense_Float64_matrix_TiB=maximum_cartan['dimension']**2*8/2**40,
        largest_SO5_single_dense_Float64_matrix_GiB=maximum_irrep['multiplicity']**2*8/2**30,
        raw_full_eigenvalue_list_Float64_GiB=raw*8/2**30,
        SO5_multiplicity_eigenvalue_list_Float64_MiB=sum(r['multiplicity'] for r in irreps)*8/2**20,
        total_dimension_checks='passed',full_character_Kostant_reconstruction='passed',
        dense_payload_scope='one explicit real matrix only; not a universal eigvals-only memory lower bound',
        execution='different L and internal blocks must be separate sequential processes',
        seconds=time.perf_counter()-start)
    (ROOT/'cartan_blocks.json').write_text(json.dumps(cartan,indent=2)+'\n')
    (ROOT/'so5_blocks.json').write_text(json.dumps(irreps,indent=2)+'\n')
    (ROOT/'full_inventory.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
