"""Decisive independent and boundary checks for the direct-basis backend."""
import json
from pathlib import Path
import tempfile
import numpy as np
from sympy import S
from sympy.physics.wigner import clebsch_gordan
from direct_basis import cg,build_basis,verify_basis
from reduced_model import save_basis,load_basis,relative_difference,atomic_json


def main():
    checks={}
    max_cg=0.
    for j1,j2,j in [(3,3,0),(3,3,4),(4,4,4),(4,8,6),(5,5,10)]:
        for m1 in range(-j1,j1+1,2):
            for m2 in range(-j2,j2+1,2):
                m=m1+m2
                ref=float(clebsch_gordan(S(j1)/2,S(j2)/2,S(j)/2,S(m1)/2,S(m2)/2,S(m)/2))
                max_cg=max(max_cg,abs(cg(j1,m1,j2,m2,j,m)-ref))
    assert max_cg<1e-13
    checks['independent_sympy_CG_max_error']=max_cg
    p=Path(__file__).parent
    reference=json.loads((p/'oracle/n4_spectra.json').read_text())
    max_spec=0.
    for row in reference['rows']:
        got=json.loads((p/'results/n4'/f'n4_{row["channel"]}_L{row["L"]}.json').read_text())
        assert got['U1']==reference['U1'] and got['h1']==reference['h1']
        assert got['dimension']==len(row['eigenvalues'])
        error=float(np.max(np.abs(np.array(row['eigenvalues'])-got['solve']['energies']),initial=0))
        max_spec=max(max_spec,error)
    assert max_spec<1e-10
    checks['N4_all_12_blocks_full_spectrum_max_error']=max_spec

    warm=build_basis(6,0,'singlet',22,basis_cache_mib=8,rank_tol=1e-10)
    cold=build_basis(6,0,'singlet',22,basis_cache_mib=.05,rank_tol=1e-8)
    verify_basis(cold)
    assert warm.labels==cold.labels
    x=np.random.default_rng(71).normal(size=22)
    checks['small_cache_and_rank_tolerance_state_error']=relative_difference(warm.lift(x),cold.lift(x))
    assert checks['small_cache_and_rank_tolerance_state_error']<1e-12
    assert cold.states.peak<=cold.states.budget
    assert cold.states.regenerations>0
    checks['forced_basis_cache_peak_bytes']=cold.states.peak
    checks['forced_basis_cache_budget_bytes']=cold.states.budget
    checks['forced_basis_regenerations']=cold.states.regenerations
    checks['N4_adjoint_L0_empty']=build_basis(4,0,'adjoint10',0).dim==0
    path=p/'results/corruption_probe/basis.json'
    save_basis(path,warm)
    restored=load_basis(path)
    assert relative_difference(warm.lift(x),restored.lift(x))<1e-12
    path.write_bytes(path.read_bytes()+b' ')
    try:
        load_basis(path)
    except ValueError as e:
        checks['corrupt_checkpoint_rejected']='SHA-256' in str(e)
    else: raise AssertionError('corruption not rejected')
    assert checks['corrupt_checkpoint_rejected']
    try:
        build_basis(4,-1,'singlet',0)
    except ValueError:
        checks['negative_L_rejected']=True
    else: raise AssertionError('negative L accepted')
    try:
        build_basis(4,0,'singlet',1)
    except ValueError:
        checks['incorrect_dimension_rejected']=True
    else: raise AssertionError('incorrect character multiplicity accepted')
    atomic_json(p/'results/regressions.json',checks)
    print(json.dumps(checks,indent=2))


if __name__=='__main__': main()
