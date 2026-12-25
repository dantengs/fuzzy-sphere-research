"""Cache, resource-boundary and no-Fock guard regressions."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from contractions.coupled_basis import CoupledEngine,build_contracted_basis
from contractions.run_decomposition import ForbidFock
from reduced_model import atomic_json


def main():
    with ForbidFock():
        a=build_contracted_basis(4,0,'singlet',kernel_mib=16)
        b=build_contracted_basis(4,0,'singlet',kernel_mib=0,tree_cache_mib=0,rank_tol=1e-8)
        assert a.labels==b.labels
        error=float(np.max(np.abs(a.gram-b.gram)))
        assert error<1e-12
        assert b.engine.kernel.stats()['cache_peak_accounted_bytes']==0
    checks=dict(disabled_cache_Gram_error=error,production_Fock_guard_passed=True)
    for label,args,kwargs,kind in [
        ('negative_L',(4,-1,'singlet'),{},ValueError),
        ('odd_N',(5,0,'singlet'),{},ValueError),
        ('unsupported_channel',(4,0,'pseudoscalar'),{},ValueError),
        ('wrong_rank_tolerance',(4,0,'singlet'),{'rank_tol':0},ValueError),
        ('dense_Gram_cap',(6,0,'singlet'),{'max_dim':1},MemoryError),
        ('time_budget',(6,0,'singlet'),{'max_seconds':1e-9},TimeoutError)]:
        try: build_contracted_basis(*args,**kwargs)
        except kind: checks[label+'_rejected']=True
        else: raise AssertionError(label)
    e=CoupledEngine(4,max_poly_terms=1)
    try: e.expand((('vv',2),('vv',2),0),0)
    except MemoryError: checks['CG_support_cap_rejected']=True
    else: raise AssertionError('support cap not enforced')
    checks['empty_valid_block']=build_contracted_basis(4,0,'adjoint10').dim==0
    atomic_json(Path(__file__).parent/'results/boundary_checks.json',checks)
    print(checks)


if __name__=='__main__': main()
