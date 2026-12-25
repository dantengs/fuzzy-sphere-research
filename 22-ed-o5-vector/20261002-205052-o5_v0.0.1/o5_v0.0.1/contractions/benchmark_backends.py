"""Isolated-process build comparison on an identical complete N6 singlet block."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import argparse
import json
import subprocess
import time
from benchmark_memory import rss


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--backend',choices=['legacy','contraction'])
    ap.add_argument('--cache-mib',type=float,default=16)
    args=ap.parse_args()
    if args.backend:
        from contractions.coupled_basis import build_contracted_basis
        from direct_basis import build_basis
        before=rss()
        t=time.perf_counter()
        if args.backend=='legacy':
            basis=build_basis(6,0,'singlet',22,basis_cache_mib=8)
            data=dict(basis_representation='recipes_with_cached_Fock_expansions',
                      diagnostics=basis.diagnostics)
        else:
            basis=build_contracted_basis(6,0,'singlet',kernel_mib=args.cache_mib,max_seconds=120)
            data=dict(basis_representation='pair_product_polynomials_no_Fock_expansion',
                      diagnostics=basis.diagnostics)
        data.update(backend=args.backend,Norb=6,L=0,channel='singlet',dimension=basis.dim,
                    seconds=time.perf_counter()-t,baseline_process=before,peak_process=rss(),
                    configured_contraction_cache_mib=args.cache_mib if args.backend=='contraction' else None)
        print(json.dumps(data))
        return
    rows=[]
    for backend,budget in [('legacy',8),('contraction',16),('contraction',1),('contraction',.125)]:
        cmd=[sys.executable,__file__,'--backend',backend,'--cache-mib',str(budget)]
        result=json.loads(subprocess.check_output(cmd,text=True))
        rows.append(result)
        print(backend,budget,result['seconds'],result['peak_process'],flush=True)
    from reduced_model import atomic_json
    atomic_json(Path(__file__).parent/'results/backend_comparison.json',
                dict(scope='same N6 L0 singlet complete basis build; isolated processes; single trial',cases=rows))


if __name__=='__main__': main()
