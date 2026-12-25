"""Reproduce a bounded direct-basis experiment, without cluster submission."""
import argparse
import gc
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
from pathlib import Path
import time
import numpy as np
from count_irreps import decompose
from direct_basis import CHANNELS,build_basis,verify_basis
from reduced_model import (atomic_json,save_basis,load_basis,assemble_reduced,
                           verify_action_and_solve,component_closure,relative_difference)
from oracle.term_action import TermOperator,hamiltonian_terms


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=4)
    ap.add_argument('--channels',nargs='+',choices=list(CHANNELS),default=list(CHANNELS))
    ap.add_argument('--L',nargs='+',type=int,default=[0,1,2])
    ap.add_argument('--basis-only',action='store_true')
    ap.add_argument('--basis-cache-mib',type=float,default=8)
    ap.add_argument('--rank-tol',type=float,default=1e-10)
    ap.add_argument('--output',type=Path,default=Path(__file__).parent/'results')
    args=ap.parse_args()
    if args.n<2 or args.n%2 or min(args.L)<0:
        ap.error('Norb must be even and >=2; L must be nonnegative')
    if not args.basis_only and args.n not in (4,6):
        ap.error('full-H exports are available for even Norb=4,6 only')
    rows,count_summary=decompose(args.n)
    results=[]
    u,h=.197,-.0985
    for channel in args.channels:
        a,b,p=CHANNELS[channel]
        for ell in args.L:
            start=time.perf_counter()
            expected=sum(r['multiplicity'] for r in rows
                         if (r['L'],r['lambda1'],r['lambda2'],r['parity'])==(ell,a,b,p))
            basis=build_basis(args.n,ell,channel,expected,rank_tol=args.rank_tol,
                              basis_cache_mib=args.basis_cache_mib)
            result=dict(Norb=args.n,L=ell,channel=channel,lambda1=a,lambda2=b,parity=p,
                        dimension=basis.dim,basis=basis.diagnostics,checks=verify_basis(basis))
            stem=f'n{args.n}_{channel}_L{ell}'
            checkpoint=args.output/'basis'/f'{stem}.json'
            result['basis_sha256']=save_basis(checkpoint,basis)
            restored=load_basis(checkpoint,basis_cache_mib=args.basis_cache_mib)
            if basis.dim:
                x=np.random.default_rng(13).normal(size=basis.dim)
                error=relative_difference(basis.lift(x),restored.lift(x))
                assert error<1e-12
                result['basis_reload_error']=error
            del restored
            if not args.basis_only:
                op=TermOperator(hamiltonian_terms(args.n,u,h),cache_size=1024)
                reduced,diagnostics=assemble_reduced(basis,op)
                result['operator']=diagnostics
                result['solve']=verify_action_and_solve(basis,reduced,op)
                result['component_closure']=component_closure(basis)
                result['U1'],result['h1']=u,h
                result['coupling_status']='benchmark_only_not_claimed_critical'
                result['operator_cache']=dict(op.cache_stats)
                del op,reduced
            result['basis_cache_final']=dict(peak_bytes=basis.states.peak,
                    budget_bytes=basis.states.budget,regenerations=basis.states.regenerations,
                    cache_hits=basis.states.hits)
            result['wall_seconds']=time.perf_counter()-start
            atomic_json(args.output/f'{stem}.json',result)
            results.append(result)
            print(f'{stem}: dimension={basis.dim}, seconds={result["wall_seconds"]:.3f}',flush=True)
            del basis
            gc.collect()
    atomic_json(args.output/f'summary_n{args.n}.json',dict(schema=1,mode='basis_only' if args.basis_only else 'basis_and_H',
                         character_count=count_summary,blocks=results))


if __name__=='__main__': main()
