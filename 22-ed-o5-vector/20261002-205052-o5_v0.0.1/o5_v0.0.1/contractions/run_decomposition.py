"""Small physical SO(3) x O(5) decomposition and independent old-backend check."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse
import gc
import time
import numpy as np
from direct_basis import CHANNELS
from contractions.coupled_basis import build_contracted_basis
from reduced_model import atomic_json
from benchmark_memory import rss


def reference_checks(basis):
    """Test-only Fock expansion, outside construction and timed separately."""
    from direct_basis import PairCache,evaluate,inner,norm,DirectBasis,verify_basis
    from oracle.term_action import TermOperator,load_model
    start=time.perf_counter()
    cache=PairCache(basis.n)
    states=[]
    norm_error=0.
    for label,magnitude in zip(basis.labels,basis.norms):
        raw=evaluate(label,basis.ell,cache,{})
        norm_error=max(norm_error,abs(norm(raw)-magnitude))
        states.append({k:v/magnitude for k,v in raw.items()})
    old=DirectBasis(basis.n,basis.ell,basis.channel,states,basis.labels,basis.chol,{})
    old_gram=old.gram()
    gram_error=float(np.max(np.abs(old_gram-basis.gram),initial=0))
    checks=verify_basis(old)
    if basis.n in (4,6):
        field=TermOperator(load_model(basis.n)['field'],cache_size=0)
        fock_field=np.zeros((basis.dim,basis.dim),complex)
        for j,state in enumerate(states):
            applied=field(state)
            for i,bra in enumerate(states): fock_field[i,j]=inner(bra,applied)
        field_error=float(np.max(np.abs(fock_field-basis.field_matrix()),initial=0))
    else: field_error=None
    if gram_error>1e-9 or norm_error>1e-9 or (field_error is not None and field_error>1e-9):
        raise ArithmeticError(f'contraction/Fock mismatch {gram_error=} {norm_error=} {field_error=}')
    return dict(test_only_Fock_reference=True,seconds=time.perf_counter()-start,
                max_Gram_entry_error=gram_error,max_candidate_norm_error=norm_error,
                max_field_entry_error=field_error,highest_weight_checks=checks)


class ForbidFock:
    """Fail immediately if the production build falls back to the old expansion."""
    def __enter__(self):
        import direct_basis as old
        self.old=old
        self.saved={name:getattr(old,name) for name in ('evaluate','wedge_accumulate','apply_one_body')}
        self.raw=old.PairCache.raw_pair
        def forbidden(*args,**kwargs): raise AssertionError('Fock expansion called inside contraction build')
        for name in self.saved: setattr(old,name,forbidden)
        old.PairCache.raw_pair=forbidden
    def __exit__(self,*args):
        for name,value in self.saved.items(): setattr(self.old,name,value)
        self.old.PairCache.raw_pair=self.raw


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=4)
    ap.add_argument('--channels',nargs='+',choices=list(CHANNELS),default=list(CHANNELS))
    ap.add_argument('--L',type=int,nargs='+',default=[0,1,2])
    ap.add_argument('--cache-mib',type=float,default=16)
    ap.add_argument('--seconds',type=float,default=120)
    ap.add_argument('--rank-tol',type=float,default=1e-10)
    ap.add_argument('--reference',action='store_true')
    ap.add_argument('--output',type=Path,default=Path(__file__).parent/'results')
    args=ap.parse_args()
    records=[]
    for channel in args.channels:
        for ell in args.L:
            start=time.perf_counter()
            with ForbidFock():
                b=build_contracted_basis(args.n,ell,channel,kernel_mib=args.cache_mib,
                                         max_seconds=args.seconds,rank_tol=args.rank_tol)
            rec=dict(Norb=args.n,L=ell,channel=channel,dimension=b.dim,
                     backend='CG_pair_contractions_no_occupation_vectors',
                     constructor_Fock_guard_passed=True,build=b.diagnostics,
                     process_memory_after_build=rss())
            if args.reference: rec['reference']=reference_checks(b)
            rec['wall_seconds_including_optional_reference']=time.perf_counter()-start
            rec['kernel_final']=b.engine.kernel.stats()
            stem=f'n{args.n}_{channel}_L{ell}'
            atomic_json(args.output/(stem+'.json'),rec)
            atomic_json(args.output/'basis'/(stem+'.json'),dict(schema=1,Norb=args.n,L=ell,channel=channel,
                        labels=b.labels,norms=b.norms,gram_real=b.gram.real.tolist(),
                        gram_imag=b.gram.imag.tolist(),chol_real=b.chol.real.tolist(),
                        chol_imag=b.chol.imag.tolist()))
            records.append(rec)
            print(f'{stem} dim={b.dim} build={b.diagnostics["seconds"]:.3f}s '+
                  f'GramError={rec.get("reference",{}).get("max_Gram_entry_error","not checked")}',flush=True)
            del b
            gc.collect()
    atomic_json(args.output/f'summary_n{args.n}.json',dict(schema=1,blocks=records))


if __name__=='__main__': main()
