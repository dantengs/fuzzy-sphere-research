"""One isolated, same-model end-to-end benchmark; no profiler in timed runs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import argparse
import json
import time
from itertools import combinations
import numpy as np
from benchmark_memory import rss
from count_irreps import weights
from direct_basis import build_basis
from contractions.coupled_basis import build_contracted_basis
from contractions.hamiltonian import assemble_hamiltonian as original_hamiltonian
from contractions.run_decomposition import ForbidFock
from reduced_model import assemble_reduced,atomic_json
from oracle.term_action import TermOperator,hamiltonian_terms,load_model
from optimized_20261002.fast_kernel import FastPairKernel
from optimized_20261002.sector_counts import build_optimized_basis
from optimized_20261002.batched_hamiltonian import assemble_hamiltonian as optimized_hamiltonian


def parent_fock_basis(n):
    if n!=4: raise ValueError('dense parent reference is restricted to N4')
    masks=[]
    w1=(1,-1,0,0,0,0);w2=(0,0,1,-1,0,0)
    for modes in combinations(range(6*n),n):
        if sum(2*(i//6)-(n-1) for i in modes)!=0: continue
        if sum(w1[i%6] for i in modes)!=0 or sum(w2[i%6] for i in modes)!=0: continue
        if sum(i%6<5 for i in modes)%2:continue
        masks.append(sum(1<<i for i in modes))
    index={mask:i for i,mask in enumerate(masks)}
    def matrix(terms):
        op=TermOperator(terms,cache_size=0)
        out=np.zeros((len(masks),len(masks)),complex)
        for j,mask in enumerate(masks):
            for dest,v in op({mask:1}).items():
                if dest not in index:
                    if abs(v)>1e-12: raise ArithmeticError('parent sector leakage')
                else:out[index[dest],j]=v
        return out
    model=load_model(n)
    l2=matrix(model['L2']);c2=matrix(model['C2'])
    el,vl=np.linalg.eigh(l2)
    space=vl[:,abs(el)<1e-9]
    ec,vc=np.linalg.eigh(space.conj().T@c2@space)
    q=space@vc[:,abs(ec)<1e-9]
    if q.shape[1]!=5:raise ArithmeticError('wrong parent target dimension')
    return q,matrix,len(masks),l2.nbytes+c2.nbytes+q.nbytes


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--backend',choices=['parent','sparse','contraction','fast','batched','canonical'],required=True)
    ap.add_argument('--n',type=int,default=6)
    ap.add_argument('--cache-mib',type=float,default=16)
    ap.add_argument('--seconds',type=float,default=120)
    ap.add_argument('--representative',choices=['zero','highest'],default='highest')
    ap.add_argument('--basis-only',action='store_true')
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    if args.n not in (4,6):ap.error('benchmark is bounded to N4,N6')
    r=dict(backend=args.backend,Norb=args.n,L=0,channel='singlet',U1=.197,h1=-.0985,
           threads=1,cache_mib=args.cache_mib,seconds_limit=args.seconds,status='running',
           representative=args.representative,
           stage_seconds={},stage_memory={'baseline':rss()},python=sys.version,numpy=np.__version__)
    start=time.perf_counter()
    try:
        t=time.perf_counter()
        if args.backend=='parent':
            q,make_matrix,parentdim,basisbytes=parent_fock_basis(args.n)
            dim=q.shape[1]
            r['basis']=dict(parent_dimension=parentdim,counted_basis_arrays_payload_bytes=basisbytes,
                            counted_arrays_scope='L2,C2,embedding; not a live-memory or RSS measurement',
                            parent_basis_enumerated=True)
        elif args.backend=='sparse':
            b=build_basis(args.n,0,'singlet',basis_cache_mib=8,max_seconds=args.seconds)
            dim=b.dim;r['basis']=b.diagnostics
        else:
            factory=FastPairKernel if args.backend in ('fast','batched','canonical') else None
            with ForbidFock():
                if factory is FastPairKernel:
                    b=build_optimized_basis(args.n,0,'singlet',kernel_mib=args.cache_mib,max_seconds=args.seconds)
                else:
                    b=build_contracted_basis(args.n,0,'singlet',kernel_mib=args.cache_mib,max_seconds=args.seconds)
            dim=b.dim;r['basis']=b.diagnostics
        r['dimension']=dim
        r['stage_seconds']['basis']=time.perf_counter()-t
        r['stage_memory']['after_basis']=rss()
        if not args.basis_only:
            t=time.perf_counter()
            if args.backend=='parent':
                parent_h=make_matrix(hamiltonian_terms(args.n,.197,-.0985))
                h=q.conj().T@parent_h@q
                r['operator']=dict(parent_H_bytes=parent_h.nbytes,target_H_bytes=h.nbytes)
            elif args.backend=='sparse':
                op=TermOperator(hamiltonian_terms(args.n,.197,-.0985),cache_mib=8)
                h,diag=assemble_reduced(b,op)
                r['operator']=dict(**diag,column_cache=dict(op.cache_stats))
            else:
                with ForbidFock():
                    if args.backend in ('batched','canonical'):
                        hb,diag=optimized_hamiltonian(b,max_seconds=args.seconds,
                                  canonical_singlet=args.backend=='canonical',memory_probe=rss,
                                  representative=args.representative)
                    else:
                        hb,diag=original_hamiltonian(b,max_seconds=args.seconds)
                    h=b.orthonormalize_matrix(hb)
                r['operator']=diag
            r['stage_seconds']['operator']=time.perf_counter()-t
            r['stage_memory']['after_operator']=rss()
            t=time.perf_counter();energies=np.linalg.eigvalsh(h)
            r['stage_seconds']['solve']=time.perf_counter()-t
            r['energies']=energies.tolist()
            expected_path=Path(__file__).resolve().parents[1]/'results'/f'n{args.n}'/f'n{args.n}_singlet_L0.json'
            expected=json.loads(expected_path.read_text())['solve']['energies']
            r['max_energy_error']=float(np.max(np.abs(energies-expected),initial=0))
            if len(expected)!=dim or r['max_energy_error']>1e-9:raise ArithmeticError('spectrum mismatch')
        r['status']='complete'
    except TimeoutError as exc:
        r.update(status='bounded_timeout',error=str(exc))
        if hasattr(exc,'diagnostics'): r['timeout_diagnostics']=exc.diagnostics
        if 'b' in locals() and hasattr(b,'engine'):r['kernel_at_timeout']=b.engine.kernel.stats()
    r['total_seconds']=time.perf_counter()-start
    r['stage_memory']['final']=rss()
    atomic_json(args.output,r)
    print(json.dumps({k:r.get(k) for k in ('backend','Norb','status','stage_seconds','total_seconds','max_energy_error')}),flush=True)


if __name__=='__main__': main()
