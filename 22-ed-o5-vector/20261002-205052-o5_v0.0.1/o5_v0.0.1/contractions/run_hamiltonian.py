"""End-to-end contracted basis and Hamiltonian; Fock code is reference-only."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import argparse
import json
import numpy as np
from contractions.coupled_basis import build_contracted_basis
from contractions.hamiltonian import assemble_hamiltonian
from contractions.run_decomposition import ForbidFock
from reduced_model import atomic_json


def reference_components(basis,diagnostics):
    from direct_basis import PairCache,evaluate,inner
    from oracle.term_action import load_model,TermOperator
    cache=PairCache(basis.n)
    states=[]
    for tree,magnitude in zip(basis.labels,basis.norms):
        raw=evaluate(tree,basis.ell,cache,{})
        states.append({k:v/magnitude for k,v in raw.items()})
    errors={}
    for name in ('density','gradient','field'):
        op=TermOperator(load_model(basis.n)[name],cache_size=1024)
        actual=np.zeros((basis.dim,basis.dim),complex)
        for j,s in enumerate(states):
            hs=op(s)
            for i,b in enumerate(states): actual[i,j]=inner(b,hs)
        d=diagnostics['components'][name]
        expected=np.array(d['real'])+1j*np.array(d['imag'])
        expected=expected.reshape(basis.dim,basis.dim)
        errors[name]=float(np.max(np.abs(actual-expected),initial=0))
    if max(errors.values(),default=0)>1e-9: raise ArithmeticError(errors)
    return errors


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=4)
    ap.add_argument('--channels',nargs='+',default=['singlet'])
    ap.add_argument('--L',type=int,nargs='+',default=[0])
    ap.add_argument('--seconds',type=float,default=120)
    ap.add_argument('--reference',action='store_true')
    ap.add_argument('--output',type=Path,default=Path(__file__).parent/'results/H')
    args=ap.parse_args()
    rows=[]
    for channel in args.channels:
        for ell in args.L:
            with ForbidFock():
                basis=build_contracted_basis(args.n,ell,channel,max_seconds=args.seconds)
                hb,diagnostics=assemble_hamiltonian(basis,max_seconds=args.seconds)
                h=basis.orthonormalize_matrix(hb)
                error=float(np.linalg.norm(h-h.conj().T)/max(1,np.linalg.norm(h)))
                if error>1e-10: raise ArithmeticError('reduced H non-Hermitian')
                eigenvalues=np.linalg.eigvalsh(h).tolist()
            rec=dict(Norb=args.n,channel=channel,L=ell,dimension=basis.dim,
                     constructor_and_H_Fock_guard_passed=True,energies=eigenvalues,
                     hermiticity_error=error,basis=basis.diagnostics,hamiltonian=diagnostics)
            if args.reference: rec['component_Fock_reference_errors']=reference_components(basis,diagnostics)
            if args.n==4:
                source=json.loads((Path(__file__).resolve().parents[1]/'oracle/n4_spectra.json').read_text())
                expected=next(r['eigenvalues'] for r in source['rows'] if r['channel']==channel and r['L']==ell)
                if len(expected)!=basis.dim: raise ArithmeticError('oracle dimension mismatch')
                rec['independent_full_spectrum_error']=float(np.max(np.abs(np.array(expected)-eigenvalues),initial=0))
                if rec['independent_full_spectrum_error']>1e-9: raise ArithmeticError('independent spectrum mismatch')
            elif args.n==6:
                source=json.loads((Path(__file__).resolve().parents[1]/'results/n6'/f'n6_{channel}_L{ell}.json').read_text())
                expected=source['solve']['energies']
                rec['legacy_full_spectrum_error']=float(np.max(np.abs(np.array(expected)-eigenvalues),initial=0))
                if rec['legacy_full_spectrum_error']>1e-9: raise ArithmeticError('legacy spectrum mismatch')
            rows.append(rec)
            atomic_json(args.output/f'n{args.n}_{channel}_L{ell}.json',rec)
            print(args.n,channel,ell,basis.dim,diagnostics['seconds'],eigenvalues[:3],flush=True)
    atomic_json(args.output/f'summary_n{args.n}.json',dict(blocks=rows))


if __name__=='__main__': main()
