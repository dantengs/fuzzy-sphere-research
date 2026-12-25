"""Physical regression suite, outside performance timing."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import argparse
import json
import numpy as np
from direct_basis import CHANNELS
from contractions.coupled_basis import build_contracted_basis
from contractions.run_decomposition import ForbidFock,reference_checks
from contractions.run_hamiltonian import reference_components
from optimized_20261002.fast_kernel import FastPairKernel
from optimized_20261002.sector_counts import build_optimized_basis
from optimized_20261002.batched_hamiltonian import assemble_hamiltonian
from reduced_model import atomic_json


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--n',type=int,default=4)
    ap.add_argument('--full-h',action='store_true')
    ap.add_argument('--channels',nargs='+',choices=list(CHANNELS),default=list(CHANNELS))
    ap.add_argument('--L',type=int,nargs='+',default=[0,1,2])
    ap.add_argument('--cache-mib',type=float,default=16)
    args=ap.parse_args()
    out=Path(__file__).parent/'results'
    records=[]
    for channel in args.channels:
        for ell in args.L:
            with ForbidFock():
                b=build_optimized_basis(args.n,ell,channel,kernel_mib=args.cache_mib,max_seconds=120)
            rec=dict(Norb=args.n,L=ell,channel=channel,dimension=b.dim,
                     Fock_guard_passed=True,basis=b.diagnostics,reference=reference_checks(b))
            if args.full_h:
                with ForbidFock():
                    hb,diag=assemble_hamiltonian(b,max_seconds=120,
                               canonical_singlet=channel=='singlet' and ell==0)
                    h=b.orthonormalize_matrix(hb)
                    eigenvalues=np.linalg.eigvalsh(h)
                expected=json.loads((Path(__file__).resolve().parents[1]/'results'/f'n{args.n}'/
                                     f'n{args.n}_{channel}_L{ell}.json').read_text())['solve']['energies']
                err=float(np.max(np.abs(eigenvalues-expected),initial=0))
                if len(expected)!=b.dim or err>1e-9:raise ArithmeticError('spectrum mismatch')
                rec.update(H=diag,energies=eigenvalues.tolist(),max_energy_error=err,
                           component_errors=reference_components(b,diag))
            atomic_json(out/f'validation_n{args.n}_{channel}_L{ell}.json',rec)
            records.append(rec)
            print(args.n,channel,ell,b.dim,rec['reference']['max_Gram_entry_error'],rec.get('max_energy_error'),flush=True)
    suffix='_fullH' if args.full_h else '_basis'
    atomic_json(out/f'validation_n{args.n}{suffix}.json',dict(blocks=records))


if __name__=='__main__':main()
