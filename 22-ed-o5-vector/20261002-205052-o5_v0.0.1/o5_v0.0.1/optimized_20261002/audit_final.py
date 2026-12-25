"""Independent post-benchmark physics audit; deliberately outside timed runs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import json
from collections import Counter
import numpy as np
from optimized_20261002.sector_counts import sector_multiplicities,build_optimized_basis
from optimized_20261002.batched_hamiltonian import assemble_hamiltonian
from contractions.run_decomposition import ForbidFock,reference_checks
from contractions.run_hamiltonian import reference_components
from contractions.coupled_basis import build_contracted_basis
from direct_basis import CHANNELS,vector_number
from reduced_model import atomic_json


def main():
    folder=Path(__file__).parent/'results'
    checks=[]
    for n in (4,6):
        for channel in CHANNELS:
            for ell in (0,1,2):
                with ForbidFock():b=build_optimized_basis(n,ell,channel,max_seconds=120)
                counts=sector_multiplicities(n,ell,channel)
                observed=Counter(vector_number(label) for label in b.labels)
                assert all(observed.get(k,0)==v for k,v in counts.items())
                row=dict(Norb=n,L=ell,channel=channel,dimension=b.dim,
                         fixed_Nv_target=counts,observed_Nv=dict(observed),
                         reference=reference_checks(b))
                checks.append(row)
                print(n,channel,ell,b.dim,'passed',flush=True)
    with ForbidFock():
        b4=build_optimized_basis(4,0,'singlet')
        zero,dz=assemble_hamiltonian(b4,canonical_singlet=True,representative='zero')
        highest,dh=assemble_hamiltonian(b4,canonical_singlet=True,representative='highest')
    representative_error=float(np.max(np.abs(zero-highest)))
    assert representative_error<1e-12
    highest_components=reference_components(b4,dh)
    with ForbidFock():b6=build_optimized_basis(6,0,'singlet')
    reference_path=folder/'benchmarks/n6_batched_cache16_trial2.json'
    receipt=json.loads(reference_path.read_text())
    assert receipt['status']=='complete'
    component_errors=reference_components(b6,receipt['operator'])
    summary=dict(status='passed',decomposition_blocks=checks,
                 max_Gram_error=max(r['reference']['max_Gram_entry_error'] for r in checks),
                 max_field_error=max(r['reference']['max_field_entry_error'] for r in checks),
                 N4_zero_highest_matrix_error=representative_error,
                 N4_highest_component_errors=highest_components,
                 N6_final_batched_component_errors=component_errors,
                 N6_H_receipt=str(reference_path.name),
                 note='Reference stages intentionally use sparse Fock; production guarded separately.')
    atomic_json(folder/'final_physics_audit.json',summary)
    print({k:v for k,v in summary.items() if k!='decomposition_blocks'})


if __name__=='__main__':main()
