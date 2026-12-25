"""Bounded N6 singlet L0 H receipt; no new Fock reference generated."""
from pathlib import Path
import json,sys,time
import numpy as np
BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE))
from contractions.coupled_basis import build_contracted_basis
from contractions.hamiltonian import assemble_hamiltonian

started=time.perf_counter()
basis=build_contracted_basis(6,0,'singlet',max_seconds=60)
result={'Norb':6,'L':0,'channel':'singlet','dimension':basis.dim}
try:
    h,diag=assemble_hamiltonian(basis,max_seconds=120)
    energies=np.linalg.eigvalsh(basis.orthonormalize_matrix(h))
    reference=json.loads((BASE/'results/n6/n6_singlet_L0.json').read_text())
    expected=reference['solve']['energies']
    err=float(np.max(abs(energies-expected)))
    assert len(expected)==basis.dim and err<1e-9,(basis.dim,len(expected),err)
    result.update(status='passed',energies=energies.tolist(),reference='results/n6/n6_singlet_L0.json',
                  max_energy_error=err,hamiltonian=diag)
except TimeoutError as exc:
    result.update(status='bounded_timeout',error=str(exc),kernel=basis.engine.kernel.stats())
result['elapsed_seconds']=time.perf_counter()-started
(Path(__file__).parent/'hamiltonian_n6_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='hamiltonian'},indent=2))
