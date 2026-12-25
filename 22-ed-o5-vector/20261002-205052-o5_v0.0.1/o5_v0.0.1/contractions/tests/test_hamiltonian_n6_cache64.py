"""One authorized cache-size retry; keep the original 16 MiB receipt intact."""
from pathlib import Path
import json,sys,time
import numpy as np
BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE))
from contractions.coupled_basis import build_contracted_basis
from contractions.hamiltonian import assemble_hamiltonian
from benchmark_memory import rss

started=time.perf_counter()
baseline=rss()
basis=build_contracted_basis(6,0,'singlet',max_seconds=60,kernel_mib=64)
result={'Norb':6,'L':0,'channel':'singlet','dimension':basis.dim,
        'kernel_cache_mib':64,'assembly_limit_seconds':120,'baseline_process_memory':baseline}
try:
    h,diag=assemble_hamiltonian(basis,max_seconds=120)
    energies=np.linalg.eigvalsh(basis.orthonormalize_matrix(h))
    reference=json.loads((BASE/'results/n6/n6_singlet_L0.json').read_text())
    expected=reference['solve']['energies']
    err=float(np.max(abs(energies-expected)))
    assert len(expected)==basis.dim and err<1e-9,(basis.dim,len(expected),err)
    result.update(status='passed',energies=energies.tolist(),reference='results/n6/n6_singlet_L0.json',
                  max_energy_error=err,hamiltonian=diag)
    result['assembly_process_memory']=rss()
    # Separate bounded old-Fock oracle checks: all field columns and three
    # interaction columns in the same accepted CG recipe basis.
    from reduced_model import load_basis
    from direct_basis import inner
    from oracle.term_action import TermOperator,load_model
    old=load_basis(BASE/'results/n6/basis/n6_singlet_L0.json')
    if old.labels!=basis.labels:
        result['component_reference']={'status':'not_run','reason':'different independent CG recipe selection'}
    else:
        checks={}
        for name in ('density','gradient','field'):
            data=diag['components'][name]
            predicted=np.array(data['real'])+1j*np.array(data['imag'])
            op=TermOperator(load_model(6)[name],cache_mib=8)
            columns=range(22) if name=='field' else (0,11,21)
            maxerr=0.
            for j in columns:
                action=op(old.states[j])
                for i in range(22):
                    maxerr=max(maxerr,abs(inner(old.states[i],action)-predicted[i,j]))
            assert maxerr<1e-9,(name,maxerr)
            checks[name]={'column_count':len(columns),'max_abs_error':float(maxerr)}
        result['component_reference']=checks
except TimeoutError as exc:
    result.update(status='bounded_timeout',error=str(exc),kernel=basis.engine.kernel.stats())
result['elapsed_seconds']=time.perf_counter()-started
result['final_process_memory']=rss()
path=Path(__file__).parent/'hamiltonian_n6_cache64_verification.json'
path.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='hamiltonian'},indent=2))
