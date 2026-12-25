"""Same-kernel old/new exact contraction comparisons; no Fock vectors here."""
from pathlib import Path
import sys,json,time
import numpy as np
BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE))
from contractions.coupled_basis import build_contracted_basis
from contractions.hamiltonian import assemble_hamiltonian as old_assemble
from optimized_20261002.batched_hamiltonian import assemble_hamiltonian,gram_contract
from benchmark_memory import rss

def main():
    fast='--fast' in sys.argv
    if fast:
        from optimized_20261002.fast_kernel import FastPairKernel
        options={'kernel_factory':FastPairKernel}
    else:options={}
    rows=[]
    for channel,ell in [('singlet',0),('vector',1)]:
        # Separate kernels/bases avoid warming the new path with old H work.
        old=build_contracted_basis(4,ell,channel,kernel_mib=16,**options)
        old_h,od=old_assemble(old,max_seconds=60)
        new=build_contracted_basis(4,ell,channel,kernel_mib=16,**options)
        new_h,nd=assemble_hamiltonian(new,max_seconds=60,memory_probe=rss)
        assert old.labels==new.labels
        error=float(np.max(abs(old_h-new_h),initial=0.))
        assert error<1e-10
        component_errors={}
        for name in ('density','gradient','field'):
            aa=od['components'][name];bb=nd['components'][name]
            component_errors[name]=float(np.max(abs((np.array(aa['real'])+1j*np.array(aa['imag']))-
                                            (np.array(bb['real'])+1j*np.array(bb['imag']))),initial=0.))
        assert max(component_errors.values())<1e-10
        if channel=='singlet' and ell==0:
            fullmode,_=old_assemble(old,singlet_reduction=False,max_seconds=60)
            assert np.max(abs(fullmode-new_h))<1e-10
            canonical,cd=assemble_hamiltonian(new,max_seconds=60,canonical_singlet=True)
            assert np.max(abs(canonical-new_h))<1e-10
        dense,dd=assemble_hamiltonian(new,max_seconds=60,strategy='dense')
        dense_error=float(np.max(abs(new_h-dense),initial=0.))
        assert dense_error<1e-10
        unpruned,ud=assemble_hamiltonian(new,max_seconds=60,prune_nv=False)
        prune_error=float(np.max(abs(new_h-unpruned),initial=0.))
        assert prune_error<1e-10
        # Independently exercise complex C even though physical CG is real.
        poly=[{k:v*(1+.2j*i) for k,v in p.items()} for i,p in enumerate(new.polynomials)]
        a,_=gram_contract(new.engine.kernel,poly)
        b,_=gram_contract(new.engine.kernel,poly,strategy='dense',prune_nv=False)
        complex_error=float(np.max(abs(a-b),initial=0.));assert complex_error<1e-10
        rows.append(dict(channel=channel,L=ell,dim=new.dim,max_matrix_error=error,
                         component_errors=component_errors,
                         stream_dense_error=dense_error,nv_prune_error=prune_error,
                         complex_coefficients_error=complex_error,old_seconds=od['seconds'],
                         batched_seconds=nd['seconds'],new_diagnostics=nd))
        print(channel,ell,'error',error,'seconds',od['seconds'],nd['seconds'],flush=True)
    # Exercise memory guard without allocating an oversized array.
    try:gram_contract(new.engine.kernel,new.polynomials,strategy='dense',workspace_bytes=1)
    except MemoryError:pass
    else:raise AssertionError('workspace limit did not reject')
    name='batched_verification_fast.json' if fast else 'batched_verification.json'
    (Path(__file__).parent/name).write_text(json.dumps(rows,indent=2)+'\n')

if __name__=='__main__':main()
