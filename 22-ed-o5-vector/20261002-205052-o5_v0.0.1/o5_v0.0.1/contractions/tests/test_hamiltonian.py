"""Independent comparisons; occupation kets are confined to this test file."""
from pathlib import Path
import json
import sys
import time
import numpy as np
BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE))
from contractions.hamiltonian import density_mode,vector_flavour_modes,assemble_hamiltonian
from contractions.coupled_basis import build_contracted_basis
from oracle.term_action import Term,apply_terms,load_model,inner
from direct_basis import PairCache,evaluate

def onebody_terms(h):
    return tuple(Term(h[i,j],((1,i),(0,j))) for i,j in zip(*np.nonzero(h)))

def add(out,state,scale):
    for k,v in state.items():out[k]=out.get(k,0j)+scale*v

def error(a,b):
    return max((abs(a.get(k,0j)-b.get(k,0j)) for k in a.keys()|b.keys()),default=0.)

def main():
    started=time.perf_counter();results={}
    rng=np.random.default_rng(271001)
    for n in (4,6):
        exported=json.loads((Path(__file__).parent/f'density_modes_n{n}.json').read_text())
        mode_error=0.
        for mode in exported['modes']:
            expected=np.zeros((n,n),complex)
            for i,j,re,im in mode['entries']:expected[i,j]=complex(re,im)
            mode_error=max(mode_error,float(np.max(abs(density_mode(n,mode['l'],mode['m'])-expected))))
        assert mode_error<1e-14
        state={sum(1<<int(i) for i in rng.choice(6*n,n,replace=False)):complex(rng.normal(),rng.normal()) for _ in range(3)}
        actual={'density':{},'gradient':{}}
        for l in range(n):
            for m in range(-l,l+1):
                o=density_mode(n,l,m)
                for name,scale,flavours in [('density',n,[np.eye(6)]),('gradient',-l*(l+1),vector_flavour_modes())]:
                    if not scale:continue
                    for g in flavours:
                        h=np.kron(o,g)
                        first=apply_terms(state,onebody_terms(h))
                        second=apply_terms(first,onebody_terms(h.conj().T))
                        add(actual[name],second,scale)
        errs={name:error(out,apply_terms(state,load_model(n)[name])) for name,out in actual.items()}
        assert max(errs.values())<1e-12
        results[f'n{n}_factorization']={'mode_component_error':mode_error,'action_max_errors':errs}
    basis=build_contracted_basis(4,0,'singlet')
    h,diagnostics=assemble_hamiltonian(basis)
    energies=np.linalg.eigvalsh(basis.orthonormalize_matrix(h))
    ref=json.loads((BASE/'oracle/n4_spectra.json').read_text())
    expected=next(r['eigenvalues'] for r in ref['rows'] if r['channel']=='singlet' and r['L']==0)
    energy_error=float(np.max(abs(energies-expected)))
    assert energy_error<1e-10
    # Same analytic CG recipes expanded only in the independent legacy oracle.
    pc=PairCache(4)
    focks=[{k:v/z for k,v in evaluate(label,0,pc,{}).items()} for label,z in zip(basis.labels,basis.norms)]
    component_errors={}
    for name in ('density','gradient','field'):
        predicted=diagnostics['components'][name]
        predicted=np.array(predicted['real'])+1j*np.array(predicted['imag'])
        reference=np.array([[inner(b,apply_terms(a,load_model(4)[name])) for a in focks] for b in focks])
        component_errors[name]=float(np.max(abs(predicted-reference)))
    assert max(component_errors.values())<1e-10
    results['n4_singlet_L0']={'dimension':basis.dim,'energies':energies.tolist(),
            'max_energy_error':energy_error,'component_max_errors':component_errors,
            'contraction_diagnostics':diagnostics}
    results['elapsed_seconds']=time.perf_counter()-started
    (Path(__file__).parent/'hamiltonian_verification.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps({k:v for k,v in results.items() if k!='n4_singlet_L0'},indent=2))
    print('N4 singlet L0 energies',energies,'error',energy_error,'component errors',component_errors)

if __name__=='__main__':main()
