"""Cheap independent action check of the two exact singlet-L0 identities."""
from pathlib import Path
import sys,json
import numpy as np
BASE=Path(__file__).resolve().parents[2];sys.path.insert(0,str(BASE))
from contractions.hamiltonian import density_mode
from direct_basis import apply_one_body
from reduced_model import load_basis

def difference(a,b):
    return max((abs(a.get(k,0j)-b.get(k,0j)) for k in a.keys()|b.keys()),default=0.)

def main():
    rows=[]
    for n in (4,6):
        basis=load_basis(BASE/f'results/n{n}/basis/n{n}_singlet_L0.json')
        errors=[]
        for index in sorted(set((0,basis.dim//2,basis.dim-1))):
            state=basis.states[index]
            for l in (0,1):
                h=np.kron(density_mode(n,l,0),np.eye(6))
                entries=[(int(i),int(j),h[i,j]) for i,j in zip(*np.nonzero(h))]
                action=apply_one_body(state,entries)
                if l==0:
                    action=apply_one_body(action,entries)
                    action={k:n*v for k,v in action.items()}
                    expected={k:n/(4*np.pi)*v for k,v in state.items()}
                else:expected={}
                errors.append(difference(action,expected))
        assert max(errors)<1e-12
        rows.append({'n':n,'checked_states':3,'max_amplitude_error':max(errors)})
    (Path(__file__).parent/'analytic_density_modes_verification.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(rows)

if __name__=='__main__':main()
