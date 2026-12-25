"""Small complex algebra supplements; actual many-body smoke is a separate gate."""
import argparse,json
from pathlib import Path
import numpy as np
from sympy.physics.wigner import clebsch_gordan
from new_target_identity import assemble_map,mapped_action,require_equal
from atlas_join import sha

def run():
    B=np.array([[1,1j],[1j,1],[0,0]],complex)/np.sqrt(2)
    Eold=np.array([1.,1.]);Enew=np.array([1.,1.,3.]);Cold=np.array([0.,0.]);Cnew=np.array([0.,0.,0.])
    assemble_map(B,Eold,Enew,Cold,Cnew)
    K=np.array([[1+2j,2-3j],[-.2+1j,.7],[3j,-.5]],complex)
    M,outside=mapped_action(K,B)
    independent=np.array([[sum(B[k,i].conjugate()*K[k,j] for k in range(3)) for j in range(2)] for i in range(2)])
    require_equal(M,independent,1e-13);require_equal(outside,abs(K[2])**2,1e-13)
    U=np.diag(np.exp(1j*np.array([.3,-.7,1.2])));rephase=U.conj().T
    transformed,remainders=mapped_action(rephase@K,rephase@B)
    require_equal(transformed,M,1e-13);require_equal(remainders,outside,1e-13)
    require_equal(np.sum(abs(K)**2,axis=0),np.sum(abs(M)**2,axis=0)+outside,1e-13)
    # Independent angular-momentum implementation verifies the physical m=0 path.
    cg=float(clebsch_gordan(0,1,1,0,0,0)*clebsch_gordan(1,1,0,0,0,0))
    require_equal(cg,-1/np.sqrt(3),1e-15);require_equal(cg**2,1/3,1e-15)
    failures=[]
    for name,b,en,cn in [('wrong_norm',B*1.1,Enew,Cnew),('wrong_energy',B,np.array([1.,2.,3.]),Cnew),('wrong_Casimir',B,Enew,np.array([0.,2.,0.])),('missing_entry',B*np.nan,Enew,Cnew)]:
        try:assemble_map(b,Eold,en,Cold,cn)
        except ValueError:failures.append(name)
        else:raise AssertionError('invalid map accepted '+name)
    return dict(status='pass',positive_checks=['explicit_complex_conjugation','target_phase_covariance','outside_old_subspace_norm','Pythagorean_capture','independent_SymPy_m0_two_step_CG'],m0_CG_product=cg,negative_checks=failures,scope='small independent complex matrix algebra; not an actual many-body smoke run',script_sha=sha(__file__))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();out=Path(a.output)
    if out.exists():raise ValueError('preserve old test result')
    result=run();out.write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
