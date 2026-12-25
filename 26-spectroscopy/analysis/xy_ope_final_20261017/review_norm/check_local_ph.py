"""Independent 16-dimensional local Fock oracle for the S parity counterterm.

Four canonical fermions; multiplying c by sqrt(kappa) restores physical units.
Symplectic PH sends number n -> 4*kappa-n and Delta -> phase*Delta.dagger.
Hence p=Delta.dagger*Delta maps to Delta*Delta.dagger. No dataset is loaded.
"""
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
def annihilator(a):
    c=np.zeros((16,16))
    for s in range(16):
        if s>>a&1:c[s^(1<<a),s]=(-1)**((s&((1<<a)-1)).bit_count())
    return c
kappa=1/(4*np.pi)
c=[np.sqrt(kappa)*annihilator(a) for a in range(4)]
eye=np.eye(16); n=sum(a.T@a for a in c); delta=c[0]@c[1]+c[2]@c[3]
d=n@n;p=delta.T@delta
dph=(4*kappa*eye-n)@(4*kappa*eye-n);pph=delta@delta.T
do=(d-dph)/2;po=(p-pph)/2
checks={
 'CAR_max':max(float(np.max(abs(a@b.T+b.T@a-(kappa*eye if i==j else 0)))) for i,a in enumerate(c) for j,b in enumerate(c)),
 'pair_commutator_max':float(np.max(abs(delta@delta.T-delta.T@delta-(2*kappa**2*eye-kappa*n)))),
 'density_odd_max':float(np.max(abs(do-4*kappa*(n-2*kappa*eye)))),
 'pair_odd_max':float(np.max(abs(po-kappa/2*(n-2*kappa*eye)))),
 'eight_to_one_max':float(np.max(abs(do-8*po))),
 'even_density_counterterm_max':float(np.max(abs((d+dph)/2-(d-4*kappa*n+8*kappa**2*eye)))),
 'even_pair_counterterm_max':float(np.max(abs((p+pph)/2-(p-kappa/2*n+kappa**2*eye))))}
assert max(checks.values())<1e-14
report={'kappa':kappa,'checks':checks,
 'raw_definition':'S=beta_rho*n^2+beta_Delta*Delta_dagger*Delta',
 'even_definition':'S_even=S-kappa*(4*beta_rho+beta_Delta/2)*n+kappa^2*(8*beta_rho+beta_Delta)*I',
 'segment_rank_projection':'O_l_even=(O_l+(-1)^l*P_seg*O_l*P_seg)/2',
 'scalar_source_matrix_projection':'ME_even=(1+P_X*P_Z)*ME_raw/2, with P values in parity_kk.csv',
 'limitation':'Requires certified parity eigenstates and the stated scalar-source rank-l convention; preserve raw values and explicit projected-insertion labels.'}
(HERE/'local_ph_fock_check.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2))
