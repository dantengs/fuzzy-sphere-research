from pathlib import Path
import json,csv,math
import numpy as np
import sympy as s
OUT=Path(__file__).parent
root=Path('E:/CodeXFiles/DQCP_vstmixing/dqcp-vst-mixing-data/fuzzy_sphere/raw/n12_isolated/inputs')
meta=json.loads((root/'ope/N12/ope_meta.json').read_text()); kk=json.loads((root/'kk/N12/meta.json').read_text())
def edge(rank):
 e=next(e for e in meta['edges'] if e['name']==f'fullQ_s0_s0_gamma2_r{rank}')
 return e,np.fromfile(root/'ope/N12'/e['bin'],dtype='<f8').reshape((e['nt'],e['ns']),order='F')
e0,a0=edge(0); e2,a2=edge(2)
b0=kk['blocks']['s0_s0_L0']; b2=kk['blocks']['s0_s0_L2']
phi=next(i for i,c in enumerate(b0['c2']) if abs(c-2)<1e-5)
stress=next(i for i,c in enumerate(b2['c2']) if abs(c)<1e-5)
vac=e0['identity']['source_labels'].index('kk_C2_0_m1'); phicol=e2['identity']['source_labels'].index('kk_C2_2_m1')
Z=a0[phi,vac]; me=a2[stress,phicol]; cg=1/math.sqrt(5)
# e_{ij}^{m=0}=diag(-1,-1,2)/sqrt(6) is a unit STF tensor.
x=s.symbols('x',real=True)
e_nn=(3*x*x-1)/s.sqrt(6)
y20=s.sqrt(5/(16*s.pi))*(3*x*x-1)
angular=s.simplify(s.integrate(y20*e_nn,(x,-1,1))*2*s.pi/s.sqrt(4*s.pi))
M=me/Z/cg
lam_stf=M/float(angular)
f=M*math.sqrt(5)
b=lam_stf/math.sqrt(5)
# Access primitive columns only from catalogue; deliberately do not use precomputed lambdas/spin factors.
cat=Path('E:/CodeXFiles/DQCP_vstmixing/manuscript_revision_20261028/data/n12_strict_ope_catalogue.csv')
primitive=[]
for row in csv.DictReader(cat.open(encoding='utf-8-sig')):
 if row['insertion']=='gamma2' and row['rank']=='2' and row['X_label']=='kk_C2_2_m1' and float(row['Z_C2'])==0 and abs(float(row['Z_Delta'])-3)<.15:
  primitive.append({k:row[k] for k in ['N','sector','insertion','rank','X_label','Z_C2','Z_L','Z_P','Z_Delta','me','normalization_Z_used','cg_iso']})
r={'binary_vacuum_to_phi_Z':float(Z),'binary_phi_to_stress_me':float(me),'target_index_zero_based':stress,'source_index_zero_based':phicol,'stress_delta':(b2['energy'][stress]-kk['calibration']['E0'])*kk['calibration']['alpha'],'CG_vv_to_1_exact':'1/sqrt(5)','angular_integral_exact':str(angular),'angular_integral_numeric':float(angular),'M_after_internal_CG':M,'h_defined_as_sqrt_2ell_plus_1_times_me_over_Z_CG':f,'lambda_iso_unit_STF':lam_stf,'group_factor':'1/sqrt(5)','canonical_fixed_component_STF_ope_magnitude':abs(b),'predicted_solver_beta_magnitude':abs(b),'catalogue_primitive_rows':primitive}
(OUT/'stress_from_binary.json').write_text(json.dumps(r,indent=2))
print(json.dumps(r,indent=2))

