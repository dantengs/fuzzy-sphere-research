import sys,json,hashlib
from pathlib import Path
import numpy as np
ROOT=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline')
sys.path.insert(0,str(ROOT))
from blindpd.stageb import StageBData
from blindpd.kk import block_kk,primary_modes
from blindpd.ope_exact import stageb_target_basis
files=['blindpd/stageb.py','blindpd/ope.py','blindpd/ope_exact.py','blindpd/so5.py','blindpd/run.py']
manifest={line.split('  ',1)[1]:line.split('  ',1)[0] for line in (ROOT/'CODE_MANIFEST_v0.3.5.sha256').read_text().splitlines()}
check={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==manifest[f] for f in files}
assert all(check.values())
s=StageBData(str(ROOT/'inputs/stageB_export_20261021/exportB/11/N7'),7,'11ext')
s.assign_parity(lambda L,c,ps:ps*(-1)**(7+L))
b=block_kk(s,8,8,2)
ch=next(c for c in b['channels'] if c['C2']==6)
sec=next(c for c in ch['sectors'] if c['P']==-1)
md,Q=primary_modes(s,b,sec,0.042169650342858224)
m=min(md,key=lambda m:abs(m['Delta']-3.533989))
z=np.zeros(len(s.windows[2]['E']));z[s.src_idx[2][sec['ids']]]=m['vec']
T,labs=stageb_target_basis(s,2)
res=z-T@(T.T@z)
result={'manifest_match':check,'N7_Delta':m['Delta'],'z_norm':float(np.linalg.norm(z)),'T_orthogonality_residual':float(np.linalg.norm(T.T@T-np.eye(T.shape[1]))),'residual_norm_direct':float(np.linalg.norm(res)),'residual_squared_direct':float(res@res),'residual_squared_code':float(1-(T.T@z)@(T.T@z))}
print(json.dumps(result,indent=2))
(Path(__file__).parent/'real_vector_check.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
