"""Read-only scientific QA: no author-data generation or manuscript edits."""
from pathlib import Path
import csv, json, math, importlib.util, sys, hashlib
import numpy as np
from numpy.polynomial.legendre import leggauss
sys.dont_write_bytecode = True
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
P=ROOT/'manuscript_skydive_stress_20261108/project'
RAW=ROOT.parent/'fuzzy sphere计算优化/analysis/blind_pd_pipeline/results/blind_v0.3.4_20261023/ope_rows_integer_exact.csv'
N12=ROOT/'manuscript_revision_20261028/data/n12_strict_ope_catalogue.csv'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
report={'scope':'independent QA only; no crossing-version investigation','inputs':{str(p):sha(p) for p in [RAW,N12]}}

# Independently construct isometric singlet, symmetric-traceless and antisymmetric bases.
dim=5
E=[]
for i in range(dim):
    for j in range(i+1,dim):
        a=np.zeros((dim,dim));a[i,j]=a[j,i]=1/math.sqrt(2);E.append(a)
for k in range(1,dim):
    a=np.zeros((dim,dim));a[np.arange(k),np.arange(k)]=1/math.sqrt(k*(k+1));a[k,k]=-k/math.sqrt(k*(k+1));E.append(a)
E=np.array(E); sing=np.eye(dim)/math.sqrt(dim)
A=[]
for i in range(dim):
    for j in range(i+1,dim):
        a=np.zeros((dim,dim));a[i,j]=1/math.sqrt(2);a[j,i]=-1/math.sqrt(2);A.append(a)
A=np.array(A)
assert np.max(np.abs(np.einsum('aij,bij->ab',E,E)-np.eye(14)))<1e-14
assert np.max(np.abs(np.einsum('aij,bij->ab',A,A)-np.eye(10)))<1e-14
Ptotal=np.einsum('ij,kl->ijkl',sing,sing)+np.einsum('aij,akl->ijkl',E,E)+np.einsum('aij,akl->ijkl',A,A)
assert np.max(np.abs(Ptotal-np.eye(25).reshape(5,5,5,5)))<1e-14
# Permuting the output leg changes an isometry by sqrt(d_old/d_new);
# G transforms oppositely, so the scalar invariant beta is unchanged.
tv=np.sqrt(5/14)*E.transpose(1,0,2)
assert np.max(np.abs(np.einsum('iaj,kaj->ik',tv,tv)-np.eye(5)))<1e-14
assert abs((14/25)**.25-14**(-.25)*math.sqrt(14/5))<1e-14
report['basis_checks']={'vv_dimensions':[1,14,10],'singlet_CG':1/math.sqrt(5),'zonal_vvt_CG':2/math.sqrt(5),'antisymmetric_CG':1/math.sqrt(2),'tv_permutation_scale':math.sqrt(5/14),'orthonormal_and_complete':True,'scalar_leg_permutation_G_cancelled':True}
triple=np.einsum('aij,bjk,cki->abc',E,E,E)
assert np.max(np.abs(np.einsum('abc,dbc->ad',triple,triple)-(27/20)*np.eye(14)))<1e-13
zonal=-E[-1]
ttt_zonal=float(np.trace(zonal@zonal@zonal)/math.sqrt(27/20))
assert abs(ttt_zonal-1/math.sqrt(3))<1e-14
report['basis_checks'].update(TTT_trace_isometry_norm_squared=27/20,TTT_positive_zonal_CG=ttt_zonal)

# Independent angular integration gives the extraction factor, not a block factor.
x,w=leggauss(80)
den=2*math.pi*np.dot(w,np.ones_like(x)/math.sqrt(4*math.pi))
ratio=2*math.pi*np.dot(w,math.sqrt(5/(16*math.pi))*(3*x*x-1)**2/math.sqrt(6))/den
assert abs(ratio-math.sqrt(2/15))<1e-13
report['angular']={'M20_over_M00_per_unit_f':float(ratio),'inverse':1/float(ratio)}

# Replay existing block test against actual on-disk block files, never its main writer.
spec=importlib.util.spec_from_file_location('saved_audit',ROOT/'ope_conversion_audit_20261108/audit_normalization.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
scratch=Path('C:/Users/researcher/AppData/Local/Temp/claude/e48952c580e29cc9/718122d8-89fb-41df-8e10-d98ffaa74c34/scratchpad/indep_conv')
report['block_replay']=mod.free_field_replay(scratch/'work/blocks')
report['factor_table_counts']={'allowed':sum(x['allowed'] for x in mod.compare_tables(scratch/'conversion_table.csv')),'total':75}
report['production_efm_replay']=mod.production_efm_replay()

rows=read(RAW)+read(N12)
dims={0:1,2:5,3:10,5:14,6:35,8:35,9:30,14:55}
ydim={'phi':5,'S':1,'T':14}
def val(r,signed=False):
    c=math.sqrt(math.prod(range(1,2*int(r['rank'])+2,2))/math.factorial(int(r['rank'])))
    iso=c*float(r['me'])/float(r['normalization_Z_used'])/float(r['cg_iso'])
    assert abs(abs(iso)-float(r['lambda_iso_magnitude']))<1e-10
    g=(dims[int(float(r['Z_C2']))]/(dims[int(float(r['X_C2']))]*ydim[r['route']]))**.25
    return g*(iso if signed else abs(iso))
def pick(n,route,xc,zc,zl,lo,hi,sector='s0_s0',signed=False):
    hit=[r for r in rows if int(r['N'])==n and r['route']==route and r['sector']==sector and r['cg_status']=='supported' and int(float(r['X_C2']))==xc and .1<float(r['X_Delta'])<3 and int(float(r['Z_C2']))==zc and int(r['Z_L'])==zl and lo<float(r['Z_Delta'])<hi]
    assert len(hit)==1,(n,route,xc,zc,zl,[(r['X_phys_id'],r['Z_phys_id']) for r in hit])
    r=hit[0]
    assert r['parity_allowed']=='True' and r['Bose_forbidden']=='False'
    if signed:assert r['phase_convention']=='signed_diagonal_same_state'
    return val(r,signed),{k:r[k] for k in ['N','route','rank','X_phys_id','Z_phys_id','sector','me','normalization_Z_used','cg_iso','phase_convention','lambda_iso_magnitude']}

checks=[]
for n in [10,11,12]:
    # Direct extraction of the 7 stress points, from raw me/Z and CG, not old displays.
    for route,xc,label in [('phi',2,'phiphiT'),('S',0,'ssT'),('T',5,'ttT')]:
        if n==10 and route!='phi':continue
        v,record=pick(n,route,xc,0,2,2.99,3.01)
        checks.append({'quantity':label,'value':v,'display':f'{v:.3f}','source_record':record})
    # Scalar routes: isometric tensors are permuted using their actual source legs.
    basic={}
    for key,route,xc,zc,lo,hi,signed in [
        ('vvt_t','T',2,2,.5,.7,True),('vvs_s','S',2,2,.5,.7,True),
        ('sss_s','S',0,0,2,3,True),('stt_s','S',5,5,1,2,True),
        ('ttt_t','T',5,5,1,2,True),('vvt_v','phi',2,5,1,2,False),
        ('vvs_v','phi',2,0,2,3,False),('stt_t','T',0,5,1,2,False)]:
        v,record=pick(n,route,xc,zc,0,lo,hi,signed=signed)
        basic[key]=v
        checks.append({'quantity':key,'value':v,'source_record':record})
    ratios={k:basic[a]/basic[b] for k,a,b in [
        ('vvs_over_vvt','vvs_s','vvt_t'),('sss_over_vvt','sss_s','vvt_t'),
        ('stt_over_vvt','stt_s','vvt_t'),('ttt_over_vvt','ttt_t','vvt_t'),
        ('vvs_alt','vvs_v','vvt_v'),('stt_alt','stt_t','vvt_t')]}
    archived=next(r for r in read(ROOT/'manuscript_revision_20261028/data/scalar_OPE_routes.csv') if int(r['N'])==n)
    for key,v in ratios.items():
        assert abs(v-float(archived[key]))<1e-10,(n,key,v,archived[key])
        checks.append({'quantity':key,'N':n,'value':v,'display':f'{v:.3f}','unchanged_verified':True})
    for route,xc,zc,label,lo,hi in [('phi',5,9,'M6pi_phi',2.5,2.7),('T',2,9,'M6pi_t',2.5,2.7),('T',5,14,'M8pi_t',3.8,4.1)]:
        v,record=pick(n,route,xc,zc,0,lo,hi)
        checks.append({'quantity':label,'value':v,'display':f'{v:.3f}','source_record':record})
report['direct_me_checks']=checks

j=json.loads((P/'data/N12_phiphiJ_blind.json').read_text(encoding='utf-8'))
iso=math.sqrt(3)*j['values']['abs_ME']/j['normalization']['Z_phi']/j['normalization']['abs_CG_iso']
beta=(2/5)**.25*iso
assert abs(iso-j['values']['lambda_iso'])<1e-14
assert abs(beta-j['manuscript']['lambda_mixed_crossing'])<1e-14
report['N12_current']={'lambda_iso':iso,'beta':beta,'display':f'{beta:.3f}','source_file':str(P/'data/N12_phiphiJ_blind.json'),'limitation':'Replayed retained ME normalization, not a new contraction of binary vectors.'}
(OUT/'independent_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'status':'PASS','stress':[r for r in checks if r['quantity'] in ['phiphiT','ssT','ttT']],'scalar_ratio_checks':18,'block_error':report['block_replay']['checks'],'current':report['N12_current']},ensure_ascii=False,indent=2))
