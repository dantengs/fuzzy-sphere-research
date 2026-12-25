"""Independent arithmetic/exact-algebra audit; reads frozen sources, writes review only."""
from pathlib import Path
import csv, json, math, hashlib, runpy
from fractions import Fraction
import sympy as s

ROOT=Path(__file__).resolve().parent.parent
FS=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/results/blind_v0.3.0_20261021')
A=json.loads((ROOT/'internal/conversion_analysis.json').read_text(encoding='utf-8'))
B=json.loads((ROOT/'internal/bootstrap_source_extract.json').read_text(encoding='utf-8'))
def rows(p):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def close(a,b):assert math.isclose(float(a),float(b),rel_tol=2e-13,abs_tol=2e-13),(a,b)
def dimension(n):return 35 if n.startswith('35p|') else int(n.split('|')[0])
def odd(n):return math.prod(range(1,n+1,2))
def h(l):return math.sqrt(math.factorial(l)/odd(2*l-1))
def g(a,b,c):return float(Fraction(c,a*b))**.25
expected=[('φφ','1',5,5,1,s.sqrt(5)/5,'even'),('φφ','10',5,5,10,s.root(s.Rational(2,5),4),'odd'),
('φφ','14',5,5,14,s.root(14,4)/s.sqrt(5),'even'),('φS','5',5,1,5,s.Integer(1),'all'),
('φT','5',5,14,5,s.root(14,4)**-1,'all'),('φT','30',5,14,30,s.root(s.Rational(3,7),4),'all'),
('φT','35',5,14,35,s.root(2,4)**-1,'all'),('SS','1',1,1,1,s.Integer(1),'even'),
('ST','14',1,14,14,s.Integer(1),'all'),('TT','1',14,14,1,1/s.sqrt(14),'even'),
('TT','10',14,14,10,s.root(s.Rational(5,98),4),'odd'),('TT','14',14,14,14,1/s.root(14,4),'even'),
('TT','35′',14,14,35,s.root(s.Rational(5,28),4),'even'),('TT','55',14,14,55,s.root(s.Rational(55,196),4),'even'),
('TT','81',14,14,81,3/s.sqrt(14),'odd')]
allowed=[]
for actual,e in zip(A['group_table'],expected):
    pair,rep,da,db,dr,ex,parity=e
    assert (actual['pair'],actual['rep'],actual['dX'],actual['dY'],actual['dR'],actual['spin_selection'])==(pair,rep,da,db,dr,parity)
    assert s.simplify(ex**4-s.Rational(dr,da*db))==0
    close(actual['group'],float(ex))
    for l in range(5):
        if parity=='all' or (l%2==0)==(parity=='even'):allowed.append((pair,rep,l,float(ex)*h(l)))
assert len(A['group_table'])==15 and len(allowed)==52
# Tensor-product dimensions and exchange eigenspaces independently fix Bose selection.
assert 1+14==5*6//2 and 10==5*4//2
assert 1+14+35+55==14*15//2 and 10+81==14*13//2
assert 5+30+35==5*14
for l,r in enumerate(A['spin_table']):
    k=Fraction(math.factorial(l),odd(2*l-1))
    assert Fraction(r['kappa'])==k
    close(r['factor'],h(l));close(r['raw_combined'],math.sqrt(2*l+1))
    assert k*Fraction(odd(2*l+1),math.factorial(l))==2*l+1
assert s.Rational(3,8)*s.Rational(2,3)==s.Rational(1,4)
# Every listed group factor obeys the symmetric-three-point and identity definition.
for _,_,da,db,dr,_,_ in expected:
    assert Fraction(dr,da*db)/dr**2==Fraction(da,dr*db)/da**2==Fraction(1,da*db*dr)
for d in (1,5,14):close(g(d,d,1)*math.sqrt(d),1)

# Parse actual crossing directly; independently check row deletion, single expansion,
# identity and orthogonality. Import parser helpers without executing the prior audit.
V=runpy.run_path(str(ROOT/'internal/verify_group_normalization.py'))
source=V['SOURCE'].read_text(encoding='utf-8-sig');numeric=V['ACTUAL'].read_text(encoding='utf-8-sig')
labels=[('S',1),('T',1),('A',-1),('V',-1),('V',1),('50',-1),('50',1),('64',-1),('64',1),('T',-1),('175',-1),('S84',1),('S105',1)]
blocks={};maxdiff=0.;count=0
def check_numeric(ex,nu):
    global maxdiff,count
    assert len(ex)==30 and len(nu)==29
    for x,y in zip(V['flatten'](ex[:23]+ex[24:]),V['flatten'](nu)):
        rr=s.expand(s.sympify(x)-s.sympify(y))
        for c in ([rr.coeff(z) for z in rr.free_symbols] or [rr]):
            maxdiff=max(maxdiff,abs(float(c.evalf(30))));count+=1
for label,p in labels:
    blocks[label,p]=V['channel'](source,label,p)
    check_numeric(blocks[label,p],V['channel'](numeric,label,p))
single=V['wl_list'](V['list_after'](source,'"VBlock$Single" ->'))
identity=V['wl_list'](V['list_after'](source,'"VBlock$Identity" ->'))
for marker,ex in [('"VBlock$Single" ->',single),('"VBlock$Identity" ->',identity)]:check_numeric(ex,V['wl_list'](V['list_after'](numeric,marker)))
assert maxdiff<4.3e-137
q=s.Matrix(s.symbols('a b c d e'))
for i in range(30):
    rhs=0
    for key,vec,out in [(('S',1),s.Matrix([q[0],q[2],q[3]]),'s'),(('T',1),s.Matrix([q[1],q[3],q[4]]),'t'),(('V',1),s.Matrix([q[0],q[1]]),'v')]:
        m=s.Matrix(blocks[key][i][0]);m=m.xreplace({v:s.Symbol(str(v).split('_')[0]+'p_'+'_'.join(str(v).split('_')[1:])+'_'+out) for v in m.free_symbols})
        rhs+=(vec.T*m*vec)[0]
    assert s.expand((q.T*s.Matrix(single[i][0])*q)[0]-rhs)==0
    m=s.Matrix(blocks['S',1][i][0]);m=m.xreplace({v:s.Symbol(str(v).split('_')[0]+'p_'+'_'.join(str(v).split('_')[1:])+'_0') for v in m.free_symbols})
    assert s.expand(sum(m)-identity[i][0])==0
tt=[(('S',1),2),(('T',1),2),(('A',-1),1),(('175',-1),0),(('S84',1),0),(('S105',1),0)]
F=s.Matrix([[V['diag_coeff'](blocks[k],row,slot,'F_t_t_t_t') for k,slot in tt] for row in (25,26,27,28)])
H=s.Matrix([[V['diag_coeff'](blocks[k],row,slot,'H_t_t_t_t') for k,slot in tt] for row in (29,30)])
assert s.simplify(F*H.T)==s.zeros(4,2)
assert V['exact_metric_null'](F,H)==(5,[['1']*6])
C=s.Matrix([[-V['diag_coeff'](blocks[k],row,slot,'F_v_t_t_v') for k,slot in [(('V',1),1),(('50',1),0),(('64',1),0)]] for row in (10,11,12)])
assert s.simplify(C*C.T)==s.eye(3)

# All 79 rows: compute factors directly from source dimensions/rank/phase,
# compare N10, fitted intercept and propagated errors, and preserve quality.
PH='5|L0|P-1|b1';SS='1|L0|P+1|b2';TT='14|L0|P+1|b1';JJ='10|L1|P+1|b1';TAU='1|L2|P+1|b1'
aliases={PH:'φ',SS:'S',TT:'T',JJ:'J',TAU:'τ','1|L0|P+1|b1':'1'}
def short(n):
    if n in aliases:return aliases[n]
    rep,L,P,b=n.split('|');return rep.replace('35p','35′')+'['+L[1:]+('+' if P=='P+1' else '−')+','+b[1:]+']'
key=rows(FS.parent/'blind_v0.3.0_20261021_tables/T3_key_OPE.csv')
lookup={(r['channel'],r['source']):r for r in A['converted_key79']}
assert len(lookup)==len(key)==79
prior=json.loads((FS.parent.parent/'paper_style_v030/internal/audit.json').read_text(encoding='utf-8'))
assert prior['table_sha256']['T3_key_OPE.csv']==hashlib.sha256((FS.parent/'blind_v0.3.0_20261021_tables/T3_key_OPE.csv').read_bytes()).hexdigest()
quality={(r['source'],r['channel']):r['quality'] for r in prior['OPE_quality']}
prim=[r for r in rows(FS/'primaries_per_N.csv') if r['N']=='10' and r['in_window']=='True']
prim.sort(key=lambda r:(int(r['C2']),float(r['Delta']),int(r['L']),int(r['P'])))
pid={r['blind_name']:f'P{i:02d}' for i,r in enumerate(prim,1)}
def old(n):return 'stress' if n==TAU else aliases.get(n,pid.get(n))
signed_count=0
for r in key:
    name=short(r['X_blind_name'])+' '+('φ' if r['route']=='phi' else r['route'])+'→'+short(r['Z_blind_name'])
    out=lookup[name,r['source']];l=int(r['rank'])
    fac=g(dimension(r['X_blind_name']),{'phi':5,'S':1,'T':14}[r['route']],dimension(r['Z_blind_name']))*h(l)
    signed=r['phase_convention']=='signed_diagonal_same_state';signed_count+=signed
    if signed and r['route']=='S':fac=-fac
    close(fac,out['factor']);close(float(r['lambda_iso_N10'])*fac,out['ten'])
    close(float(r['lambda_iso_inf'])*fac,out['inf']);close(float(r['err_with_model'])*abs(fac),out['error'])
    assert out['phase_convention']==r['phase_convention'] and out['signed']==signed
    assert ('s' in out['quality'].split(':',1)[1])==signed
    oldchannel=old(r['X_blind_name'])+' '+('φ' if r['route']=='phi' else r['route'])+'→'+old(r['Z_blind_name'])
    assert out['quality']==quality[r['source'],oldchannel]
assert A['leading']['sss']['source']['lambda_iso_N5']>0 and A['leading']['sss']['source']['lambda_iso_N10']<0
for name,factor in [('svv',-1),('vvt',14**-.25),('sss',-1),('stt',-1),('ttt',14**-.25)]:close(A['leading'][name]['factor'],factor)

# Every raw N10 row must give the same multiplier from the source Z and CG,
# without multiplying either one twice.
I=rows(FS/'ope_rows_integer_exact.csv');HB=rows(FS/'ope_rows_stageB_exact.csv')
rawspec=[('phi',PH,SS,0),('phi',PH,TT,0),('S',PH,PH,0),('T',PH,PH,0),('S',SS,SS,0),('S',TT,TT,0),('T',TT,TT,0),('phi',PH,JJ,1),('phi',PH,TAU,2)]
for output,(route,x,z,l) in zip(A['raw_N10'],rawspec):
    frame=HB if l==1 else I
    rr=[r for r in frame if r['N']=='10' and r['route']==route and r['X_blind_name']==x and r['Z_blind_name']==z and r['rank']==str(l) and r['sector']==output['sector'] and r['publishable']=='True']
    assert len(rr)==1;rr=rr[0]
    close(output['Z'],abs(float(rr['normalization_Z_abs'])));close(output['CG_abs'],abs(float(rr['cg_iso'])))
    gg=g(dimension(x),{'phi':5,'S':1,'T':14}[route],dimension(z))
    factor=math.sqrt(2*l+1)*gg/(output['Z']*output['CG_abs'])
    close(factor,output['raw_abs_multiplier']);close(gg*h(l),output['FS_to_beta'])
    close(factor*abs(float(rr['me'])),gg*h(l)*abs(float(rr['lambda_blind'])))

# Scan ratios and independent Vtheta amplitude restoration.
vtheta=[r for r in B['selected_raw_residues'] if r['representation']=='V$theta'][0]
scale=float(vtheta['ope_components'][0]);assert B['Vtheta_basis']==['svv','vvt','sss','stt','ttt']
assert float(B['Vtheta_relative_vector'][1])==1
for src in B['source_hashes']:assert hashlib.sha256(Path(src['path']).read_bytes()).hexdigest()==src['sha256']
efm=Path(next(r['path'] for r in B['source_hashes'] if Path(r['path']).name.startswith('Spectrum_'))).read_text(encoding='utf-8-sig')
assert vtheta['ope_components'][0] in efm.replace('\\\n','').replace('\\\r\n','')
for name,ratio in zip(B['Vtheta_basis'],B['Vtheta_relative_vector']):close(scale*float(ratio),B['leading_absolute_beta_from_Vtheta_factor'][name])
for r in A['ratios']:
    num=A['leading'][r['label']];den=A['leading']['vvt']
    assert den['inf']>den['error']
    corners=[(num['inf']+j*num['error'])/(den['inf']+k*den['error']) for j in (-1,1) for k in (-1,1)]
    close(r['lower'],min(corners));close(r['upper'],max(corners));close(r['inf'],num['inf']/den['inf'])
report={'verdict':'pass_with_scope_qualifications','review_model_requested':'gpt-6-astra','reasoning_effort_requested':'high',
 'group_rows_exact_and_numeric':15,'spin_rows_exact_and_numeric':5,'Bose_allowed_channel_spin_rows_l0_to_4':52,
 'symbolic_rows':30,'numeric_rows':29,'dropped_symbolic_row':24,'numeric_coefficient_comparisons':count,'max_coefficient_residual':maxdiff,
 'single_generic_exact_rows':30,'identity_exact_rows':30,'tt_metric_unique_rank':5,'mixed_orthogonal_exact':True,
 'leading_signed_transforms':5,'raw_N10_rows_verified':9,'key_rows_verified':79,'quality_rows_verified_against_prior_audit':79,'signed_key_rows':signed_count,
 'scan_beta_vvt_fixed':1,'Vtheta_absolute_scale':scale,'ratio_error_method_verified':'rectangle extrema; not a confidence interval',
 'blocking_arithmetic_errors':[],
 'qualifications':['Generic factors are positive magnitude/phase-aligned factors, not universal signed transforms.',
 'S flip applies once to phase-certified diagonal S insertion; preserve finite-N SSS sign crossing.',
 'SSS frozen linear intercept remains unstable and is not validated by the conversion audit.',
 'Spin extension assumes the stated z^Delta block leading normalization; no historical binary hash authenticated.',
 'TT odd-spin rows are Bose-allowed mathematically but frozen FS T-insertion odd-spin extraction remains unverified.',
 '35 and 35-prime are distinct representations despite equal dimensions.',
 'EFM boundary J/stress roots are conditional diagnostics, not Ward authentication.'],
 'recommended_csv':'52 homogeneous rows keyed by external_A, external_B, output_rep, spin; positive factors only. Fields: dimensions, bootstrap_rep_label, spin_exchange_selection, group_factor_exact/numeric, spin_factor_exact/numeric, total_factor_exact/numeric, phase_scope, frozen_FS_extraction_status, target_block_normalization, source_crossing_sha256.'}
(ROOT/'internal/comprehensive_review_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
