"""Reproduce FS OPE alignment from immutable contraction records. No manuscript writes."""
from pathlib import Path
import csv,json,math,hashlib,collections,re
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
D=ROOT/'manuscript_revision_20261028/data'
P=ROOT/'manuscript_skydive_stress_20261108/project'
RAW=ROOT.parent/'fuzzy sphere计算优化/analysis/blind_pd_pipeline/results/blind_v0.3.4_20261023'
hashes={}
def read(p):
    hashes[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
    return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def js(p):
    hashes[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
    return json.loads(p.read_text(encoding='utf-8-sig'))
def write(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def dim(rep): return int(str(rep).replace('p','').replace('prime',''))
def h(l):return math.sqrt(math.factorial(l)/math.prod(range(1,2*l,2)))
factor_rows=read(ROOT/'ope_conversion_blind_astra_20261108/independent_conversion_15x5.csv')
factor_receipt=js(ROOT/'ope_conversion_audit_20261108/astra_blind_comparison.json')
factor_map={(''.join(sorted(r['channel'].split('->')[0])),r['channel'].split('->')[1].replace('prime','p').replace("'",'p'),int(r['ell'])):r for r in factor_rows}
for l in range(5):
    r=factor_map.pop(('tt','35',l));assert int(r['C2_standard'])==16
    factor_map['tt','35p',l]=r
factor_checks=[]
snap=js(ROOT/'source_data/frozen_FS.json')
records={r['id']:r for r in snap['records']}
core={r['primary_blind_name']:r['id'] for r in snap['records'] if r['category']=='P'}
ext={core['5|L0|P-1|b1']:'phi',core['1|L0|P+1|b2']:'s',core['14|L0|P+1|b1']:'t'}
raw={p.name:read(p) for p in RAW.glob('ope_rows_*.csv')}
replay_errors=[]
def replay(r):
    v=float(r['spin_factor'])*float(r['me'])/float(r['normalization_Z_used'])/float(r['cg_iso'])
    e=abs(abs(v)-float(r['lambda_iso_magnitude']))
    assert e<1e-9,(e,r)
    replay_errors.append(e)
    return float(r['lambda_iso_signed']) if r['phase_convention']=='signed_diagonal_same_state' else abs(v)
def classify(x,y,z,rank):
    legs=[x,y,z];external=[i for i,a in enumerate(legs) if a['id'] in ext]
    if len(external)<2:return dict(alignment_status='outside_external_scalar_system',reason='fewer than two established phi,s,t external states')
    exchange=next((i for i in range(3) if i not in external),2)
    pair=[i for i in range(3) if i!=exchange]
    if any(legs[i]['L']!=0 for i in pair):return dict(alignment_status='general_spinning_not_aligned',reason='external spin requires independent tensor basis')
    l=legs[exchange]['L']; rep=legs[exchange]['rep']; names=[ext[legs[i]['id']] for i in pair]
    product=frozenset(names)
    allowed={frozenset(['phi']):{'1':'even','10':'odd','14':'even'},frozenset(['s']):{'1':'even'},frozenset(['t']):{'1':'even','10':'odd','14':'even','35p':'even','55':'even','81':'odd'},frozenset(['phi','s']):{'5':'all'},frozenset(['s','t']):{'14':'all'},frozenset(['phi','t']):{'5':'all','30':'all','35':'all'}}
    mask=allowed[product].get(rep)
    ok=mask and (mask=='all' or l%2==(mask=='odd'))
    if not ok:return dict(alignment_status='selection_rule_forbidden',reason='mixed scalar representation/spin selection rule')
    if x['L']!=0 or rank!=z['L']:return dict(alignment_status='tensor_orientation_unverified',reason='source is not saved scalar-source rank-r exchange contraction')
    g=(dim(z['rep'])/(dim(x['rep'])*dim(y['rep'])))**.25
    key=(''.join(sorted('v' if name=='phi' else name for name in names)),rep,l)
    audited=factor_map[key];assert audited['allowed']=='True'
    target_g=float(audited['total_STF_to_solver_numeric']);iso_reorientation=math.sqrt(dim(z['rep'])/dim(legs[exchange]['rep']))
    assert abs(g-target_g*iso_reorientation)<1e-14
    factor_checks.append(key)
    return dict(alignment_status='aligned_magnitude_or_saved_signed',reason='source isometric CG orientation retained; scalar-leg permutation only when needed',bootstrap_pair=' '.join(names),exchange_rep=rep,exchange_spin=l,exchange_identity=legs[exchange]['id'],source_orientation='X x insertion -> Z',group_factor=g,target_group_factor=target_g,source_to_bootstrap_iso_magnitude_factor=iso_reorientation)

catalog=[]
for a in snap['ope']['accepted']:
    x,y,z=[records[a[k]] for k in ['X_spectrum_id','insertion_spectrum_id','Z_spectrum_id']]
    c=classify(x,y,z,a['rank'])
    for n in a['Ns']:
        ref=a['per_N_row_reference'][str(n)];fn,line=ref.split(':');r=raw[fn][int(line)-2]
        assert r['N']==str(n) and r['X_track']==a['X_track'] and r['Z_track']==a['Z_track']
        assert r['parity_allowed']=='True' and r['odd_tensor_unverified']!='True'
        replay(r);iso=float(r['lambda_iso_signed']) if a['phase_convention']=='signed_diagonal_same_state' else float(r['lambda_iso_magnitude']);assert abs(iso-a['values'][str(n)])<1e-9
        q=dict(catalogue='retained_cross_size_76_routes',route_id=a['ope_id'],N=n,insertion=a['route'],rank=a['rank'],X_identity=x['id'],Z_identity=z['id'],X_track=a['X_track'],Z_track=a['Z_track'],X_rep=x['rep'],Z_rep=z['rep'],X_spin=x['L'],Z_spin=z['L'],phase=a['phase_convention'],source_file=str(RAW/fn),source_key=ref,lambda_iso=iso,source_lambda_iso=r['lambda_iso_signed'] if a['phase_convention']=='signed_diagonal_same_state' else r['lambda_iso_magnitude'],replay_lambda_iso_magnitude=abs(float(r['spin_factor'])*float(r['me'])/float(r['normalization_Z_used'])/float(r['cg_iso'])),me=r['me'],Z_normalization=r['normalization_Z_used'],cg_iso=r['cg_iso'],c_r=r['spin_factor'],**c)
        if 'group_factor' in c:q.update(beta=iso*c['group_factor'],old_beta=iso*c['group_factor']*h(c['exchange_spin']))
        catalog.append(q)

# N12 uses the strict retained catalogue, not an inferred low-N substitute.
rows12=read(D/'n12_strict_ope_catalogue.csv')
tracks=read(D/'frozen_primary_tracks.csv');modes=read(D/'N12_all_projected_modes_evidence.csv')
track12={}
for t in tracks:
    mm=[m for m in modes if all(m[k]==t[k] for k in ['C2','L','P']) and t['Delta_N12'] and abs(float(m['Delta'])-float(t['Delta_N12']))<1e-9]
    if len(mm)==1:track12[t['track_id']]=mm[0]['phys_id']
phys_to_rec={track12[r['primary_track']]:r for r in snap['records'] if r.get('primary_track') in track12 and r['category']=='P'}
rep_c={0:'1',2:'5',3:'10',5:'14',6:'35',8:'35p',9:'30',10:'81',14:'55'}
insert={'phi':records[core['5|L0|P-1|b1']],'S':records[core['1|L0|P+1|b2']],'T':records[core['14|L0|P+1|b1']]}
for i,r in enumerate(rows12,2):
    assert r['parity_allowed']=='True' and r['odd_tensor_unverified']!='True'
    x=phys_to_rec.get(r['X_phys_id'],dict(id=r['X_phys_id'],L=0,rep=rep_c[int(float(r['X_C2']))]))
    z=phys_to_rec.get(r['Z_phys_id'],dict(id=r['Z_phys_id'],L=int(r['Z_L']),rep=r['Z_rep']))
    y=insert[r['route']];c=classify(x,y,z,int(r['rank']))
    replayed=replay(r);source_iso=r['lambda_iso_signed'] if r['phase_convention']=='signed_diagonal_same_state' else r['lambda_iso_magnitude'];iso=float(source_iso)
    q=dict(catalogue='N12_strict_177_contractions',route_id='',N=12,insertion=r['route'],rank=r['rank'],X_identity=x['id'],Z_identity=z['id'],X_phys_id=r['X_phys_id'],Z_phys_id=r['Z_phys_id'],X_rep=x['rep'],Z_rep=z['rep'],X_spin=x['L'],Z_spin=z['L'],phase=r['phase_convention'],source_file=str(D/'n12_strict_ope_catalogue.csv'),source_key=f'csv_line:{i}',lambda_iso=iso,source_lambda_iso=source_iso,replay_lambda_iso_magnitude=abs(replayed),me=r['me'],Z_normalization=r['normalization_Z_used'],cg_iso=r['cg_iso'],c_r=r['spin_factor'],**c)
    if 'group_factor'in c:q.update(beta=iso*c['group_factor'],old_beta=iso*c['group_factor']*h(c['exchange_spin']))
    catalog.append(q)
current=js(P/'data/N12_phiphiJ_blind.json');v=current['values'];norm=current['normalization']
assert abs(v['lambda_iso']-v['abs_ME']*norm['c1']/norm['Z_phi']/norm['abs_CG_iso'])<1e-12
catalog.append(dict(catalogue='N12_blind_current_20261106',N=12,route_id='blind_phi_phi_J',insertion='phi',rank=1,exchange_spin=1,exchange_rep='10',bootstrap_pair='phi phi',lambda_iso=v['lambda_iso'],group_factor=(10/25)**.25,beta=v['lambda_iso']*(10/25)**.25,old_beta=v['lambda_iso']*(10/25)**.25,phase='magnitude_phase_not_fixed',source_file=str(P/'data/N12_phiphiJ_blind.json'),source_key='values.lambda_iso',alignment_status='aligned_magnitude_or_saved_signed',reason='separately adopted blind current; no replacement of strict catalogue'))
write('all_routes_alignment.csv',catalog)

# Publication cells selected by physical identities and microscopic insertion.
def select(n,route,x,z):
    rr=[r for r in catalog if r['N']==n and r['insertion']==route and r.get('X_identity')==x and r.get('Z_identity')==z]
    assert len(rr)==1,(n,route,x,z,len(rr));return rr[0]
v_id,s_id,t_id=[core[k] for k in ['5|L0|P-1|b1','1|L0|P+1|b2','14|L0|P+1|b1']]
cells=[]
def cell(label,quantity,n,num,den=None,old_display=None):
    value=num['beta']/(den['beta'] if den else 1);old=num['old_beta']/(den['old_beta'] if den else 1)
    cells.append(dict(table_label=label,quantity=quantity,N=n,insertion=num['insertion']+('/'+den['insertion'] if den else ''),source_keys=num['source_file']+'#'+num['source_key']+(' / '+den['source_file']+'#'+den['source_key'] if den else ''),lambda_iso_numerator=num['lambda_iso'],G_numerator=num['group_factor'],lambda_iso_denominator=den['lambda_iso'] if den else '',G_denominator=den['group_factor'] if den else '',old_full_precision=old,new_full_precision=value,old_display=old_display or f'{old:.3f}',new_display=f'{value:.3f}',phase=num['phase'],basis='G times original lambda_iso; no extra h_ell; source-leg orientation retained'))
for n in [10,11,12]:
    den=select(n,'T',v_id,v_id)
    for quantity,route,x,z in [('phiphi_s/phiphi_t','S',v_id,v_id),('ttt/phiphi_t','T',t_id,t_id),('stt/phiphi_t','S',t_id,t_id),('sss/phiphi_t','S',s_id,s_id)]:
        num=select(n,route,x,z);cell('tab:ope',quantity,n,num,den)
        if n>=11:cell('tab:opecomparison',quantity,n,num,den)
    cell('tab:ope','normalization_identity',n,den,den,'1')
    if n>=11:
        cell('tab:opecomparison','phiphi_s/phiphi_t_alternative',n,select(n,'phi',v_id,s_id),select(n,'phi',v_id,t_id))
        cell('tab:opecomparison','stt/phiphi_t_alternative',n,select(n,'T',s_id,t_id),den)
    named=[('phiphi_J','phi',v_id,core['10|L1|P+1|b1']),('phiphi_T','phi',v_id,core['1|L2|P+1|b1']),('tphi_M6','phi',t_id,core['30|L0|P-1|b1'])]
    for quantity,route,x,z in named:
        num=catalog[-1] if n==12 and quantity=='phiphi_J' else select(n,route,x,z)
        cell('tab:ope',quantity,n,num)
        if n>=11:cell('tab:opecomparison',quantity,n,num)
    if n>=11:
        for quantity,route,x,z in [('ss_T','S',s_id,core['1|L2|P+1|b1']),('tt_T','T',t_id,core['1|L2|P+1|b1']),('tphi_M6_alternative','T',v_id,core['30|L0|P-1|b1']),('tt_M8','T',t_id,core['55|L0|P+1|b1'])]:cell('tab:opecomparison',quantity,n,select(n,route,x,z))
for quantity,route,x,z in [('higher_phi_phi_10','phi',v_id,core['10|L1|P+1|b3']),('tphi_35','phi',t_id,core['35|L1|P-1|b1']),('tt_35p','T',t_id,core['35p|L0|P+1|b1'])]:cell('tab:opecomparison',quantity,11,select(11,route,x,z))
tex_values={}
orders={
 'paper_scalar_ope.tex':('tab:ope',['phiphi_s/phiphi_t','normalization_identity','ttt/phiphi_t','stt/phiphi_t','sss/phiphi_t','phiphi_J','phiphi_T','tphi_M6'],[12,11,10]),
 'appendix_ope_comparison.tex':('tab:opecomparison',['phiphi_s/phiphi_t','phiphi_s/phiphi_t_alternative','stt/phiphi_t','stt/phiphi_t_alternative','ttt/phiphi_t','sss/phiphi_t','phiphi_J','tt_J','phiphi_T','ss_T','tt_T','tphi_M6','tphi_M6_alternative','tt_M8','higher_phi_phi_10','tphi_35','tt_35p'],[12,11])}
for filename,(label,quantities,sizes) in orders.items():
    path=P/filename;hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest()
    lines=[(i,l) for i,l in enumerate(path.read_text(encoding='utf-8').splitlines(),1) if l.startswith(r'\rowstrut')]
    assert len(lines)==len(quantities)
    for quantity,(line_no,line) in zip(quantities,lines):
        parts=line.split('&')[-len(sizes):]
        for n,part in zip(sizes,parts):
            m=re.search(r'(?<!\d)(\d+\.\d+|\d+)',part)
            if m:tex_values[label,quantity,n]=(m[1],str(path),line_no)
assert len(tex_values)==len(cells)==53
for c in cells:
    display,source,line=tex_values[c['table_label'],c['quantity'],c['N']]
    assert float(display)==float(c['old_display']),(c,display)
    c.update(old_display=display,old_display_source=source,old_display_line=line)
    if c['quantity']=='normalization_identity':c['new_display']='1'
write('publication_cells.csv',cells)
# All records in the adopted v0.3.4 raw release, including missing/forbidden and
# non-publishable rows. Conversion eligibility does not promote a state or copy.
archive=[]
bytrack={r['primary_track']:r for r in snap['records'] if r['category']=='P' and r.get('primary_track')}
accepted_keys={(r['source_file'],r['source_key']) for r in catalog}
for fn,rawrows in raw.items():
    for line,r in enumerate(rawrows,2):
        q={k:r.get(k,'') for k in ['N','sector','namespace','route','insertion','rank','X_track','Z_track','X_blind_name','Z_blind_name','X_phys_id','Z_phys_id','X_C2','Z_C2','Z_L','Z_rep','X_P','Z_P','parity_allowed','X_Delta','Z_Delta','cg_status','cg_iso','cg_signed_used','spin_factor','normalization_Z_used','me','lambda_iso_signed','lambda_iso_magnitude','phase_convention','Bose_forbidden','odd_tensor_unverified','publishable','contraction_status']}
        source=str(RAW/fn);key=f'{fn}:{line}'
        q.update(source_file=source,source_key=key,adopted_selected_record=(source,key) in accepted_keys,beta_magnitude='',archive_status='unconverted_missing_or_unsupported_CG')
        if r.get('lambda_iso_magnitude') and r.get('cg_iso') and r.get('normalization_Z_used') and r.get('spin_factor'):
            replay(r)
            def rawleg(prefix):
                if r.get(prefix+'_track') in bytrack:return bytrack[r[prefix+'_track']]
                name=r.get(prefix+'_blind_name','');m=re.search(r'^([^|]+)\|L(\d+)\|',name)
                rep=m[1] if m else (r.get(prefix+'_rep') or rep_c.get(int(float(r[prefix+'_C2']))))
                spin=int(m[2]) if m else (int(r['Z_L']) if prefix=='Z' else 0)
                return dict(id=r.get(prefix+'_phys_id'),rep=rep,L=spin)
            x,z=rawleg('X'),rawleg('Z')
            if x['rep'] and z['rep'] and r['route'] in insert:
                c=classify(x,insert[r['route']],z,int(r['rank']))
                q.update({k:v for k,v in c.items() if k not in ['alignment_status']})
                q['archive_status']=c['alignment_status']
                if 'group_factor'in c:
                    q['beta_magnitude']=float(r['lambda_iso_magnitude'])*c['group_factor']
                    q['archive_status']='converted_component_only_acceptance_not_inferred'
            else:q['archive_status']='unconverted_identity_or_representation_unresolved'
        if r.get('parity_allowed')=='False':q.update(archive_status='parity_forbidden',beta_magnitude='',reason='source physical parity selection rule fails; raw residual retained only')
        elif r.get('odd_tensor_unverified')=='True':q.update(archive_status='odd_tensor_orientation_unverified',beta_magnitude='',reason='odd-rank tensor insertion excluded by original source convention')
        archive.append(q)
write('raw_v034_archive_alignment.csv',archive)
n12_archive=[]
for line,r in enumerate(read(D/'n12_ope_review.csv'),2):
    q={k:r.get(k,'') for k in ['N','sector','namespace','route','rank','X_track','Z_track','X_phys_id','Z_phys_id','X_C2','Z_C2','X_P','Z_P','parity_allowed','cg_status','phase_convention','publishable','X_identity','Z_identity','ds_identity_status','publishable_ds','eligible_strict','Bose_forbidden','odd_tensor_unverified']}
    q.update(source_file=str(D/'n12_ope_review.csv'),source_key=f'csv_line:{line}',lambda_iso_magnitude=r['lambda_iso_magnitude'],beta_magnitude='',alignment_status='missing_or_unsupported_CG')
    if all(r.get(k) for k in ['lambda_iso_magnitude','cg_iso','normalization_Z_used','spin_factor']):
        replay(r)
        x=phys_to_rec.get(r['X_phys_id'],dict(id=r['X_phys_id'],L=0,rep=rep_c.get(int(float(r['X_C2'])))))
        z=phys_to_rec.get(r['Z_phys_id'],dict(id=r['Z_phys_id'],L=int(r['Z_L']),rep=r['Z_rep']))
        if x['rep'] and z['rep']:
            c=classify(x,insert[r['route']],z,int(r['rank']));q.update(c)
            if 'group_factor'in c:q.update(beta_magnitude=float(r['lambda_iso_magnitude'])*c['group_factor'],alignment_status='converted_component_only_acceptance_not_inferred')
        else:q['alignment_status']='representation_unresolved'
    if r.get('parity_allowed')=='False':q.update(alignment_status='parity_forbidden',beta_magnitude='',reason='source physical parity selection rule fails')
    elif r.get('odd_tensor_unverified')=='True':q.update(alignment_status='odd_tensor_orientation_unverified',beta_magnitude='',reason='original source excludes odd-rank tensor insertion')
    n12_archive.append(q)
write('raw_N12_review_archive_alignment.csv',n12_archive)
V055=ROOT/'dqcp-vst-mixing-data/fuzzy_sphere/ope/v055'
v055=[]
core_byname={r['primary_blind_name']:r for r in insert.values()}
def v055leg(name,rep='',spin=''):
    if name in core_byname:return core_byname[name]
    m=re.search(r'^([^|]+)\|L(\d+)\|',name)
    if m:return dict(id='v055:'+name,rep=m[1],L=int(m[2]))
    return dict(id='v055:'+name,rep=rep,L=int(spin or 0))
for fn in ['integer_exact.csv','stageb_exact.csv','half_production.csv']:
    path=V055/fn
    for line,r in enumerate(read(path),2):
        q={k:r.get(k,'') for k in ['N','sector','namespace','route','rank','X_track','Z_track','X_blind_name','Z_blind_name','X_phys_id','Z_phys_id','X_P','Z_P','parity_allowed','cg_status','phase_convention','publishable','X_identity','Z_identity','ds_identity_status','publishable_ds','Bose_forbidden','odd_tensor_unverified','contraction_status']}
        q.update(dataset='v055_separate_not_adopted',source_file=str(path),source_key=f'csv_line:{line}',lambda_iso_magnitude=r['lambda_iso_magnitude'],beta_magnitude='',alignment_status='missing_or_unsupported_CG')
        if all(r.get(k) for k in ['lambda_iso_magnitude','cg_iso','normalization_Z_used','spin_factor']):
            replay(r)
            x=v055leg(r['X_blind_name'],rep_c.get(int(float(r['X_C2']))),0)
            z=v055leg(r['Z_blind_name'],r['Z_rep'],r['Z_L'])
            if x['rep'] and z['rep']:
                c=classify(x,insert[r['route']],z,int(r['rank']));q.update(c)
                if 'group_factor'in c:
                    q.update(beta_magnitude=float(r['lambda_iso_magnitude'])*c['group_factor'],alignment_status='converted_component_only_acceptance_not_inferred')
            else:q['alignment_status']='representation_unresolved'
        if r.get('parity_allowed')=='False':q.update(alignment_status='parity_forbidden',beta_magnitude='',reason='source physical parity selection rule fails; raw residual retained only')
        elif r.get('odd_tensor_unverified')=='True':q.update(alignment_status='odd_tensor_orientation_unverified',beta_magnitude='',reason='odd-rank tensor insertion excluded by original source convention')
        v055.append(q)
write('v055_independent_raw_alignment.csv',v055)
curves=[]
for line,r in enumerate(read(V055/'cross_size_curves.csv'),2):
    q=dict(r,source_file=str(V055/'cross_size_curves.csv'),source_key=f'csv_line:{line}',dataset='v055_separate_not_adopted')
    x,z=[v055leg(r[k]) for k in ['X_blind_name','Z_blind_name']]
    c=classify(x,insert[r['route']],z,int(r['rank']));q.update(c)
    signs=[int(re.search(r'\|P([+-]?\d+)\|',r[k])[1]) for k in ['X_blind_name','Z_blind_name']]
    parity=signs[0]*signs[1]==(-1 if r['route']=='phi' else 1)
    odd=r['route']=='T' and int(r['rank'])%2==1
    q.update(parity_allowed=parity,odd_tensor_unverified=odd)
    if not parity:q.update(alignment_status='parity_forbidden',reason='saved source physical parity rule PX*PZ=INS_P fails')
    elif odd:q.update(alignment_status='odd_tensor_orientation_unverified',reason='odd-rank tensor insertion excluded by original source convention')
    elif 'group_factor'in c:
        for n in range(5,13):
            value=r.get(f'lambda_iso_N{n}')
            q[f'beta_N{n}']=float(value)*c['group_factor'] if value else ''
        q['alignment_status']='converted_saved_series_not_independent_fit_or_adoption'
    curves.append(q)
write('v055_independent_series_alignment.csv',curves)
qa055=dict(raw_rows=len(v055),series=len(curves),raw_status=dict(collections.Counter(r['alignment_status'] for r in v055)),series_status=dict(collections.Counter(r['alignment_status'] for r in curves)))
for r in factor_rows:
    if r['allowed']=='True':assert abs(float(r['total_STF_to_solver_numeric'])-(int(r['d_R'])/(int(r['d_a'])*int(r['d_b'])))**.25)<1e-14
assert abs(catalog[-1]['group_factor']-float(factor_map['vv','10',1]['total_STF_to_solver_numeric']))<1e-14
coverage=[]
for name,rows,status in [('adopted',catalog,'alignment_status'),('raw_v034',archive,'archive_status'),('raw_N12_review',n12_archive,'alignment_status'),('raw_v055',v055,'alignment_status')]:
    for (n,s),count in collections.Counter((r['N'],r[status]) for r in rows).items():coverage.append(dict(dataset=name,N=n,status=s,count=count))
write('coverage_by_size.csv',coverage)
write('unavailable_publication_cells.csv',[dict(table_label='tab:opecomparison',quantity=q,N=n,value='',reason='No adopted same-route accepted measurement; keep dash') for q,n in [('tt_J',11),('tt_J',12),('higher_phi_phi_10',12),('tphi_35',12),('tt_35p',12)]])
change_inventory=[
 ('03_a_comprehensive_spectrum_and_set_of_ope_coefficients.tex','eq:lambdaconversionmain','Remove h_ell from solver conversion; surrounding spin-factor sentence changes. Existing scalar ratios/current/M6 numerical prose remains valid.'),
 ('04_ope_coefficients_from_matrix_elements.tex','sec:fuzzyope','Change lambda_phiphiT=sqrt(2/3) f_phiphiT to lambda_phiphiT=f_phiphiT. Keep c_r and CG extraction unchanged.'),
 ('01_ope_normalization_and_conversion.tex','eq:appendixOPEconversion','Change G h_ell lambda_iso to G lambda_iso; no extra h_ell. Keep f_STF=0.2730217774 and lambda_iso=0.6104952537 unchanged.'),
 ('appendix_conversion.tex','tab:conversion','All internal G values unchanged. Remove caption claim that h_ell is an extra solver conversion.'),
 ('paper_scalar_ope.tex','tab:ope','Change three phi-phi-stress FS entries; see publication_cells.csv. All other cells unchanged.'),
 ('appendix_ope_comparison.tex','tab:opecomparison','Change six stress FS entries; see publication_cells.csv. Other cells and 23 percent M8 statement unchanged.'),
 ('appendix_ope_extraction_details.tex','eq:extractionappendix','No coefficient change; c_r, CG and phase conventions remain original.'),
 ('appendix_extraction.tex','Microscopic insertion routes','No coefficient change; preserve signed singlet normalization and tensor rank contraction.'),
 ('appendix_fit_protocol.tex','tab:extrapolationprotocol','Only identifies the accepted f_phi_phi_t structure, no OPE intercept printed. Keep its original f=lambda_iso convention; its scalar G is unchanged. Do not relabel conditional envelope as statistical error.'),
 ('source_data/FS_conditional_limits.csv','O042/O062','Stored lambda infinity=1.247 and sys=0.057 are rounded ISO/f values, not full precision. Preserve them; if displaying beta, convert the original underlying fit/envelope with G=(14/25)^(1/4), not rounded values.'),
 ('manuscript_revision_20261028/data/OPE_canonical_component.csv','canonical_component','f values remain unchanged. May add explicitly named solver beta column derived from original lambda_iso; do not overwrite f.'),
 ('manuscript_revision_20261028/data/scalar_OPE_routes.csv','all scalar routes','Already G-normalized scalar values/ratios; unchanged.'),
 ('manuscript_revision_20261028/data/n12_strict_ope_catalogue.csv','177 original rows','Keep raw iso data unchanged; pair with all_routes_alignment.csv.'),
 ('primary_comparison_tables_20261030/data/representative_OPE_routes_full_precision.csv','historical source derivative','Iso values unchanged; historical text using old spin conversion is not an active manuscript module.'),
 ('project/data/AB_C_ope_coefficients_full_precision.csv','all bootstrap entries','No FS conversion applies; saved Spectrum coefficients remain unchanged.'),
]
write('affected_content_inventory.csv',[dict(file=f,label=k,action=a) for f,k,a in change_inventory])
qa=dict(input_sha256=hashes,source_replay_count=len(replay_errors),max_absolute_replay_error=max(replay_errors),catalogue_counts=dict(collections.Counter(r['catalogue'] for r in catalog)),alignment_counts=dict(collections.Counter(r['alignment_status'] for r in catalog)),raw_archive_count=len(archive),raw_archive_status=dict(collections.Counter(r['archive_status'] for r in archive)),publication_cells=len(cells),tex_display_cells_independently_checked=len(tex_values),changed_cells=sum(abs(r['old_full_precision']-r['new_full_precision'])>1e-12 for r in cells),retained_route_count=len(snap['ope']['accepted']),scope='All 76 retained routes at N5-11; all 177 strict N12 entries; adopted N12 blind current. No new physics computations; no identity matching by numerical agreement.',boundary='Routes outside external scalar system preserved without beta; no assertion of individual bootstrap state pairing. Raw archive conversions do not certify state acceptance or tensor phase.')
(HERE/'QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
(HERE/'QA_factor_binding.json').write_text(json.dumps(dict(source_factor_rows=len(factor_rows),allowed_rows_verified=sum(r['allowed']=='True' for r in factor_rows),classified_rows_checked=len(factor_checks),distinct_target_channel_spins_checked=len(set(factor_checks)),factor_column='total_STF_to_solver_numeric',source_iso_reorientation='sqrt(d_source_output/d_bootstrap_exchange), scalar legs only; magnitudes unless saved signed phase',rep35_resolution='tt->35 in independent table has C2_standard=16, corresponding to manuscript 35prime; vt->35 is the other representation',beta_numeric_input='original saved source lambda_iso, not replay rounded float or old publication value',input_sha256={str(p):hashes[str(p)] for p in [ROOT/'ope_conversion_blind_astra_20261108/independent_conversion_15x5.csv',ROOT/'ope_conversion_audit_20261108/astra_blind_comparison.json']}),indent=2),encoding='utf-8')
(HERE/'QA_v055.json').write_text(json.dumps(qa055,ensure_ascii=False,indent=2),encoding='utf-8')
(HERE/'QA_N12_review.json').write_text(json.dumps(dict(raw_rows=len(n12_archive),status=dict(collections.Counter(r['alignment_status'] for r in n12_archive)),strict_rows=sum(r['eligible_strict']=='True' for r in n12_archive)),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in qa.items() if k!='input_sha256'},ensure_ascii=False,indent=2))
