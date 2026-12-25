"""Local independent numerical audit of a manually requested result snapshot."""
from pathlib import Path
import csv,hashlib,importlib.util,json,math,tarfile,tomllib
import pandas as pd

P=Path(__file__).resolve().parent
O=P/'report_20261017_2141'
O.mkdir(exist_ok=True)
with tarfile.open(P/'manual_report_20261017.tar.gz') as t:
    for m in t.getmembers():
        assert (O/m.name).resolve().is_relative_to(O.resolve())
        assert m.isfile() or m.isdir()
    t.extractall(O,filter='data')
snap=json.loads((O/'manual_report_snapshot.json').read_text())
for name,v in snap['files'].items():
    b=(O/name).read_bytes()
    assert len(b)==v['bytes'] and hashlib.sha256(b).hexdigest()==v['sha256'],name
release=P.parent/'xy_ope_final_20261017'
spec=importlib.util.spec_from_file_location('accepted_merge',release/'pipeline'/'merge_analyze.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
gap=pd.read_csv(release/'followup_gap_audit'/'remaining_candidate_values.csv')
new_values=set(); byN=[]; max_control=0.; checks=0; old_total=0; new_component_total=0
keycols=['sector','insertion','rank','X_label','Z_label']
for n in range(5,12):
    d=O/'fullQ'/f'N{n}'
    v=json.loads((d/'validation.json').read_text())
    f=d/'xy_blocks_raw.csv';df=pd.read_csv(f)
    assert v['status']=='ALL_PASS' and len(df)==v['rows']
    assert hashlib.sha256(f.read_bytes()).hexdigest()==v['sha256']
    assert not df.duplicated(keycols).any()
    assert (df.source_discarded_weight==0).all() and (df.source_captured_weight==1).all()
    old=pd.read_csv(release/'inputs'/f'N{n}'/'xy_blocks_raw.csv')
    old=old[old.sector.str.match(r'^s\d_s\d$')].copy()
    merged=old.merge(df,on=keycols,suffixes=('_old','_new'),validate='one_to_one')
    pure=merged[merged.X_sigmaE_old<=1e-8]
    diff=(pure[['me_1_old','me_2_old']].to_numpy()-pure[['me_1_new','me_2_new']].to_numpy())
    cmax=float(abs(diff).max());assert cmax<=1e-7
    max_control=max(max_control,cmax);checks+=diff.size
    oldkeys=set(map(tuple,old[keycols].to_numpy()));newkeys=set(map(tuple,df[keycols].to_numpy()))
    additions=len(newkeys-oldkeys)
    old_total+=len(old);new_component_total+=additions
    cat=mod.load_catalog(release/'inputs'/f'N{n}'/'parity_kk.csv',n)
    cmap={}
    for (sec,l,label),g in cat.groupby(['sector','L','source_state_id']):
        if len(g)==1:cmap[(sec,int(l),label)]=g.iloc[0]
    for r in df.itertuples():
        x=cmap.get((r.sector,0,r.X_label));z=cmap.get((r.sector,int(r.rank),r.Z_label))
        if x is None or z is None:continue
        assert abs(x.Delta-r.X_Delta)<1e-7 and abs(z.Delta-r.Z_Delta)<1e-7
        new_values.add((n,{'gamma2':'phi','tensorG':'T','singlet':'S'}[r.insertion],x.operator_key,z.operator_key,int(r.rank)))
    byN.append(dict(N=n,fullQ_rows=len(df),new_integer_component_rows=additions,old_integer_rows=len(old),
                    retained_old_keys=len(oldkeys&newkeys),old_keys_not_in_new=len(oldkeys-newkeys),
                    pure_control_parts=int(diff.size),max_pure_control_difference=cmax))
gap['fullQ_exact_component_now_measured']=[(r.N,r.route,r.X_operator_key,r.Z_operator_key,r.spin) in new_values for r in gap.itertuples()]
stageB=[];max_J_diff=0.;max_deltaJ_err=0.
for path,validation in snap['validations'].items():
    if not path.startswith('stageB/'):continue
    d=O/path;df=pd.read_csv(d/'xy_blocks_raw.csv');cat=pd.read_csv(d/'projected_catalog.csv')
    assert validation['status']=='ALL_PASS' and len(df)==validation['rows']
    assert hashlib.sha256((d/'xy_blocks_raw.csv').read_bytes()).hexdigest()==validation['sha256']
    assert not df.duplicated(keycols).any()
    for l,g in df.groupby('rank'):
        assert set(g.insertion)=={'gamma2','singlet','tensorG'}
        expected=3*g.X_label.nunique()*g.Z_label.nunique()
        assert len(g)==expected
    assert all(math.isfinite(x) for x in df[['me_1','me_2','X_Delta','Z_Delta','X_K2','Z_K2']].to_numpy().flat)
    ctrl=d/'raw_current_control.toml'
    if ctrl.exists():
        c=tomllib.loads(ctrl.read_text());assert c['status']=='pass' and c['current_P']==1
        max_J_diff=max(max_J_diff,c['absolute_difference']);max_deltaJ_err=max(max_deltaJ_err,abs(c['current_Delta']-2))
    stageB.append(dict(path=path,rows=len(df),candidate_modes=len(cat),
                       scalar_modes_Delta_le5=int(((cat.L==0)&(cat.Delta<=5)).sum())))
summary=dict(time_Asia_Shanghai=snap['time_Asia_Shanghai'],snapshot_SHA_files_verified=len(snap['files']),
             accepted_paths=len(snap['validations']),expected_paths=17,
             fullQ_rows=sum(x['fullQ_rows'] for x in byN),stageB_rows=sum(x['rows'] for x in stageB),
             completed_component_rows=sum(v['rows'] for v in snap['validations'].values()),
             new_integer_component_rows=new_component_total,old_integer_component_rows=old_total,
             pure_source_control_parts=checks,max_pure_source_control_difference=max_control,
             max_raw_phi_J_control_difference=max_J_diff,max_current_Delta_error=max_deltaJ_err,
             byN=byN,stageB=stageB,
             former_gaps_with_exact_fullQ_component=gap.groupby('reason').fullQ_exact_component_now_measured.agg(['count','sum']).to_dict('index'),
             limits=['Matrix rows include zeros and repeated physical channels; they are not unique normalized OPE coefficients.',
                     'StageB uses new local KK states, so no automatic energy-neighbour identification with old catalogue is made.',
                     'N11 half path was still running at the snapshot; no new combined N5-11 physical extrapolation is asserted.'])
gap.to_csv(O/'former_gaps_component_audit.csv',index=False)
(O/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps(summary,indent=2,ensure_ascii=False))
print('N11_LOG_TAIL\n'+snap['log_tails'].get('logs/stageB_N10_11-4221_11.out',''))
