"""Reduce cached KK-source -> raw-state responses without certifying new OPEs."""
from pathlib import Path
import hashlib,json,math,tomllib
import pandas as pd
from ope import normalize,finite,truth,clean
from fit_policy import extrapolate_policy
from spectrum import PAPER_EVIDENCE_FIELDS, explicit_PD_fields

def build_responses(inputs_root,fullq_root,cached_root,cg_file,spectrum_dir,out_dir,config):
    inputs_root,fullq_root,cached_root,cg_file,spectrum_dir,out_dir=map(Path,(inputs_root,fullq_root,cached_root,cg_file,spectrum_dir,out_dir))
    out_dir.mkdir(parents=True,exist_ok=True)
    cg=json.loads(cg_file.read_text(encoding='utf-8-sig'));audit=json.loads((cg_file.parent/'tensor_odd_crosssector_audit.json').read_text(encoding='utf-8-sig'))
    tensor_validated=bool(audit) and all(r.get('minus_spread',1)<1e-10 for r in audit) and any(r.get('plus_spread',0)>.01 for r in audit)
    raw=pd.read_csv(spectrum_dir/'raw_state_catalog.csv',low_memory=False).fillna('')
    kk=pd.read_csv(spectrum_dir/'kk_to_spectrum.csv').fillna('');kk=kk[abs(kk.threshold-float(config.get('kk_threshold',.25)))<1e-12]
    rawmap={(int(r['N']),r['sector'],int(r['L']),int(r['index'])):r for r in raw.to_dict('records')}
    kkmap={(int(r['N']),r['sector'],int(r['L']),r['label']):r for r in kk.to_dict('records')}
    data=[];evidence=[]
    for n in config.get('sizes',range(5,11)):
        path=cached_root/f'N{n}'/'raw_targets.csv';m=cached_root/f'N{n}'/'export_manifest.toml'
        if not path.exists():continue
        manifest=tomllib.loads(m.read_text(encoding='utf-8-sig'));assert hashlib.sha256(path.read_bytes()).hexdigest()==manifest['sha256']
        f=pd.read_csv(path);assert len(f)==manifest['rows']
        o3=tomllib.loads((inputs_root/f'N{n}'/'ope3.toml').read_text(encoding='utf-8-sig'))
        full=pd.read_csv(fullq_root/f'N{n}'/'xy_blocks_raw.csv')
        source={(r.sector,r.X_label):(r.X_C2,r.X_Delta,r.X_sigmaE) for r in full.itertuples()}
        identities={(r.sector,int(r.rank)):(r.target_window_sha,r.source_window_sha,r.source_projection_sha) for r in full.itertuples()}
        for r in f.to_dict('records'):
            sec=r['sector'];l=int(r['rank']);z=rawmap[(n,sec,l,int(r['Z_raw_index']))]
            assert abs(float(r['Z_raw_energy'])-float(z['energy']))<=1e-8 and abs(float(r['Z_raw_C2'])-float(z['C2']))<=1e-5, 'Raw-target ordering mismatch'
            target_sha,source_sha,projection_sha=identities[(sec,l)]
            assert (r['target_window_sha'],r['source_raw_window_sha'],r['source_projection_sha'])==(target_sha,source_sha,projection_sha)
            if float(z['Delta'])>float(config.get('spectrum_delta_max',6.6)):continue
            c,d,sigma=source[(sec,r['X_label'])];x=kkmap[(n,sec,0,r['X_label'])]
            assert int(round(c))==int(x['C2']) and abs(d-float(x['projected_Delta']))<=1e-7, 'Stale source-mode identity'
            assert abs(sigma-float(x['sigmaE']))<=1e-7 and abs(float(x['threshold'])-.25)<1e-12
            row=dict(r,X_C2=c,Z_C2=int(z['C2']),Z_label=f'raw_i{r["Z_raw_index"]}',
                X_parity_verified_exact=abs(float(x['P_expectation'])-int(x['P']))<1e-6,
                Z_parity_verified_exact=float(z['parity_res'])<1e-6,
                X_P_exact=int(x['P']),Z_P_exact=int(z['P']))
            v=normalize(row,o3,cg,tensor_validated)
            numeric=v.get('lambda_3j',float('nan'))
            if v.get('normalization_status')!='ok':numeric=float('nan')
            response=dict(N=n,sector=sec,insertion=r['insertion'],route=v.get('route'),spin=l,
                X_label=r['X_label'],X_C2=c,X_Delta=d,X_sigmaE=sigma,
                X_sigma_Delta=float(o3['alpha'])*float(sigma),
                sigma_Delta_interpretation='finite_N_source_energy_spread_not_response_fit_error',
                X_canonical_operator_name=x.get('canonical_operator_name',x.get('operator_key','')),
                Z_canonical_operator_name=z.get('canonical_operator_name',z.get('operator_key','')),
                name_basis='linked_raw_rep_L_physical_parity_rank;unlinked_projected_identity_unknown',
                X_raw_track_id=x.get('raw_track_id',''),X_link_status=x['link_status'],
                Z_raw_index=r['Z_raw_index'],Z_raw_state_id=z['raw_state_id'],Z_track_id=z['track_id'],
                Z_C2=z['C2'],Z_P=z['P'],Z_Delta=z['Delta'],Z_paper_PD=z.get('paper_PD',''),Z_paper_id=z.get('paper_id',''),
                X_spectrum_stable=truth(x.get('numerically_stable')),Z_spectrum_stable=truth(z.get('numerically_stable')),
                X_identity_supported=truth(x.get('identity_supported')),Z_identity_supported=truth(z.get('identity_supported')),
                me_1=r['me_1'],me_2=r['me_2'],identity_overlap=r['identity_overlap'],
                connected_component=v.get('me'),normalization_Z=v.get('normalization_Z'),cg_iso=v.get('cg_iso'),
                vacuum_subtraction_term=v.get('vacuum_subtraction_term'),PH_even_factor=v.get('operator_projection_factor'),
                normalized_response_iso=v.get('lambda_iso_route') if finite(numeric) else float('nan'),
                normalized_response_3j=numeric,normalization_status=v.get('normalization_status'),
                CFT_PD_certified=False, CFT_primary_certified=False, CFT_descendant_certified=False,
                conformal_family_identity_certified=False, independent_CFT_OPE=False,
                conformal_family_connection='published_PD_only_no_parent_generator_connection_certified',
                interpretation='finite_N_cylinder_response_not_independent_descendant_CFT_OPE',
                target_window_sha=r['target_window_sha'],source_projection_sha=r['source_projection_sha'],edge_sha256=r['edge_sha256'])
            for prefix,state in (('X',x),('Z',z)):
                response.update({f'{prefix}_{field}':value for field,value in explicit_PD_fields(state).items()})
            response['PD_certification_status']='source_and_target_published_evidence_only_not_CFT_certification'
            data.append(response)
        evidence.append(dict(N=n,rows=len(f),sha256=manifest['sha256']))
    allrows=pd.DataFrame(data)
    allrows.to_csv(out_dir/'responses_all.csv',index=False,float_format='%.15g')
    useful=allrows[(allrows.X_raw_track_id!='')&(allrows.X_Delta>1e-8)&(allrows.Z_Delta>1e-8)&allrows.normalized_response_3j.notna()].copy()
    useful['sector_preference']=useful.sector.map({'s0_s0':0,'s1_s1':1,'s2_s2':2,'s0_s1':3,'s0_s2':4,'s1_s2':5}).fillna(9)
    keys=['N','X_raw_track_id','route','Z_track_id','spin']
    selected=useful.sort_values('sector_preference').drop_duplicates(keys).drop(columns='sector_preference')
    selected.to_csv(out_dir/'responses_selected.csv',index=False,float_format='%.15g')
    fits=[]
    for key,g in selected.groupby(keys[1:]):
        values=dict(zip(g.N,g.normalized_response_3j));f=extrapolate_policy(values,config)
        r=dict(zip(keys[1:],key));r.update({k:v for k,v in f.items() if k!='lambda_3j_inf'})
        r.update(response_intercept=f.get('lambda_3j_inf'),
                 fit_quantity='normalized_finite_N_cylinder_response_3j',error_unit='normalized_response_3j',
                 model_diff_unit='normalized_response_3j',route_diff='',route_diff_status='not_applicable_single_response',
                 route_diff_included_in_err_main=False,sigma_Delta_included_in_err_main=False,
                 CFT_PD_certified=False,CFT_primary_certified=False,CFT_descendant_certified=False,
                 conformal_family_identity_certified=False,independent_CFT_OPE=False,
                 PD_certification_status='source_and_target_published_evidence_only_not_CFT_certification',
                 common_N5_10=set(config['sizes']).issubset(values),
                 common_N6_10=set(config['main_sizes']).issubset(values),
                 Z_paper_PD=str(g.iloc[-1].Z_paper_PD),Z_paper_id=str(g.iloc[-1].Z_paper_id),
                 X_spectrum_stable=bool(g.X_spectrum_stable.all()),Z_spectrum_stable=bool(g.Z_spectrum_stable.all()),
                 identity_supported=bool(g.X_identity_supported.all() and g.Z_identity_supported.all()),
                 interpretation='response_fit_not_independent_descendant_OPE')
        last=g.iloc[-1]
        for prefix in ('X','Z'):
            for field in PAPER_EVIDENCE_FIELDS:
                r[f'{prefix}_{field}']=last.get(f'{prefix}_{field}','')
        r['max_X_sigma_Delta']=float(g.X_sigma_Delta.max())
        r['sigma_Delta_interpretation']='finite_N_source_energy_spread_not_response_fit_error'
        for n,v in values.items():r[f'response_N{n}']=v
        fits.append(r)
    fit=pd.DataFrame(fits)
    fit.to_csv(out_dir/'response_fits.csv',index=False,float_format='%.15g')
    descendants=fit[(fit.Z_paper_PD=='D')&fit.common_N5_10&fit.identity_supported].copy() if len(fit) else fit
    descendants.to_csv(out_dir/'common_published_descendant_responses.csv',index=False,float_format='%.15g')
    stable=descendants[descendants.X_spectrum_stable&descendants.Z_spectrum_stable].copy() if len(descendants) else descendants
    stable.to_csv(out_dir/'stable_published_descendant_responses.csv',index=False,float_format='%.15g')
    summary=dict(rows=len(allrows),selected_rows=len(selected),response_tracks=len(fit),
                 common_published_descendant_tracks=len(descendants),stable_published_descendant_tracks=len(stable),
                 raw_cache_export=evidence,independent_CFT_OPE=False,
                 note='Conformal-descendant responses are separate; no new family connection or independent descendant OPE is certified.')
    (out_dir/'summary.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    return summary
