"""Assemble review tables without changing measured values or CFT labels."""
from pathlib import Path
import json,math
import numpy as np
import pandas as pd

def read(p):
    try:return pd.read_csv(p,low_memory=False)
    except pd.errors.EmptyDataError:return pd.DataFrame()
def truth(v):return str(v).lower() in ('true','1','1.0')

def preferred_routes(routes):
    if routes.empty:return routes.copy()
    r=routes.copy()
    r['fit_priority']=r.fit_status.ne('ok').astype(int)
    r['main_priority']=~r.main_window_complete.map(truth)
    r['all_sizes_priority']=~r.common_all_sizes.map(truth)
    r['publication_priority']=~r.physical_publication_allowed.map(truth)
    r['insertion_priority']=r.route.map({'phi':0,'T':1,'S':2}).fillna(99)
    selected=r.sort_values(['namespace','channel_key','fit_priority','main_priority','all_sizes_priority','publication_priority','insertion_priority','directed_route_key']).drop_duplicates(['namespace','channel_key'])
    return selected.drop(columns=[c for c in selected if c.endswith('_priority')])

def assemble(out,config):
    out=Path(out);routes=read(out/'ope/routes.csv');frame=read(out/'ope/per_N_rows.csv')
    main=out/'tables';main.mkdir(parents=True,exist_ok=True)
    refs={}
    if not routes.empty:
        selected=preferred_routes(routes)
        selected['PD_certification_status']='unverified_CFT_external_state_identity'
        selected['CFT_PD_certified']=False
        selected['CFT_OPE_certified']=False
        selected['value_scope']='finite_saved_window_three_point_response_extrapolation'
        selected['route_diff_status']=np.where(selected.route_diff.notna(),'available_on_matched_main_sizes','no_comparable_alternative_route')
        selected['error_units']='lambda_3j'
        selected['main_error']=selected.err_main
        selected['model_difference']=selected.model_diff
        selected['route_difference']=selected.route_diff
        selected['name_scope']='KK_rank_aliases_with_physical_parity_not_certified_CFT_prime_names'
        selected.to_csv(main/'ope_final.csv',index=False)
        for key,g in selected.groupby('namespace'):
            g.to_csv(main/('ope_integer_final.csv' if key=='integer_KK' else 'ope_half_local_final.csv'),index=False)
    else:selected=routes
    spectrum=read(out/'spectrum/catalog.csv')
    spectrum['route_diff']=np.nan;spectrum['route_diff_status']='not_applicable_to_spectrum'
    spectrum['error_units']='Delta';spectrum['main_error']=spectrum.err_main
    spectrum['model_difference']=spectrum.model_diff
    spectrum['name_scope']='raw_energy_rank_alias_not_a_KK_mode_or_CFT_prime_identity'
    spectrum.to_csv(main/'spectrum_final.csv',index=False)
    common=read(out/'spectrum/common_tracks.csv')
    common['route_diff']=np.nan;common['route_diff_status']='not_applicable_to_spectrum';common['error_units']='Delta'
    common.to_csv(main/'spectrum_common_N5_10.csv',index=False)
    candidates=read(out/'kk_candidates/projected_fits/projected_candidate_fits.csv')
    candidates['route_diff']=np.nan;candidates['route_diff_status']='not_applicable_to_projected_spectrum';candidates['error_units']='Delta'
    candidates.to_csv(main/'projected_KK_spectrum.csv',index=False)
    missing=read(out/'ope/missing_channels.csv')
    if not missing.empty:
        missing['missing_value_is_zero']=False;missing['CFT_PD_certified']=False
    missing.to_csv(main/'unresolved_or_missing_channels.csv',index=False)
    pdstatus={str(k):int(v) for k,v in spectrum.PD_certification_status.fillna('unknown').value_counts().items()}
    summary={'raw_spectrum_tracks':len(spectrum),'common_N5_10_tracks':len(common),'projected_KK_fit_tracks':len(candidates),
        'all_preferred_OPE_curves':len(selected),'integer_preferred_OPE_curves':int((selected.namespace=='integer_KK').sum()) if len(selected) else 0,
        'half_local_preferred_curves':int((selected.namespace=='half_projected_local').sum()) if len(selected) else 0,
        'all_route_curves':len(routes),'matrix_rows':len(frame),'PD_certification_counts':pdstatus,
        'continuum_CFT_PD_certified':0,'continuum_CFT_OPE_certified':0,
        'error_policy':'main/model/route_separate;model_same_main_Ns;route_matched_Ns',
        'missing_rows':len(missing),'scope':'Observed finite-size window and insertion set; no claim of all mathematically allowed CFT OPEs.'}
    (main/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    return summary
