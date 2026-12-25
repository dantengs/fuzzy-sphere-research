"""Fit projected KK candidate energies separately from raw-spectrum fits."""
from pathlib import Path
import json
import pandas as pd
from ope import truth,clean
from spectrum import extrapolate_delta, PAPER_EVIDENCE_FIELDS, explicit_PD_fields

def build_candidate_fits(kk_dir,spectrum_dir,out_dir,config):
    kk_dir,spectrum_dir,out_dir=map(Path,(kk_dir,spectrum_dir,out_dir));out_dir.mkdir(parents=True,exist_ok=True)
    cross=pd.read_csv(kk_dir/'cross_N_support.csv',low_memory=False).fillna('')
    fits=[]
    for r in cross.to_dict('records'):
        if not r.get('supporting_Ns'):continue
        ns=[int(n) for n in str(r['supporting_Ns']).split(';') if n and int(n) in config.get('sizes',range(5,11))]
        if not ns:continue
        vals={n:float(r[f'N{n}_projected_Delta']) for n in ns}
        f=extrapolate_delta(vals,config);di=f.pop('lambda_3j_inf')
        row={k:r.get(k,'') for k in ['operator_key','track_id','C2','rep','L','P','rank','paper_id','paper_PD','candidate_category','irrep_unambiguous','supporting_Ns','common_strong_N5_10','common_strong_N6_10']}
        row.update(explicit_PD_fields(r))
        row.update(f,Delta_KK_infinity=di,
            fit_quantity='projected_KK_mode_Delta', raw_spectrum_fit_replaced=False,
            canonical_operator_name=r.get('operator_key',''), name_basis='raw_rep_L_physical_parity_energy_rank_not_KK_mode',
            max_sigma_Delta=max(float(r[f'N{n}_sigma_Delta']) for n in ns),
            min_dominant_weight=min(float(r[f'N{n}_mode_weight']) for n in ns),
            max_projected_K2=max(float(r[f'N{n}_mode_K2']) for n in ns),
            KK_evidence='KK_primary_candidate_pure_energy_state' if max(float(r[f'N{n}_sigmaE']) for n in ns)<=1e-8 else 'KK_primary_candidate_energy_mixed',
            interpretation='finite_saved_window_primary_support;cross_N_rank_hypothesis;not_a_CFT_certificate')
        row['sigma_Delta_interpretation']='finite_N_energy_spread_not_fit_standard_error_or_err_main'
        for n,v in vals.items():row[f'Delta_KK_N{n}']=v
        fits.append(row)
    df=pd.DataFrame(fits)
    if df.empty:df=pd.DataFrame(columns=list(dict.fromkeys(['track_id','candidate_category','paper_id','common_strong_N5_10','common_strong_N6_10','KK_evidence','supporting_Ns','Delta_KK_infinity','max_sigma_Delta','min_dominant_weight',*PAPER_EVIDENCE_FIELDS])))
    df.to_csv(out_dir/'projected_candidate_fits.csv',index=False,float_format='%.15g')
    new=df[df.candidate_category.isin(['paper_blank_primary_candidate','outside_paper_primary_candidate'])].copy()
    new.to_csv(out_dir/'new_projected_primary_fits.csv',index=False,float_format='%.15g')
    paper_new=new[new.paper_id.ne('')].copy()
    paper_new.to_csv(out_dir/'paper_blank_projected_primary_fits.csv',index=False,float_format='%.15g')
    stable=pd.read_csv(spectrum_dir/'stable_numerical.csv')
    annotations=df[['track_id','KK_evidence','supporting_Ns','common_strong_N5_10','common_strong_N6_10','Delta_KK_infinity','max_sigma_Delta','min_dominant_weight']]
    stable=stable.merge(annotations,on='track_id',how='left',validate='one_to_one')
    diagcols=[c for c in ['track_id','N10_lowK_weight','N10_status'] if c in cross]
    stable=stable.merge(cross[diagcols],on='track_id',how='left',validate='one_to_one')
    stable['KK_evidence']=stable.KK_evidence.fillna('no_dominant_lowK_candidate_under_current_gate_not_a_D_assignment')
    stable['KK_CFT_primary_certified']=False
    stable['KK_sigma_Delta_interpretation']='finite_N_energy_spread_not_raw_spectrum_fit_error'
    stable.to_csv(out_dir/'stable_spectrum_with_KK_evidence.csv',index=False,float_format='%.15g')
    summary=dict(candidate_tracks=len(df),new_candidate_tracks=len(new),paper_blank_candidate_tracks=len(paper_new),
        new_common_N5_10=int(new.common_strong_N5_10.map(truth).sum()),paper_blank_common_N5_10=int(paper_new.common_strong_N5_10.map(truth).sum()),
        paper_exists_identity_unresolved_tracks=int((df.candidate_category=='paper_entry_exists_identity_unresolved').sum()),
        CFT_PD_certified=False,
        statement='Published P/D and KK evidence remain separate axes; projected mode fits do not replace raw-spectrum fits; energy spread is not a fit error.')
    (out_dir/'summary.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2)+'\n',encoding='utf-8');return summary
