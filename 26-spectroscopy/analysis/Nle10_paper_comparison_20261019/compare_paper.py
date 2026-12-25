"""Compare a reusable N<=10 release with Zhu et al. Tables III and VI."""
from pathlib import Path
import argparse,json,math,sys,tomllib
import pandas as pd

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--release',type=Path,required=True);p.add_argument('--out',type=Path,required=True);v=p.parse_args()
    b=v.release;o=v.out;o.mkdir(parents=True,exist_ok=True)
    # Accept either an unpacked portable archive or the local source project.
    result=b/'results/current'
    if not result.exists():result=b/'results/package_20261019'
    config=json.loads((b/'config.json').read_text(encoding='utf-8'))
    inputs={k:(b/x).resolve() for k,x in config['inputs'].items()}
    a=pd.read_csv(result/'spectrum/paper_identity_audit.csv');cat=pd.read_csv(result/'spectrum/catalog.csv');points=pd.read_csv(result/'spectrum/spectra_all.csv')
    spectrum=a.merge(cat,left_on='N10_track_id',right_on='track_id',suffixes=('_paper','_track'),validate='one_to_one')
    spectrum.to_csv(o/'paper_spectrum_comparison.csv',index=False)
    unresolved=cat[cat.common_N5_10&cat.numerically_stable&~cat.identity_supported].copy()
    unresolved.to_csv(o/'stable_unassigned_candidates.csv',index=False)
    coverage=[]
    for n in config['sizes']:
        q=a.merge(points[points.N==n],left_on='N10_track_id',right_on='track_id',how='left')
        coverage.append(dict(N=n,saved_counterparts=int(q.Delta.notna().sum()),inside_paper_cut=int((q.Delta<5.5).sum()),inside_release_cut=int((q.Delta<=config['spectrum_delta_max']).sum())))
    groups=spectrum.groupby(spectrum.paper_PD_paper.fillna('blank')).agg(rows=('paper_id_paper','size'),common=('common_N5_10','sum'),stable=('numerically_stable','sum')).to_dict('index')
    sys.path.insert(0,str(b/'code'));from ope import extrapolate
    values={}
    for n in config['sizes']:
        h=pd.read_csv(inputs['half']/f'N{n}/xy_blocks_raw.csv');norm=tomllib.loads((inputs['physics']/f'N{n}/ope3.toml').read_text())
        q=h[(h.insertion=='gamma2')&(h['rank']==1)&(h.X_label=='half_KK_C2_2_P-1_m1')&(h.Z_label=='half_KK_C2_3_P1_m1')]
        assert len(q)==1
        values[n]=math.sqrt(3)*abs(q.iloc[0].me_1)/norm['phi_normalization']
    jf=extrapolate(values,config)
    core=pd.read_csv(result/'ope/normalized_named_core.csv');opes=[]
    for name,paper,err in [('phi x phi -> T',1.242,.007),('phi x phi -> S',.235,.008),('phi x phi -> stress (L=2)',.121,.008)]:
        q=core[core.channel==name];assert len(q)==1;r=q.iloc[0]
        opes.append(dict(channel=name,paper_value=paper,paper_error=err,current_value=r.lambda_trace_inf,current_err_main=r.lambda_trace_err_main,
            convention='canonical_I_stress_not_directly_comparable_to_paper_H_squared' if 'stress' in name else 'paper_trace',matrix_elements_available=True))
    opes.insert(1,dict(channel='phi x phi -> J (L=1)',paper_value=.771,paper_error=.003,current_value=jf['lambda_3j_inf'],current_err_main=jf['err_main'],convention='paper_J_sqrt3_raw_ratio',matrix_elements_available=True))
    pd.DataFrame(opes).to_csv(o/'paper_ope_comparison.csv',index=False)
    summary=dict(source='https://arxiv.org/pdf/2306.16435',paper_table_VI_entries=len(a),paper_PD_counts=groups,
        current_N10_rounding_matches=int(a.N10_rounding_agrees.sum()),max_printed_rounding_difference=float(a.N10_paper_Delta_difference.abs().max()),
        common_N5_10_counterparts=int(spectrum.common_N5_10.sum()),stable_paper_entries=int(spectrum.numerically_stable.sum()),linear_window_stable_paper_entries=int(spectrum.linear_window_stable.sum()),
        representation_ambiguity_blocked=int((~a.N10_irrep_unique).sum()),coverage_by_N=coverage,
        stable_unassigned_candidates=len(unresolved),stable_unassigned_inside_paper=int(unresolved.paper_id.notna().sum()),
        stable_unassigned_outside_paper=len(unresolved)-int(unresolved.paper_id.notna().sum()),new_primary_or_descendant_certified=0,ope=opes,
        caveats=['Counterparts across N are raw energy-rank hypotheses within fixed quantum numbers, not wavefunction identity proof.',
                 'Numerical coverage, stability, and P/D family identification are separate claims.',
                 'The Casimir-20 row has its printed spectrum reproduced but its irrep is not independently fixed by C2.',
                 'Current errors use N6-10 plus linear-window variation; quadratic/sqrt/route sensitivities are separate.',
                 'Stress values use different spacetime two-point conventions and must not be compared directly.'])
    (o/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
