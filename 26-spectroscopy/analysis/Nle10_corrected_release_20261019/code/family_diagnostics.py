"""Conditional scalar-parent spacing tests; never assign a conformal family."""
from pathlib import Path
import json
import pandas as pd
from ope import clean
from spectrum import extrapolate_delta, PAPER_EVIDENCE_FIELDS, explicit_PD_fields


def expected_descendant_parity(parent_parity,level):
    """Preserve the project's exported P in the existing conditional test.

    Exported P may have its orbital (-1)^L factor removed. It must not be
    replaced with a Cartesian point-inversion rule without an independent
    convention check. This helper does not certify a descendant connection.
    """
    if parent_parity not in (-1,1) or int(level)!=level or level<0:
        raise ValueError('Physical parity and nonnegative integer level required')
    return int(parent_parity)

def build_family_diagnostics(spectrum_dir,out_dir,config):
    spectrum_dir,out_dir=map(Path,(spectrum_dir,out_dir));out_dir.mkdir(parents=True,exist_ok=True)
    cat=pd.read_csv(spectrum_dir/'catalog.csv',low_memory=False).fillna('')
    points=pd.read_csv(spectrum_dir/'spectra_all.csv',low_memory=False)
    result=[]
    for name in ('phi','S','T'):
        pp=cat[cat.core_name==name]
        if len(pp)!=1:continue
        parent=pp.iloc[0]
        for L,level in ((0,2),(1,1),(2,2)):
            expected_P=expected_descendant_parity(int(parent.P),level)
            candidates=cat[(cat.C2==parent.C2)&(cat.L==L)&(cat.P==expected_P)&(cat.paper_PD=='D')]
            candidates=candidates.sort_values('rank')
            if candidates.empty:continue
            child=candidates.iloc[0] # Fixed raw rank among published D; never nearest-gap selection.
            a=points[points.track_id==parent.track_id][['N','Delta']]
            b=points[points.track_id==child.track_id][['N','Delta']]
            paired=a.merge(b,on='N',suffixes=('_parent','_child'),validate='one_to_one')
            paired=paired[(paired.Delta_parent<=config['spectrum_delta_max'])&(paired.Delta_child<=config['spectrum_delta_max'])]
            values={int(r.N):r.Delta_child-r.Delta_parent-level for r in paired.itertuples()}
            fit=extrapolate_delta(values,config);res=fit.pop('lambda_3j_inf')
            row=dict(parent_hypothesis=name,parent_track_id=parent.track_id,child_track_id=child.track_id,
                child_paper_id=child.paper_id,child_paper_PD=child.paper_PD,child_spin=L,hypothesized_level=level,
                parent_P=int(parent.P),expected_child_P=expected_P,child_P=int(child.P),
                parity_hypothesis='project_exported_P_preserved_conditional;not_an_independent_point_inversion_assignment',
                parity_convention='P_phys=PH_segment*PH_vacuum*(-1)^L;normal_derivative_branch_preserves_reported_P;epsilon_branch_requires_separate_test',
                parent_numerically_stable=parent.numerically_stable,child_numerically_stable=child.numerically_stable,
                residual_infinity=res,**fit,
                fit_quantity='paired_raw_Delta_child_minus_parent_minus_level',
                PD_certification_status='published_child_D_label_and_conditional_parent_hypothesis_only',
                CFT_PD_certified=False,CFT_primary_certified=False,CFT_descendant_certified=False,
                conformal_family_identity_certified=False,
                conformal_family_connection='conditional_spacing_test_not_generator_connection',
                interpretation='conditional_parent_test_not_a_family_assignment;paired_differences_fitted_directly',
                diagnostic_tolerance=config.get('family_spacing_tolerance',.1))
            for prefix,state in (('parent',parent),('child',child)):
                row.update({f'{prefix}_{field}':value for field,value in explicit_PD_fields(state).items()})
            row['spacing_flag']='outside_diagnostic_tolerance' if pd.notna(res) and abs(res)>row['diagnostic_tolerance'] else 'inside_diagnostic_tolerance' if pd.notna(res) else 'insufficient_data'
            for n,v in values.items():row[f'residual_N{n}']=v
            result.append(row)
    df=pd.DataFrame(result);df.to_csv(out_dir/'conditional_family_spacing.csv',index=False,float_format='%.15g')
    summary=dict(conditional_parent_hypotheses=len(df),outside_diagnostic_tolerance=int((df.spacing_flag=='outside_diagnostic_tolerance').sum()) if len(df) else 0,
                 family_identity_certified=False,changes_spectrum_classification=False,
                 note='A stable fit need not obey an assumed conformal-family integer spacing; these tests do not revise published P/D.')
    (out_dir/'summary.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2)+'\n',encoding='utf-8');return summary
