import csv,json,math,unittest
from pathlib import Path
import numpy as np
import test_review_fixtures
suite=unittest.defaultTestLoader.loadTestsFromModule(test_review_fixtures)
result=unittest.TextTestRunner(verbosity=2).run(suite)
assert result.wasSuccessful()
BASE=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\Nle10_stable_release_20261019')
R=BASE/'results/kk_update_20261019'; OUT=Path(__file__).parent
read=lambda p:list(csv.DictReader(p.open(encoding='utf-8-sig')))
truth=lambda s:str(s).lower()=='true'
num=lambda s:float(s) if s not in ('',None) else math.nan

def save(name, rows):
    if rows:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)

def fit(ns,ys,power=1,shift=0,quad=False):
    x=(np.asarray(ns,dtype=float)-shift)**(-power)
    X=np.column_stack([np.ones(len(x)),x]+([x*x] if quad else []))
    b=np.linalg.lstsq(X,np.asarray(ys),rcond=None)[0]
    return float(b[0])

paper=read(R/'spectrum/paper_identity_audit.csv'); new=read(R/'kk_candidates/new_primary_candidates.csv')
lookup={r['N10_track_id']:r for r in paper if r['N10_track_id']}
collisions=[]
for r in new:
    p=lookup.get(r['track_id'])
    if r['candidate_category']=='outside_paper_primary_candidate' and p:
        collisions.append(dict(N=r['N'],track_id=r['track_id'],claimed_category=r['candidate_category'],paper_id=p['paper_id'],paper_PD=p['paper_PD'],transfer_authorized=p['transfer_authorized'],N10_rounding_agrees=p['N10_rounding_agrees'],N10_Delta=p['N10_Delta'],paper_printed_Delta=p['paper_Delta_printed'],corrected_status='paper_correspondence_unresolved_exclude_confirmed_novelty'))
save('novelty_counterexamples.csv',collisions)
cat=read(R/'spectrum/catalog.csv'); clook={r['track_id']:r for r in cat}
fam=read(R/'family_diagnostics/conditional_family_spacing.csv'); paired=[]
for f in fam:
    p=clook[f['parent_track_id']];c=clook[f['child_track_id']];lev=float(f['hypothesized_level'])
    ns=list(range(6,11));pv=[num(p[f'Delta_N{n}']) for n in ns];cv=[num(c[f'Delta_N{n}']) for n in ns]
    a=fit(ns,[b-a-lev for a,b in zip(pv,cv)]);difference=fit(ns,cv)-fit(ns,pv)-lev
    assert math.isclose(a,num(f['residual_infinity']),rel_tol=1e-10,abs_tol=1e-10)
    assert math.isclose(a,difference,rel_tol=1e-10,abs_tol=1e-10)
    allns=list(range(5,11));res=[num(c[f'Delta_N{n}'])-num(p[f'Delta_N{n}'])-lev for n in allns]
    paired.append(dict(parent=f['parent_hypothesis'],child=f['child_track_id'],linear_paired=a,linear_separate_difference=difference,quadratic_paired=fit(allns,res,quad=True),sqrt_paired=fit(allns,res,power=.5),shifted_Nminus_half_paired=fit(ns,[b-a-lev for a,b in zip(pv,cv)],shift=.5),published_err_main=f['err_main']))
save('independent_paired_fits.csv',paired)
core=read(R/'ope/normalized_named_core.csv'); sensitivity=[]
for r in core:
    if all(r[f'lambda_3j_N{n}'] for n in range(5,11)):
        ns=list(range(6,11));ys=[num(r[f'lambda_3j_N{n}']) for n in ns];a=fit(ns,ys)
        assert math.isclose(a,num(r['lambda_3j_inf']),rel_tol=1e-10,abs_tol=1e-10)
        sensitivity.append(dict(channel=r['channel'],route=r['route'],sign_convention=r['sign_convention'],linear=a,err_main=r['err_main'],quadratic=r['quadratic_intercept'],sqrt=r['sqrt_intercept'],sqrt_shift_over_err=abs(num(r['sqrt_intercept'])-a)/num(r['err_main']) if num(r['err_main']) else math.nan,shifted_Nminus_half=fit(ns,ys,shift=.5),route_diff=r['route_diff'],strict_link=r['spectrum_linked_common_N5_10']))
save('ope_model_sensitivity.csv',sensitivity)
kk=read(R/'kk_candidates/finite_N_primary_support.csv'); conflicts=read(R/'kk_candidates/paper_D_conflicts.csv')
cal=read(R/'spectrum/calibration.csv')
metrics=dict(fixtures_run=result.testsRun,fixture_failures=len(result.failures)+len(result.errors),novelty_collision_rows=len(collisions),novelty_collision_tracks=len(set(r['track_id'] for r in collisions)),novelty_collisions_by_N={n:sum(r['N']==n for r in collisions) for n in map(str,range(5,11))},independently_fitted_family_pairs=len(paired),independently_fitted_core_routes=len(sensitivity),core_routes_sqrt_shift_gt_mainerr=sum(r['sqrt_shift_over_err']>1 for r in sensitivity),finite_N_primary_support_rows=len(kk),support_with_nonzero_sigmaDelta_gt_1e_8=sum(num(r['sigma_Delta'])>1e-8 for r in kk),paper_D_conflict_rows=len(conflicts),g_values={r['N']:r['g'] for r in cal},g_range=max(num(r['g']) for r in cal)-min(num(r['g']) for r in cal),current_Delta_values=[num(r['current_Delta']) for r in cal],max_stress_calibration_deviation=max(abs(num(r['stress_minus_3'])) for r in cal))
(OUT/'independent_metrics.json').write_text(json.dumps(metrics,indent=2,ensure_ascii=False),encoding='utf8')
print(json.dumps(metrics,indent=2,ensure_ascii=False))
