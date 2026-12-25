"""Once independent work is frozen, compare published observables across implementations."""
from pathlib import Path
import pandas as pd
import numpy as np
import json
here=Path(__file__).resolve().parent
g=here.parent/'gemini_carbon_fuzzy_mc'
old=here/'reference'
before=pd.read_csv(old/'input.csv').rename(columns={'Norb':'N_orb'})
before['theta_idx']=before.groupby('N_orb').theta_over_pi.rank(method='first').astype(int)-1
f=pd.read_csv(g/'so5_fig2a_Q78_38_table.csv')
cols=['N_orb','theta_idx']
after=before.merge(f,on=cols,validate='one_to_one')
assert len(f)==len(before)==len(after)==128
assert np.max(abs(after.theta_over_pi-after.theta_rad/np.pi))<1e-12
after['Q_difference']=after.Q_78_38-after.Q
after['err_difference']=after.sigma_Q-after.halfwidth
diff=after[cols+['theta_over_pi','Q','Q_78_38','halfwidth','sigma_Q','Q_difference','err_difference']]
diff.to_csv(here/'comparison.csv',index=False)
dat=pd.read_csv(g/'so5_fig2b_published_vs_recomputed.csv')
a=dat[dat.estimator=='fd'].copy()
b=dat[dat.estimator!='fd'].sort_values('theta_idx')
assert (len(a),len(b))==(96,16)
a[['n1','n2']]=a.series.str.extract(r'(\d+),\s*(\d+)').astype(int)
a['idx']=a.theta_idx+1
a=a.merge(pd.read_csv(old/'eq5.csv'),on=['n1','n2','idx'],validate='one_to_one')
b=b.assign(angle=b.theta_idx+1).merge(pd.read_csv(old/'eq6.csv'),on='angle',validate='one_to_one')
assert (len(a),len(b))==(96,16)
res={'nMatched':len(diff),'maxAbsQ':float(abs(diff.Q_difference).max()),'maxAbsHalfWidth':float(abs(diff.err_difference).max()),
     'maxDifferenceAsFractionOfErrorBar':float(abs(diff.Q_difference/diff.halfwidth).max()),
     'nRecomputedPairs':len(a),'negativePairs':int((a.recomp_beta<0).sum()),
     'maxAbsPairDiff':float(abs(a.recomp_beta-a.beta).max()),
     'nRecomputedFits':len(b),'negativeFits':int((b.recomp_beta<0).sum()),
     'maxAbsWeightedFitDiff':float(abs(b.recomp_beta-b.weighted).max()),
     'nLogFitsWithReducedChi2Above2':int((b.fit_chi2_dof>2).sum()),
     'nLogFitsAbove2HighAngles':int(((b.angle>=9)&(b.fit_chi2_dof>2)).sum())}
paper2=json.loads((g/'phase2_results.json').read_text(encoding='utf8'))
oldtab=pd.read_csv(old/'table6.csv')
newtab=pd.read_csv(g/'phase2_singlet_sequence.csv')
assert np.array_equal(oldtab.to_numpy(),newtab[['N_orb','g_star_tab','Delta_s_tab']].to_numpy())
rows=paper2['task2B_prior_free_singlet_extrapolation']['sliding_window_extrapolations']
mapping={'sqrt_linear':'linear_1_over_sqrtN','inverse_linear':'linear_1_over_N',
         'sqrt_quadratic':'quadratic_1_over_sqrtN','inverse_quadratic':'quadratic_1_over_N','free_power':'free_power_N'}
d=pd.read_csv(old/'fits.csv')
d['carbon_D']=[next(w[mapping[r.model]]['Delta_s_inf'] for w in rows if w['N_window']==str(r.Nmin)+'..12') for r in d.itertuples()]
d['delta_D']=d.carbon_D-d.D
d[['Nmin','model','D','carbon_D','delta_D']].to_csv(here/'spectroscopy_comparison.csv',index=False)
res.update(nTable6=len(newtab),nOverlappingFits=len(d),maxAbsDeltaIntercept=float(d.delta_D.abs().max()))
pub=pd.read_csv(g/'repaired_fig2b_audit.csv')
assert pub.pub_beta.notna().all() and len(pub.drop_duplicates(['pub_gbar_av','pub_beta']))==112
res.update(nPanelB=len(pub),maxAbsRepairedVsPDF=float(pub.diff_beta.abs().max()))
print(json.dumps(res,indent=2))
(here/'comparison.json').write_text(json.dumps(res,indent=2),encoding='utf8')
b[['angle','recomp_beta','weighted','fit_chi2_dof']].to_csv(here/'fit_comparison.csv',index=False)
