"""Codex reproducibility check only. Use Gemini's functions, inputs and selections unchanged.
All 10 original settings use 20000 draws, all three (Fig2, N25-only, S1) also 16x800.
The last setting replaces exactly the two pairs of values and errors in Fig2, preserving
the other 126 points bitwise. It checks graphical rounding in the GLS calculation.
"""
import os,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import ablation_2pts_and_free_omega_gls as ag
def check(job):
    label, nd, seed=job
    d,_=ag.build_factorial_datasets(Path.cwd())
    df=d['0_fig2a_base'].copy()
    if label=='two_exact':
        m=(df.theta_idx==15)&df.N_orb.isin([25,49])
        assert m.sum()==2
        df.loc[m]=d['9_figs1_full'].loc[m]
    else:
        df=d[label]
    p=json.loads(Path("phase2_results.json").read_text(encoding='utf8'))['paper2_extracted_inputs']['bootstrap_candidates']['Lambda23_gt4_eq18_primary']
    r=ag.run_free_omega_joint_gls(df,p['Delta_phi'],p['Delta_s'],n_boot=nd,seed=seed)
    return [dict(setting=label,draws=nd,seed=seed,method=mode,window=window,**out['BS_1omega_free']) for mode,v in r.items() for window,out in v['subsets'].items()]
if __name__=='__main__':
    jobs=[(label,20000,20261225) for label in list(ag.build_factorial_datasets(Path.cwd())[0])+['two_exact']]
    jobs.extend((label,800,i) for label in ('0_fig2a_base','3_N25_both','9_figs1_full') for i in range(20261225,20261241))
    with ProcessPoolExecutor(max_workers=8) as pool:
        rows=[row for x in pool.map(check,jobs) for row in x]
    assert len(rows)==len(jobs)*6
    df=pd.DataFrame(rows)
    df.to_csv("verify_numerics.csv",index=False)
    print(df[(df.draws==20000)&(df.window=='5pairs_N_ge_13')][['setting','method','omega_hat','p_value']].to_string(index=False))
    print(df[(df.draws==800)&(df.window=='5pairs_N_ge_13')].groupby(['setting','method'])['p_value'].agg(['min','median','max',lambda a:(a<.05).sum()]))

