"""Check the preserved inputs, script origin, original numeric outputs, and offline links."""
from pathlib import Path
import hashlib,json,re
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
def read(name):
    return (root/name).read_text(encoding='utf-8-sig')
def norm(s):return s.replace('\r','').strip()
def gemini(ref):
    response=json.loads(read('audit/'+ref+'_response.json'))['result']['response']
    return re.findall(r'\x60\x60\x60(?:python3?|py)\s*\n([\s\S]*?)\n\x60\x60\x60',response,re.I)[0]
for ref,script in [('main1','main/fig2a_vs_figs1_parallel_audit.py'),('main3','main/ablation_2pts_and_free_omega_gls.py'),('A2','A/extract.py'),('A4','A/fit.py'),('B2','B/extract.py'),('B3','B/fit.py')]:
    assert norm(gemini(ref))==norm(read(script)),script
a2=norm(gemini('A2'))
for func in re.split(r'\n(?=def )',norm(gemini('A3'))):
    start=a2.index('def '+re.match(r'def (\w+)',func)[1]+'(')
    end=a2.index('\ndef ',start+3)
    a2=a2[:start]+func.strip()+'\n\n'+a2[end:]
assert norm(a2)==norm(read('A/extract_v2.py'))
for path in ['README.md','PROMPTS.md','REPRODUCE.md','main/RESULT.md']:
    for link in re.findall(r'\]\(([^)]+)\)',read(path)):
        if '://' not in link:assert ((root/path).parent/link).is_file(),link
k=['row','N','angle_index_1_to_16']
tab=pd.read_csv(root/'audit/AB_extracted.csv').merge(pd.read_csv(root/'audit/vector_check.csv'),on=k,validate='1:1')
assert len(tab)==640
assert max(abs(tab.Q_B-tab.Q_raw))<7e-7 and max(abs(tab.err_B-tab.err_raw))<7e-7
assert max(abs(tab.Q_A-tab.Q_raw))<6e-6 and sum(abs(tab.err_A-tab.err_raw)>6e-6)==3
assert set(tab[abs(tab.err_A-tab.err_raw)>6e-6].row)=={1,2,3}
pairs=pd.read_csv(root/'audit/panel_pairs.csv')
assert len(pairs)==128 and set(zip(pairs[~pairs.match].Norb,pairs[~pairs.match]['index']))=={(25,16),(49,16)}
b={}
for line in read('B/B3.txt').splitlines():
    m=re.match(r'(LOCAL_W8|GLOBAL_ODE) panel=([^\s]+) Nmin=(\d+): (.*)',line)
    if m and m[2].endswith('_7/8_3/8'):
        for model,vals in json.loads(m[4]).items():
            b['2a' if m[2].startswith('fig2') else 'S1',int(m[3]),model]=vals
c=pd.read_csv(root/'audit/check_starts.csv')
assert len(c)==36 and c.success.all()
for t in c.itertuples():
    orig=b[t.panel,t.n_min,t.model]
    assert abs(orig['chi2']-t.original_chi2)<.00051 and abs(orig['aic']-t.original_AIC)<.00051
    assert t.improvement>=-1e-7
assert sum(c.improvement>.01)==4
v=pd.read_csv(root/'main/verify_numerics.csv')
assert len(v)==354
exact=v.query('setting=="two_exact"').p_value.to_numpy()
full=v.query('setting=="9_figs1_full" & draws==20000').p_value.to_numpy()
print("Maximum p difference between exact two-point substitution and whole S1:",np.max(np.abs(exact-full)))
np.testing.assert_array_equal(np.round(exact,4),np.round(full,4))
assert 'All tasks complete, order and RNG checked.' in read('B/B3_jobs.log')
assert read('B/B3_jobs.log').strip().splitlines()[-2].startswith('407 ')
print("Verified Gemini source, links, 640 measurements, changed points, B's 36 repeated fits and GLS sensitivity.")

