"""Read-only with respect to all Gemini work directories. Compare frozen, printed extractions.
The precision of A's output is 5 decimals. B prints 6 decimals. No recalibration.
"""
import csv,json,re
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
def from_A():
    panel=-1
    for line in (root/'A/A3.txt').read_text('utf-8-sig').splitlines():
        if line.startswith('['):panel+=1
        m=re.match(r'\s*N=\s*(\d+): (.+)',line)
        if m:
            vals=m[2].split()
            assert len(vals)==16
            for i,qs in enumerate(vals):
                q,sig=qs.split('+-')
                yield (panel,int(m[1]),i+1,float(q),float(sig))
def from_B():
    panel=-1
    for line in (root/'B/B2.txt').read_text('utf-8-sig').splitlines():
        if line.startswith('DATA_START'):panel+=1
        m=re.match(r'N=(\d+): Q=(\[.*?\]) S=(\[.*?\])$',line)
        if m:
            arr,err=json.loads(m[2]),json.loads(m[3])
            assert len(arr)==len(err)==16
            for i,(q,sig) in enumerate(zip(arr,err)):
                yield (panel,int(m[1]),i+1,float(q),float(sig))
index=['row','N','angle_index_1_to_16']
def table(src,name):
    t=pd.DataFrame(src(),columns=index+['Q_'+name,'err_'+name])
    assert len(t)==640 and not t.duplicated(index).any() and t.notna().all().all()
    return t
ab=table(from_A,'A').merge(table(from_B,'B'),on=index,how='outer',validate='1:1')
assert len(ab)==640
ab['abs_Q']=(ab.Q_A-ab.Q_B).abs()
ab['abs_err']=(ab.err_A-ab.err_B).abs()
print(ab.groupby('row')[['abs_Q','abs_err']].max())
ab.to_csv(root/'audit/AB_extracted.csv',index=False)
keys=index[1:]
both=ab[ab.row==0].merge(ab[ab.row==4],on=keys,suffixes=('_2a','_s1'),validate='1:1')
assert len(both)==128
for z in 'AB':
    for v in ['Q','err']:
        both['diff_'+v+'_'+z]=both[v+'_'+z+'_s1']-both[v+'_'+z+'_2a']
a=pd.read_csv(root/'main/so5_fig2a_Q78_38_table.csv')
b=pd.read_csv(root/'main/patch_so5_auxiliary_ratios.csv')
b=b[(b.observable=='Q_7/8_3/8_S1')&(b.source_file=='figs1.pdf')]
for sf,t,q,s in [('2a',a,'Q_78_38','sigma_Q'),('s1',b,'value','sigma')]:
    t=t[['N_orb','theta_idx',q,s]].copy()
    t.theta_idx+=1
    t.columns=keys+['Q_main_'+sf,'err_main_'+sf]
    both=both.merge(t,on=keys,validate='1:1')
    for z in 'AB':
        print(sf,z,[(v,(both[v+'_'+z+'_'+sf]-both[v+'_main_'+sf]).abs().max()) for v in ['Q','err']])
assert len(both)==128
for v in ['Q','err']:
    both['diff_'+v+'_main']=both[v+'_main_s1']-both[v+'_main_2a']
print(both[both.diff_Q_main.abs()>1e-5][keys+[k for k in both if k.startswith('diff_')]].to_string(index=False))
both.to_csv(root/'audit/same_observable.csv',index=False)

