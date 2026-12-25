"""Compare independent extracted replay outputs at the frozen numerical tolerance."""
import argparse, hashlib, json, math, unittest
from pathlib import Path
import pandas as pd

HERE=Path(__file__).resolve().parents[1]

def compare_number(a,b):
    if math.isnan(float(a)) and math.isnan(float(b)):return True
    if math.isinf(float(a)) or math.isinf(float(b)):return float(a)==float(b)
    return abs(float(a)-float(b))<=1e-10*max(1,abs(float(a)),abs(float(b)))

def recursive(a,b):
    if isinstance(a,bool) or isinstance(b,bool):return a==b
    if isinstance(a,(int,float)) and isinstance(b,(int,float)):return compare_number(a,b)
    if isinstance(a,dict) and isinstance(b,dict):return a.keys()==b.keys() and all(recursive(a[k],b[k]) for k in a)
    if isinstance(a,list) and isinstance(b,list):return len(a)==len(b) and all(recursive(x,y) for x,y in zip(a,b))
    return a==b

class ReplayComparisonTests(unittest.TestCase):
    def test_numeric_positive(self):self.assertTrue(compare_number(1,1+1e-11))
    def test_numeric_negative(self):self.assertFalse(compare_number(1,1.01))
    def test_shape_negative(self):self.assertFalse(recursive([1,2],[1]))
    def test_nan_and_inf(self):self.assertTrue(compare_number(float('nan'),float('nan')) and compare_number(float('inf'),float('inf')))

def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))

def verify(other):
    records=[]
    for name in ['results/fit_summary.json','results/historical_fit_summary.json','results/provenance_summary.json',
                 'kk/primitive_reconstruction_summary.json','kk/science_metrics.json',
                 'ope/geometry_checks.json','ope/primitive_summary.json','ope/component_sign_summary.json','ope/legacy_620_join_summary.json']:
        a=read(HERE/name);b=read(other/name)
        if not recursive(a,b):raise RuntimeError('Replay JSON mismatch '+name)
        records.append({'file':name,'method':'recursive_numerical_1e-10','status':'PASS'})
    for name,cols in [('results/independent_fits.csv',['value','se','window','err_main','quadratic','sqrt','quadratic_same_main_window','sqrt_same_main_window']),
                      ('results/historical_independent_fits.csv',['intercept','abs_error']),
                      ('ope/primitive_core.csv',['me_1','me_2','coefficient'])]:
        a=pd.read_csv(HERE/name);b=pd.read_csv(other/name)
        if len(a)!=len(b):raise RuntimeError('Replay row count mismatch '+name)
        for col in cols:
            if not all(compare_number(x,y) for x,y in zip(a[col],b[col])):raise RuntimeError('Replay numeric CSV mismatch '+name+':'+col)
        records.append({'file':name,'rows':len(a),'method':'numerical_1e-10','status':'PASS'})
    for name in ['kk/corrected_cross_N_tracks.csv','kk/corrected_counts_per_N_threshold.csv','ope/legacy_620_affected_channels.csv','ope/affected_signed_tensor_components.csv']:
        if (HERE/name).read_bytes()!=(other/name).read_bytes():raise RuntimeError('Replay exact CSV mismatch '+name)
        records.append({'file':name,'method':'byte_exact','status':'PASS'})
    d={'status':'PASS','compared_outputs':records,'replay_root':str(other),
       'source_inputs':'Original project data and Git, read only; extracted audit tools write only their own directory.',
       'scientific_scope':'Reproduction after independent derivations and primitive audits; this replay does not replace the scientific verdicts.'}
    (HERE/'replay_validation.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({'status':'PASS','compared_outputs':len(records)}))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('action',choices=['test','verify']);ap.add_argument('--replay-root',type=Path);a=ap.parse_args()
    r=unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.loadTestsFromTestCase(ReplayComparisonTests))
    if not r.wasSuccessful():raise RuntimeError('Comparison tests failed')
    if a.action=='verify':
        if a.replay_root is None:raise ValueError('Replay directory required')
        verify(a.replay_root)

if __name__=='__main__':main()
