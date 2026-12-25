"""Independent full selected-vector comparison of final local functional runs."""
import hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
def main():
    dirs=[HERE/'coord_tests_final_n6_single',HERE/'coord_tests_final_n6_parallel']
    docs=[json.loads((d/'summary.json').read_text(encoding='utf-8')) for d in dirs]
    a,b=docs
    assert a['status']==b['status']=='passed' and a['N']==b['N']==6
    assert a['basis_sha256']==b['basis_sha256'] and a['source_fingerprint']==b['source_fingerprint']
    assert a['code_sha256']==b['code_sha256']
    rows=[]
    for pa,pb in zip(a['points'],b['points']):
        assert pa['g']==pb['g']
        for name in ('ground','current','stress'):
            x,y=pa['targets'][name],pb['targets'][name]
            assert x['cache_hit'] is False and y['cache_hit'] is False
            vectors=[]
            for s in (x,y):
                f=Path(s['vector_path']);assert hashlib.sha256(f.read_bytes()).hexdigest()==s['vector_sha256']
                v=np.fromfile(f,dtype='<f8');assert len(v)==s['dimension'] and abs(np.linalg.norm(v)-1)<1e-7
                vectors.append(v)
            ov=abs(float(vectors[0]@vectors[1]));de=abs(x['energy']-y['energy'])
            assert ov>1-1e-7 and de<1e-6
            rows.append(dict(g=pa['g'],target=name,energy_difference=de,overlap=ov))
    assert all(w['exit_code']==0 for d in docs for w in d['resources']['workers'])
    assert all(not d['resources']['guard_triggered'] and d['local_functional_test'] for d in docs)
    result=dict(status='local_N6_functional_and_cross_role_physics_pass',code_sha256=a['code_sha256'],comparisons=rows,
                scope='Windows functional RPC/lifecycle test only; concurrent controllers and unpinned local cores, not performance release evidence')
    (HERE/'coord_tests_final_n6_comparison.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
