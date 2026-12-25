"""Offline audit and timing table. No solver runs or external spectra required."""
from pathlib import Path
import json,tarfile,hashlib,io,statistics,math
import numpy as np
D=Path(__file__).resolve().parent
assert __debug__
sha=lambda data:hashlib.sha256(data).hexdigest()
load=lambda path:json.loads(path.read_bytes())
read=lambda t,s:t.extractfile(s).read()
rj=lambda t,s:json.loads(read(t,s))
pins={
8:("0ca4d612a9b3ec2188dddab2ad8d99b8847f1d7c207d728c0d80e06c73adb5c7","79c40c8fc067c9e54702c3137d8e83f043551a7a46a59b77e9f69ed36d0b7f97"),
12:("616e1a969ddfef7cd57f67fc6f48e2ce61134914a660e7dfbfb72fa37226cf1e","ac0ef5177d40f951e10a023931d6181052f7d81aab7c96ce0277b301b85c52ca")}
def manifest(raw):
    return {v:k for k,v in (line.split('  ',1) for line in raw.decode().splitlines())}
assert sha((D/'benchmark.tar.gz').read_bytes())=='59d27b965a1156489a6b63426dbfb64c9eb234ca000d4148dce20b003facca76'
with tarfile.open(D/'benchmark.tar.gz') as b:
    old=read(b,'blindC-release/freeze.sha256')
    new=read(b,'scaleCheck12-release/freeze.sha256')
    assert sha(old)=='205eba3b739ad41c05334fb697cc9d3de072ff9795285b69dffebaa5433bd449'
    assert sha(new)=='3ba13c1f31e068acd16b3a83298fdb9d08f2e8710d307c2c52c355c27b9b5acd'
    before,after=manifest(old),manifest(new)
    assert before.keys()==after.keys()
    assert {k for k in before if before[k]!=after[k]}<={'compiler.txt','src/tests/test_segments.py','src/tests/spot.cpp','src/validation/replay.py','build/dqcp_cpu_spot'}
    bench=rj(b,'data/scaleCheck12/benchmark.json')
    log=read(b,'data/scaleCheck12/logs/24106.log')
    assert bench['passed'] and bench['binary']==before['build/dqcp_cpu'] and b'Ran 64 tests' in log and b'OK' in log and b'exit=0' in log
out=dict(sampling_git='2b8f4575211974de5a38c230d756f3cba2b8b933',precision_git='96b6f3d7cfe0c89e5ca69c38bcbdb347417a1f2c',
    sampling_build=sha(old),precision_build=sha(new),solver_sha256=bench['binary'],benchmark_job=24106,native_suite=64,sizes={})
runs=set()
jobs=set()
for n in (8,12):
    d=D/f'n{n}'
    assert sha((d/'evidence.tar.gz').read_bytes())==pins[n][0]
    assert sha((d/'results.json').read_bytes())==pins[n][1]==(d/'results.pin').read_text().strip()==(d/'COMPLETE').read_text().strip()
    F=load(d/'results.json')
    Q=load(d/'plan.json')
    C=load(d/'results-crosscheck.json')
    assert C['decisions_match'] and C['sha256']==pins[n][1] and C['production_checked']
    assert F['policy']==Q and Q['rules']==load(D/f'scale-r{n}.json')
    assert Q['base']==load(D/f'scale-n{n}.json')
    assert sha((d/'tables.bin').read_bytes())==Q['tables']==Q['pilot_tables']
    verified=out['sizes'][n]=dict(N=n,points={},channels=C,results_sha256=pins[n][1],production_sha256=F['plan_sha256'],pilot_sha256=Q['pilot_sha256'])
    precision=d/('precision-ready.tar.gz' if n==8 else 'precision-final.tar.gz')
    assert sha(precision.read_bytes())=={8:'de56faf188197bd1be197e175faa21d52ee999dbaadceb2d80bb5c7f9d089071',
        12:'546edd6801a01bcf1abf689ebbc88fb404d7459f1db9fa32f90a4278830c3d3f'}[n]
    with tarfile.open(d/'evidence.tar.gz') as t,tarfile.open(precision) as z:
        P=rj(t,'pilot/release/plan.json')
        assert P['parent_sha256']==sha(old) and Q['pilot_inputs']==P['inputs'] and Q['pilot_configs']==P['configs']
        assert (d/'pilot.pin').read_text().strip()==Q['pilot_sha256'] and (d/'q.receipt').read_text().split()[-1]==F['plan_sha256']
        for plan,m,raw,h in ((P,read(t,'pilot/release/freeze.sha256'),read(t,'pilot/release/plan.json'),Q['pilot_sha256']),
                             (Q,(d/'freeze.sha256').read_bytes(),(d/'plan.json').read_bytes(),F['plan_sha256'])):
            assert sha(m)==h and manifest(m)['plan.json']==sha(raw) and manifest(m)['tables.bin']==plan['tables']
            for k,v in manifest(m).items():
                if k.startswith('src/frontend/') or k.startswith('src/cluster/'):
                    assert v==before[k]==after[k]
        restart=rj(t,'restart.json')
        assert restart['passed'] and restart['original']['sha256']==restart['final']['sha256']==Q['pilot_sources']['pilot_deep'][0]['checkpoint_sha256']
        assert restart['arrays']['exact']==restart['arrays']['arrays']==49
        verified['restart']=[restart['job'],restart['partial']['sweep'],restart['final']['sweep'],49]
        samples=[]
        for plan in (P,Q):
            for label,ids in plan['inputs'].items():
                cfg=plan['configs'][label]
                src=(F['sources'] if plan is Q else Q['pilot_sources'])[label]
                prefix='audit/'+label+'/'
                v=rj(t,prefix+'verified.json')
                reports=rj(z,'precision/'+label+'.json')
                assert reports['snapshot']==sha(new) and reports['label']==label
                assert v['replayed']==len(src)==len(ids)==len(reports['reports']) and v['accepted_raw_and_compact']
                records=[]
                for i,key in enumerate(ids):
                    part=prefix+f'chain-{i}/'
                    a=rj(t,prefix+f'replay-{i}.json')
                    r=reports['reports'][i]
                    records.append(a)
                    m=rj(t,part+'summary.json')
                    assert sha(read(t,part+'summary.json'))==a['archive']==read(t,part+'COMPLETE').decode()
                    assert sha(read(t,part+'input.bin'))==key==src[i]['input_sha256']
                    assert r['receipt']==a['replay']['receipt']==m['receipt']
                    assert r['receipt']['sha256']==src[i]['checkpoint_sha256'] and r['receipt']['binary_sha256']==bench['binary']
                    assert r['measurement_digests_verified'] and r['final_field_sha256']==m['original']['fields']['sha256']
                    assert r['spot_sha256']==after['build/dqcp_cpu_spot'] and r['decoder_sha256']==after['build/dqcp_cpu_fields']
                    assert r['blas_sha256']==r['receipt']['blas_sha256']==bench['blas']
                    assert r['sweeps']==cfg['warmup']+cfg['measure_every']*3*cfg['block_length'] and r['measurements']==3*cfg['block_length']
                    assert r['receipt']['run_id'] not in runs and a['sampling_job'] not in jobs
                    runs.add(r['receipt']['run_id'])
                    jobs.add(a['sampling_job'])
                    log=rj(t,part+'logs/'+r['receipt']['attempt']+'.json')
                    assert log['exit_code']==0 and log['solver']==a['solver'] and log['status']=='COMPLETE'
                    assert [x['sha256'] for x in r['selected']]==[x['sha256'] for x in a['replay']['selected']]
                    raw=read(t,part+'summary.npz')
                    assert sha(raw)==m['summary_sha256']
                    with np.load(io.BytesIO(raw),allow_pickle=False) as arrays:
                        for k in arrays.files:
                            if k in m['original']:
                                assert sha(arrays[k].tobytes())==m['original'][k]['sha256']
                        assert sha(np.unpackbits(arrays['accepted_bits'],axis=-1,count=cfg['slices']).tobytes())==m['original']['accepted']['sha256']
                        for x in r['selected']:
                            j=x['measurement']
                            p=x['precision']
                            assert x['sha256']==arrays['field_sha256'][j].tobytes().hex()
                            assert p['previously_promoted']==bool(arrays['dd'][j])
                            assert set(p['comparisons'])=={'weight','energy','m2','spin','components','singlet_one','singlet_two'}
                            assert all(0<=row['max_scaled']<1e-9 and 0<=row.get('archive_scaled',0)<1e-9 for row in p['comparisons'].values())
                            for k in ('weight','energy','m2'):
                                assert complex(*p['comparisons'][k]['archived'])==arrays[k][j]
                            samples.append(dict(point=label,cid=i,measurement=j,sweep=x['sweep'],promoted=p['previously_promoted'],checks=p['comparisons']))
                ss=[a['solver'] for a in records]
                times={k:sum(r[k] for r in ss) for k in ('elapsed_s','sampling_s','green_s','measurement_s','checkpoint_s','sweeps','measurements')}
                times['propagation_s']=sum(r['sampling_profile']['propagation_s'] for r in ss)
                times['local_s']=sum(r['sampling_profile']['local_s'] for r in ss)
                verified['points'][label]=dict(stage=plan['stage'],chains=len(ss),slices=cfg['slices'],dt=cfg['dt'],nodes=sorted({a['node'] for a in records}),
                    median_s=statistics.median(s['elapsed_s'] for s in ss),rss_MiB=max(a['rss_kib'] for a in records)/1024,totals=times,
                    dd=sum(a['dd'] for a in records),max_condition=max(a['maxima']['condition'] for a in records),max_qr=max(a['maxima']['qr_residual'] for a in records),
                    replays=[v['job'],reports['job']],sampling_jobs=[a['sampling_job'] for a in records],
                    influence={k:dict(top=e['top'][0],sensitivity=e['sensitivity']['1']) for k,e in v['diagnostics']['influence'].items()},
                    drift=v['diagnostics']['drift'])
        distinct=[x for x in samples if not x['promoted']]
        extremes={}
        for k in samples[0]['checks']:
            extremes[k]=dict(max_scaled=max(x['checks'][k]['max_scaled'] for x in distinct))
            if k in ('weight','energy','m2'):
                extremes[k]['archive_scaled']=max(x['checks'][k]['archive_scaled'] for x in samples)
        target='base_hot' if n==8 else 'deep_cold'
        top=verified['points'][target]['influence']['energy']['top']
        primary=next(x for x in samples if x['point']==target and x['cid']==top['chain_id'] and x['measurement']==top['measurement'])
        verified.update(spot=len(samples),different_precision=len(distinct),extreme=extremes,top_energy_check=primary)
        print(n,len(samples),len(distinct),extremes,primary['checks']['energy'])
        for stage in ('pilot','production'):
            points=[pt for pt in verified['points'].values() if pt['stage']==stage]
            total={k:sum(a['totals'][k] for a in points) for k in points[0]['totals']}
            total.update(chains=sum(a['chains'] for a in points),dd=sum(a['dd'] for a in points),peak_MiB=max(a['rss_MiB'] for a in points))
            verified[stage]=total
            print(stage,total)
assert len(runs)==len(jobs)==126 and sum(x['spot'] for x in out['sizes'].values())==381
(D/'summary.json').write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
