"""Check the source snapshot, experiment binaries and reports. Record artifact hashes."""
from pathlib import Path
import tarfile
from verify import js,dump,root,sha,paths

prior=root.parent/'so5_v2_native_cluster_20261211'
repo=root.parent.parent
mapping={}
for line in (root/'sources.sha256').read_text().splitlines():
    h,k=line.split()
    mapping[k]=h
    if k.endswith('.so'):
        continue
    file=(repo/'cpp_cpu'/k) if k=='blas_lapack.hpp' else (root/k)
    assert sha(file)==h,k
differences=[]
with tarfile.open(prior/'release.tar.gz') as tar:
    for rec in tar:
        if rec.isfile():
            local=repo/rec.name
            if not local.is_file() or tar.extractfile(rec).read()!=local.read_bytes():
                differences.append(rec.name)
for k in differences:
    if k=='dqcp_v2/stabilization.py':
        assert sha(repo/k)==sha(root/'live/stabilization.py')
        continue
    assert k in ('dqcp_v2/benchmark_native_chain.py','dqcp_v2/cluster_native_chain.sbatch')
    assert sha(repo/k)==sha(prior/'release_driver'/Path(k).name)
orig=js(paths(0)['old']/'timing.json')
with tarfile.open(prior/'release.tar.gz') as tar:
    for k,h in orig['source_sha256'].items():
        assert __import__('hashlib').sha256(tar.extractfile('dqcp_v2/'+k).read()).hexdigest()==h
assert sha(root/'live/test_dd_projector_residual.py')==sha(repo/'dqcp_v2/tests/test_dd_projector_residual.py')
for i in range(3):
    live=js(root/'live'/f'replay_{i}.json')
    assert live['green_inputs_exact'] and live['sha256']==sha(root/'live/stabilization.py')
print('Verified cluster sources, frozen science package, concurrent DD revision and launchers.')
for i in range(4):
    p=paths(i)
    for mode in ('current','both','sampler','guard','repeat','mean','rep_mean'):
        for k,h in js(p[mode]/'trial.json')['sources'].items():
            assert mapping[k]==h
    for variant in ('guarded','mean'):
        assert js(root/variant/f'case{i}_guard.json')['library_sha256']==mapping[variant+'/libguard.so']
    assert js(root/f'verification_{i}.json')['passed']
    assert js(root/f'spin_{i}.json')['passed']
    assert js(root/f'checks_{i}.json')['max_scaled']<=1e-9
for folder in (root,root/'guarded',root/'mean'):
    test=js(folder/'checks_4.json')
    assert test['fock_tests']==2 and all(v['passed'] for v in test['tests'].values())
files={p.relative_to(root).as_posix():sha(p) for p in sorted(root.rglob('*'))
       if p.is_file() and p.name not in ('manifest.json','REPORT.md') and p.suffix!='.pyc'}
res=dict(cluster='/nfs/work/researcher/dqcp_profile_20261212.t7Zn3I',
         input='/nfs/work/researcher/dqcp_v2_native_bench_20261211.F99AKB',host=orig['host'],
         input_archive_sha256=sha(prior/'release.tar.gz'),
         driver_sha256=sha(prior/'release_driver'/'benchmark_native_chain.py'),
         differences_from_original_archive=differences,live_dd_sha256=sha(root/'live/stabilization.py'),
         science_sha256=orig['source_sha256'],cpp_layer_sha256=orig['library_sha256'],
         cluster_sha256=mapping,local_sha256=files)
dump(root/'manifest.json',res)
print(len(files),'artifact hashes')
