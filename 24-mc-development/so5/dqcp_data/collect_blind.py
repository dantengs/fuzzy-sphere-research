"""Recheck accepted inputs and checkpoint receipts. List reproducible outputs only."""
import sys, json, subprocess, tarfile
from pathlib import Path
from frontend.archive import digest, generation
from tests.performance import fingerprints
root=Path('/scratch/researcher/dqcp_independent_20261212.ZhqxWa')
assert Path.cwd()==root==root.resolve(strict=True) and not sys.flags.optimize
D=root/'data/blindC'
f=D/'results/results.json'
read=lambda p:json.loads(p.read_bytes())
assert digest(f)=='aea7e9879dde39786c132239211d445e13b77a25f69e489675c7deb8e8a259f8' and digest(D/'comparison.json')=='dc8302811fabff0b9f280f8e3b9b2c3810f3e67b929bd1529eff454ebea60f0a'
report=read(f)
def verify():
    for p in [D/'pilot/release',D/'production/release',root/'blindC-release']:
        subprocess.run(['sha256sum','--quiet','-c','freeze.sha256'],cwd=p,check=True)
    subprocess.run(['sha256sum','--quiet','-c','../verified.sha256'],cwd=root/'data',check=True)
    for name,points in [('pilot',report['policy']['pilot_sources']),('production',report['sources'])]:
        for key,sources in points.items():
            for s in sources:
                p=D/name/'runs'/key/f"chain-{s['chain_id']}"
                assert digest(p/'input.bin')==s['input_sha256']
                receipt,arrays=generation(p)
                assert receipt['sha256']==s['checkpoint_sha256'] and receipt['measurements']==120
verify()
out=D/'chains.tar.gz'
plan=D/'regenerable.json'
if len(sys.argv)==3:
    assert digest(plan)==sys.argv[1] and digest(out)==sys.argv[2]
    for item,(length,h) in read(plan).items():
        p=root/item
        assert p==p.resolve(strict=True) and root/'data' in p.parents
        assert p.stat().st_nlink==1 and p.stat().st_size==length and digest(p)==h
        p.unlink()
    for p in sorted([trials:=D/'check/trials-7u3qapqq', *trials.rglob('*')],key=lambda p:-len(p.parts)):
        p.rmdir()
    verify()
    print('cleaned',len(read(plan)),sum(v[0] for v in read(plan).values()),'bytes, verified all 36 retained chains and fixtures')
    sys.exit()

b=read(D/'check/benchmark.json')
assert b["passed"] and len(b['cases'])==8
trials=D/'check/trials-7u3qapqq'
assert str(trials)==b['folder'] and digest(root/'blindC-release/build/dqcp_cpu')==b["binary"]
for key,c in b['cases'].items():
    r,a=generation(trials/key)
    assert c['passed'] and r==c['receipt']
    if key in ('tiny-full-regular','n8_probe-full-regular','tiny-full-restart','tiny-full-rollback','tiny-full-split'):
        expected=read(root/'feature-evidence/data/feat-pack'/key.split('-')[0]/'chain-0/summary.json')['original']
        assert fingerprints(a)=={k:[v['dtype'],v['shape'],v['sha256']] for k,v in expected.items()}
targets=[p for p in trials.rglob('*') if p.is_file()]
assert len(targets)==142
for key,count in [('blindA',36),('blindB',12),('blindC',36)]:
    derived=list((root/'data'/key).glob('*/runs/*/analysis-*.json'))
    assert len(derived)==count
    for p in derived:
        src=read(p)['chains'][0]
        receipt,_=generation(p.parent/f"chain-{src['chain_id']}")
        assert src['checkpoint_sha256']==receipt['sha256']
    targets+=derived
assert all(root/'data' in p.parents and p.resolve(strict=True)==p for p in targets)
with plan.open('x') as h:
    json.dump({str(p.relative_to(root)):[p.stat().st_size,digest(p)] for p in targets},h,indent=2)
with tarfile.open(out,'x:gz') as t:
    for sub in ('pilot','production'):
        for p in sorted((D/sub).rglob('*')):
            if p.is_file() and p not in targets and 'build' not in p.parts and 'frontend' not in p.parts:
                t.add(p,arcname=str(p.relative_to(D)))
    for p in ('blindC-release/freeze.sha256','blindC-release/compiler.txt'):
        t.add(root/p,arcname=p)
print('archive',digest(out),out.stat().st_size,'manifest',digest(plan))
