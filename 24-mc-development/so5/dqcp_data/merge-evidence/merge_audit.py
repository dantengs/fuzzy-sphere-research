"""Verify the two final snapshots without recomputing the chain. Keep only small receipts."""
import json, sys, shutil, subprocess, hashlib
from pathlib import Path
from frontend.archive import digest, generation
from tests.performance import fingerprints
root = Path("/scratch/researcher/dqcp_independent_20261212.ZhqxWa")
assert root.resolve(strict=True)==root==Path.cwd() and not sys.flags.optimize
dest = root/'merge-evidence'
old = root/'feature-evidence'/'data'
assert digest(root/'feature-evidence/feature.sha256')=='49455e50cf76c504f49d5fd2d73edf0efcdf5e1eecc792230a776167ae412516'
subprocess.run(['sha256sum','-c','feature.sha256','--quiet'],cwd=old.parent,check=True)
subprocess.run(['sha256sum','-c','../verified.sha256','--quiet'],cwd=root/'data',check=True)
read=lambda p:json.loads(p.read_bytes())
prior = read(old/'featE'/'benchmark.json')
stages = [('featF','23779','trials-s7lo96h0',120,'aba887b76ec7e99a7a6e9a18700bc6aed7329097'),
          ('featG','23780','trials-f5w3sjtt',142,'4ba2247d2e9ed9465330941109798b188c4f7654')]
def inventory():
    files={}
    folders=[]
    for stage,job,name,count,_ in stages:
        trials=root/'data'/stage/name
        assert trials==trials.resolve(strict=True) and trials.is_dir()
        before=len(files)
        for p in [trials,*trials.rglob('*')]:
            assert p==p.resolve(strict=True) and (trials==p or trials in p.parents)
            if p.is_dir():
                folders.append(p)
            else:
                assert p.is_file() and p.stat().st_nlink==1
                files[str(p.relative_to(root))]=[p.stat().st_size,digest(p)]
        assert len(files)==before+count
    return files,folders

if len(sys.argv)==2:
    assert dest.resolve(strict=True)==dest and digest(dest/'SHA256SUMS')==sys.argv[1]
    def check():
        subprocess.run(['sha256sum','--quiet','-c','SHA256SUMS'],cwd=dest,check=True)
        subprocess.run(['sha256sum','-c','feature.sha256','--quiet'],cwd=old.parent,check=True)
        subprocess.run(['sha256sum','-c','../verified.sha256','--quiet'],cwd=root/'data',check=True)
    check()
    files,folders=inventory()
    assert files==read(dest/'trials.json') and read(dest/'validated.json')['passed']
    for name,(size,checksum) in files.items():
        p=root/name
        assert p==p.resolve(strict=True) and p.stat().st_nlink==1 and digest(p)==checksum
        p.unlink()
    for p in sorted(folders,key=lambda p:-len(p.parts)):
        p.rmdir()
    check()
    print('verified and removed',len(files),'files',sum(v[0] for v in files.values()),'bytes')
    sys.exit()

dest.mkdir()
out={}
for stage,job,name,count,revision in stages:
    work=root/'data'/stage
    release=root/(stage+'-release')
    subprocess.run(['sha256sum','--quiet','-c','freeze.sha256'],cwd=release,check=True)
    b=read(work/'benchmark.json')
    assert b['passed'] and str(b['job'])==job and b['folder']==str(work/name)
    assert b['oracles']==prior['oracles'] and b['binary']==prior['binary']==digest(release/'build/dqcp_cpu')
    assert read(work/'physics.json')['status']=='PASS' and read(work/'validation.json')['passed']
    assert all(read(work/k)['passed'] for k in ('boundary.json','bridge.json'))
    assert all(read(work/f'replay-{point}-{job}/replay.json')['measurement_digests_verified'] for point in ('tiny','n8'))
    log=(work/'logs'/(job+'.log')).read_text()
    assert 'Ran 37 tests' in log and '\nOK\n' in log and 'exit=0 utc=' in log
    record=out[stage]=dict(job=job,revision=revision,archive=digest(root/(stage+'.tar.gz')),
              binary=b['binary'],freeze=digest(release/'freeze.sha256'),arrays={})
    for key,c in b['cases'].items():
        assert c['passed']
        receipt,arrays=generation(work/name/key)
        assert receipt==c['receipt']
        if key in prior['cases']:
            assert receipt['sha256']==prior['cases'][key]['receipt']['sha256'],key
        if key not in ('tiny-full-regular','n8_probe-full-regular','tiny-full-restart','tiny-full-rollback','tiny-full-split'):
            continue
        original=read(old/'feat-pack'/key.split('-')[0]/'chain-0/summary.json')['original']
        expected={k:[v['dtype'],v['shape'],v['sha256']] for k,v in original.items()}
        assert fingerprints(arrays)==expected,key
        record['arrays'][key]=len(expected)
    if stage=='featG':
        assert 'tiny-full-split' in record['arrays'] and b['cases']['tiny-full-split']['solver']['resumed']==5
    for path in [release/'freeze.sha256',release/'compiler.txt',*work.rglob('*')]:
        if path.is_file() and (work/name) not in path.parents:
            target=dest/path.relative_to(root)
            target.parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(path,target)
    print(stage,record)
files,_=inventory()
(dest/'trials.json').write_text(json.dumps(files,indent=2))
(dest/'validated.json').write_text(json.dumps(dict(passed=True,stages=out),indent=2))
shutil.copyfile(__file__,dest/'merge_audit.py')
with (dest/'SHA256SUMS').open('x') as f:
    for p in sorted(dest.rglob('*')):
        if p.is_file() and p.name!='SHA256SUMS':
            print(digest(p),p.relative_to(dest),file=f,sep='  ')
print('receipt',digest(dest/'SHA256SUMS'))
