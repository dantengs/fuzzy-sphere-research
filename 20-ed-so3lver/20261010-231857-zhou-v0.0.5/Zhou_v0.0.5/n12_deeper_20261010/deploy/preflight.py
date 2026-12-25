"""Read-only release/source/capacity gate; never submits or edits inputs."""
import hashlib,json,shutil,sys,tomllib
from pathlib import Path

root=Path(sys.argv[1]).resolve()
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
package=root/'FuzzifiED.jl/src'
pins={p.relative_to(package).as_posix():sha(p) for p in package.rglob('*.jl')}
tree=hashlib.sha256('\n'.join(n+':'+pins[n] for n in sorted(pins)).encode()).hexdigest()
need(tree=='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1','Unapproved physical package')
expected={
 'reference/code/run_tuned_spectrum.jl':'b451780d497d28b4275abc69e26e41aec601fb9ed05a1879cf0341e94dfbe41a',
 'code/candidate_extended_ope.jl':'47451eaebf2d7aac17566de2712df9743a2aa969c13415fc7b9fa66e2b7ecf50',
 'code/candidate_verify_extended.py':'8902940abbcdcede264a7808afbb6e41b59d91084647f446ca2216a9b00ffad1',
 'deploy/resource_monitor.py':'78dd6f50075954ac6fc41528aeaf744283b21a1562831460c14bffdb6c128e27',
 'reference/receipts/selected_g.json':'f2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390'}
for name,pin in expected.items():need(sha(root/name)==pin,'Frozen source differs: '+name)
p=tomllib.loads((root/'profile.toml').read_text())
need(p['N']==12 and p['g']==1.0092383457693275 and p['source_minimum_count']==10,'Wrong physics/calibration profile')
smoke=json.loads((root/'receipts/smoke_acceptance.json').read_text())
need(smoke['status']=='passed' and smoke['N']==6 and smoke['minimum_nev']==40,'Actual N6 k40 pipeline gate missing')
for name,pin in smoke['runtime_sha256'].items():need(sha(root/name)==pin,'Smoke runtime differs: '+name)
need(smoke['fresh_spectrum_and_calibration'] and smoke['independent_main_pass'] and smoke['independent_extended_pass'],'Incomplete smoke evidence')
review=json.loads((root/'review/release_acceptance.json').read_text())
need(review['status']=='accepted_for_submission' and review['smoke_acceptance_sha256']==sha(root/'receipts/smoke_acceptance.json'),'Independent review missing/stale')
for name,pin in review['runtime_sha256'].items():need(sha(root/name)==pin,'Reviewed deployment differs: '+name)
free=shutil.disk_usage(root).free
need(free>=500*2**30,'Less than500GiB storage headroom; preserve existing data and do not launch')
print(json.dumps(dict(status='passed',N=12,g=p['g'],minimum_nev=40,package_sha256=tree,free_GiB=free/2**30,smoke_sha256=sha(root/'receipts/smoke_acceptance.json'),review_sha256=sha(root/'review/release_acceptance.json'))))
