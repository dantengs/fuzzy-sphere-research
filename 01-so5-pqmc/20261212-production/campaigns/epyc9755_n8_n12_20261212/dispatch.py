"""Disjoint (configuration, chain interval) assignments, verified against the frozen releases."""
from pathlib import Path
import sys,json,os,subprocess,shutil,hashlib,re
d=Path(__file__).resolve().parent
r=d/'frozen'
blas=Path('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so')
old=Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')
sys.path.insert(0,str(r/'src'))
os.environ.update(OPENBLAS_CORETYPE='Zen',NPY_DISABLE_CPU_FEATURES='AVX512F',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from frontend import campaign,archive
snap='25d9536083beac1a9608c2245d502579e904b2c0ad3b8d6cb488c36adb99b3ff'
def read(p):return json.loads(p.read_bytes())
pins=read(d/'final_pins.json')
assert archive.digest(r/'freeze.sha256')==snap==pins['snapshot']
assert archive.digest(d/'streams.json')==pins['streams']
assert archive.digest(blas)==pins['blas']
def tests():
 assert len(read(d/'compare-26256.json'))==6
 for job in ['26256','26254']:
  assert all(x['arrays']==55 and not x['diff'] for x in read(d/f'compare-{job}.json'))
 for i in range(5):
  b=d/f'check{i}'
  a=b/'audit'/f'{26259+i}.log'
  txt=a.read_text()
  assert txt.splitlines()[1]=='benchmark '+snap and txt.splitlines()[-1].startswith('exit=0 ') and f'example-node-384-{i}' in txt
  results=read(b/'benchmark.json')
  assert results['binary']==pins['binary'] and results['blas']==pins['blas']
  assert not read(b/'spot/spot.json')['failures']
  log=(b/'logs'/f'{26259+i}.log').read_text()
  assert 'Ran 113 tests' in log and '\nOK' in log
def gaps():
 s=Path('/nfs/work/researcher/dqcp_read_audit_20261212.Yziymukb/resume_audit/snapshot.json')
 assert archive.digest(s)=='16eb1abe84e88d4256b7f42cf685bd0efd3007f5f1ca06823be457f89f879016'
 current={}
 missing=[]
 for name,x in read(s)['groups'].items():
  if not name.startswith(('pilot_N8_','pilot_N12_')):continue
  cfg=r/'src/configs'/(name+'.json')
  assert archive.digest(cfg)==x['config_sha256'] and read(cfg)==x['cfg']
  folder=Path(x['folder'])/name
  complete=[]
  for k in range(16):
   a=folder/f'chain-{k}'
   logs=[read(p) for p in (a/'logs').glob('*.json')]
   if any(z['status']=='COMPLETE' and z['exit_code']==0 and z['binary_sha256']==pins['old_binary'] and z['solver']['measurements']==360 and z['solver']['sweeps']==2320 for z in logs):complete.append(k)
  assert len(complete) in (0,16)
  current[name]=dict(old=str(folder),complete=complete)
  if not complete:
   assert x['cfg']['n']==12 and (x['cfg']['g']>=1.1 or (x['cfg']['g']==.9 and x['cfg']['dt']==.02))
   missing.append(name)
 assert len(current)==128 and len(missing)==34
 return current,sorted(missing,key=lambda n:-read(r/'src/configs'/(n+'.json'))['slices'])
def plan(tag):
 reg=read(d/'streams.json')
 slots=[[] for _ in range(5)]
 if tag=='pilot':
  current,missing=gaps()
  archive.write_json(d/'pilot_inventory.json',current)
  for i,n in enumerate(missing):slots[i%5].append((n,0,16))
 elif tag in ('first','control'):
  for j,kind in enumerate(['main'] if tag=='first' else ['deeper','hotter','halfdt']):
   for i,n in enumerate(sorted(k for k,v in reg.items() if v['kind']==kind)):
    slots[(i+2*j+(2 if tag=='first' else 0))%5].append((n,0,16))
 else:
  index=int(tag[4:])
  assert tag=='wave%d'%index and 1<=index<=4
  lo=16+128*(index-1)
  for i,n in enumerate(sorted(k for k,v in reg.items() if v['kind']=='main')):
   slots[(i+2*index)%5].append((n,lo,min(lo+128,512)))
 return [dict(points=[dict(config=n+'.json',chains=list(range(lo,hi))) for n,lo,hi in names]) for names in slots]
def go(tag,do):
 tests()
 assert shutil.disk_usage(d).free>400*1024**3
 plans=plan(tag)
 for i,p in enumerate(plans):
  campaign.campaign(r,blas,d/tag/f'node{i}',p,expected_snapshot=snap)
 print(tag,'preflight OK',sum(len(a['chains']) for p in plans for a in p['points']),flush=True)
 if not do:return
 dest=d/tag
 dest.mkdir()
 archive.write_json(dest/'plans.json',plans)
 receipts=[]
 for i,p in enumerate(plans):
  node=f'example-node-384-{i}'
  out=dest/f'node{i}'
  campaign.campaign(r,blas,out,p,node=node,mode='submit',expected_snapshot=snap)
  for row in p['points']:
   group=out/Path(row['config']).stem
   receipt,=(group/'audit').glob('*.json')
   a=read(receipt)
   assert a['exit_code']==0 and a['chain_ids']==row['chains'] and a['release_sha256']==snap
   receipts.append(dict(group=str(group),node=node,job=a['job'].split(';')[0],start=min(row['chains']),end=max(row['chains']),receipt=archive.digest(receipt),campaign=archive.digest(out/'campaign.json')))
  archive.write_json(dest/'jobs.json',receipts)
 print(tag,len(receipts),flush=True)
if __name__=='__main__':
 for name in sys.argv[2:]:go(name,sys.argv[1]=='submit')
