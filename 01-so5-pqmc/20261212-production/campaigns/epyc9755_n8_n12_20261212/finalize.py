import os,sys,json,subprocess,hashlib
from pathlib import Path
d=Path(__file__).resolve().parent
src=d/'stage3'
rel=d/'frozen'
sys.path.insert(0,str(src))
from frontend import archive,config,rng
blas=Path('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so')
pins=json.loads((d/'pins.json').read_text())
assert 'OK' in (d/'compat3-26258.log').read_text().splitlines()
assert (d/'pair-26256.log').read_text().strip().endswith('PASS')
states=set()
def register(cfg,count):
 config.validate(cfg)
 for i in range(count):
  s=rng.initial_state(cfg['root_seed'],cfg['task_id'],i).tobytes()
  assert s not in states
  states.add(s)
t=src/'configs'
for p in t.glob('pilot_*.json'):register(json.loads(p.read_bytes()),16)
assert len(states)==2048
spec={}
for p in sorted(t.glob('pilot_*_theta23p04_*.json')):
 base=json.loads(p.read_bytes())
 for kind,sl,dt,warmup,chains in [('main',576,.04,3200,512),('deeper',768,.04,3200,16),('hotter',576,.04,6400,16),('halfdt',1152,.02,3200,16)]:
  scale=2 if dt==.02 else 1
  delta=(sl-576*scale)//2
  coords=[[a*scale+delta,b*scale+delta] for a,b in base['pairs']]
  name=p.stem.replace('pilot_',kind+'_').replace('_theta23p04','')
  cfg=dict(base,dt=dt,slices=sl,pairs=coords,warmup=warmup,root_seed=202612129755,task_id='dq9755bqfuoUxE_'+name)
  register(cfg,chains)
  assert len(coords)==144 and all(abs((i-288)*.04-(j-sl/2)*dt)<1e-12 for a,b in zip(base['pairs'],coords) for i,j in zip(a,b))
  archive.write_json(t/(name+'.json'),cfg)
  spec[name]=dict(chains=chains,sha=archive.digest(t/(name+'.json')),n=cfg['n'],g=cfg['g'],kind=kind)
assert len(states)==2048+16384+1536
archive.write_json(d/'streams.json',spec)
subprocess.run([sys.executable,'-B','-m','frontend.submit','freeze',rel,blas,'--arch=-march=znver3'],cwd=src,env=dict(os.environ,MAKEFLAGS='-j3'),check=True)
assert archive.digest(rel/'build/dqcp_cpu')==pins['binary']
for p in (d/'release/src').rglob('*'):
 if p.is_file() and p.name!='masked.py':
  assert p.read_bytes()==(rel/'src'/p.relative_to(d/'release/src')).read_bytes()
pins.update(precheck_snapshot=pins['snapshot'],snapshot=archive.digest(rel/'freeze.sha256'),compat=archive.digest(d/'py39-3.diff'),streams=archive.digest(d/'streams.json'))
archive.write_json(d/'final_pins.json',pins)
for i in range(5):
 subprocess.run([sys.executable,'-B','-m','frontend.submit','benchmark',rel,blas,d/f'check{i}','/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/data/fixtures','--node',f'example-node-384-{i}'],cwd=rel/'src',check=True)
