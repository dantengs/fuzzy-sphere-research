import json,os,sys,subprocess,uuid,hashlib
from pathlib import Path
d=Path(__file__).resolve().parent
old=Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')/'release'
new=d/'release'
blas=Path('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so')
os.environ.update(OPENBLAS_CORETYPE='Zen',NPY_DISABLE_CPU_FEATURES='AVX512F')
sys.path.insert(0,str(new/'src'))
from frontend import archive,config
pins=json.loads((d/'pins.json').read_text())
assert archive.digest(new/'freeze.sha256')==pins['snapshot']=='c96241169d75d0d2148007475e857d80c11fc8ee094a5a192ed206ea63295f1b'
assert archive.digest(old/'build/dqcp_cpu')==pins['old_binary']
assert archive.digest(new/'build/dqcp_cpu')==pins['binary']
assert archive.digest(blas)==pins['blas']
jid=os.environ['SLURM_JOB_ID']
result=[]
def compare(one,two,case):
 ra,a=archive.generation(one)
 rb,b=archive.generation(two)
 assert set(a)==set(b)
 different=[k for k in a if a[k].shape!=b[k].shape or a[k].dtype!=b[k].dtype or a[k].tobytes()!=b[k].tobytes()]
 checks={k:hashlib.sha256(a[k].tobytes()).hexdigest() for k in a}
 item=dict(candidate=str(one),ref=str(two),case=case,job=jid,node=os.uname().nodename,sha=archive.digest(one/'input.bin'),arrays=len(a),diff=different,hashes=checks)
 assert item['sha']==archive.digest(two/'input.bin')
 print(case,len(a),different,flush=True)
 result.append(item)
 archive.write_json(d/('compare-'+jid+'.json'),result)
 assert not different
def run(rel,folder,cfg):
 folder.mkdir(parents=True)
 meta=config.prepare(cfg,folder)
 subprocess.run([rel/'build/dqcp_cpu',folder/'input.bin',folder,blas,uuid.uuid4().hex,meta['input_sha256']],check=True)
def load(name):
 p=new/'src/configs'/name
 assert p.read_bytes()==(old/'src/configs'/name).read_bytes()
 return json.loads(p.read_text())
if sys.argv[1]=='short':
 for n in [8,12]:
  for g,theta,mode in [('0p5','23p04','zeros'),('1p0','18p40_halfdt','gaussian'),('3p0','13p76','gaussian')]:
   name=f'pilot_N{n}_g{g}_theta{theta}_{mode}'
   cfg=dict(load(name+'.json'),warmup=4,block_length=1,checkpoint_every=5)
   root=d/('short-'+jid)/name
   for tag,rel in [('old',old),('new',new)]:
    run(rel,root/tag,cfg)
   compare(root/'new',root/'old',name)
else:
 n=int(sys.argv[1])
 name=f'pilot_N{n}_g1p0_theta13p76_gaussian'
 ref=old.parent/'pilot_first'/name/'chain-0'
 one=d/('long-'+jid)/name/'chain-0'
 run(new,one,load(name+'.json'))
 compare(one,ref,name)
print('PASS',flush=True)
