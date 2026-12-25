"""Read metadata of a single middle orbital bipartition per committed sweep.
No tensors are loaded; no cluster output is created."""
import hashlib, json, gzip, struct, sys, collections
from pathlib import Path
from snapshot import audit
reader=r'''
import ast,hashlib,json,struct,zipfile,zlib,base64
from pathlib import Path
res=[]
for j,name,sha,n,role in inputs:
 path=Path(name)
 assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
 doc=json.loads(path.read_text())
 if role=='pair':
  dims=[]
  with zipfile.ZipFile(path.parent/'state.npz') as z:
   for k in z.namelist():
    if not k.startswith(str(n//2)+'_'): continue
    with z.open(k) as q:
     ver=q.read(8)
     assert ver[:6]==b'\x93NUMPY' and ver[6]==1
     size=struct.unpack('<H',q.read(2))[0]
     meta=ast.literal_eval(q.read(size).decode('latin1'))
     a,b=meta['shape']
     assert meta['descr']=='<f8' and z.getinfo(k).file_size==10+size+8*a*b
     dims.append([k,a,b])
  res.append(dict(job=j,role=role,n=n,frames=dims,sha=sha))
 else:
  key='F.MPS.INFO.KET.RIGHT.'+str(n)
  raw=(path.parent/key).read_bytes()
  assert hashlib.sha256(raw).hexdigest()==doc['files'][key]
  res.append(dict(job=j,role=role,n=n,states=base64.b64encode(zlib.compress(raw)).decode(),sha=sha))
print(json.dumps(res))
'''
import zlib,base64,csv
f=sorted(Path('.').glob('snap_*.json.gz'))[-1]
t=json.loads(gzip.decompress(f.read_bytes()))
inputs=[(v['job'],v['checkpoint']['path'],v['checkpoint']['sha'],v['plan']['N'],v['role']) for v in t['items']]
mfile=f.with_name(f.name.replace('snap','headers'))
if not mfile.exists():
 raw=audit('inputs='+repr(inputs)+'\n'+reader)
 mfile.write_bytes(gzip.compress(raw))
rows=[]
for b in json.loads(gzip.decompress(mfile.read_bytes())):
 j,n=b['job'],b['n']
 q=next(a for a in t['items'] if a['job']==j)
 assert q['checkpoint']['sha']==b['sha']
 if b['role']=='pair':
  expanded=kept=0
  blocks=len(b['frames'])
  for k,r,m in b['frames']:
   cut,part,a,c,l=map(int,k[:-4].split('_'))
   assert cut==n//2 and a>=c>=0
   kept+=m
   expanded+=m*((a-c+1)*(c+1)*(a+2)*(a+c+3)//6)
  assert kept==next(a['used'] for a in q['records'][-1]['records'] if a['k']==n//2)
  maxm=max(a.get('used',0) for a in q['records'][-1]['records'])
 else:
  # block2 0.5.4 SAny: total states, # sectors, 6x16 type labels and 6x32 values, then multiplicities
  raw=zlib.decompress(base64.b64decode(b['states']))
  count,blocks=struct.unpack_from('<QI',raw)
  assert len(raw)==12+40*blocks
  sizes=struct.unpack_from('<%dI'%blocks,raw,12+36*blocks)
  assert count==sum(sizes)
  kept=count;expanded=0
  for i,m in enumerate(sizes):
   tag=struct.unpack_from('<6H6i',raw,12+36*i)
   assert tag[:6]==(1,4,4,4,4,2)
   part,a0,a,c0,c,l=tag[6:]
   assert a==a0 and c==c0 and 0<=max(a,c)<=n and min(a,c)>=0
   expanded+=m*(a+1)*(c+1)
  maxm=q['rows'][-1]['actual']
  assert kept<=maxm
 rows.append(dict(job=j,N=n,role=b['role'],generation=q['ncommit'],sectors=blocks,middle_reduced=kept,middle_expanded=expanded,max_reduced=maxm))
 print(j,n,b['role'],blocks,kept,expanded,maxm)
with open('dimensions.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

