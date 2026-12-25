"""Compare frozen and external matrix spot on the same replayed N=8,g=1 field."""
import argparse,hashlib,json,subprocess,sys
from pathlib import Path
import numpy as np
from frontend import archive
from frontend.analysis import _load

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser()
 for k in ('source','release','spot','blas','out'):p.add_argument('--'+k,type=Path,required=True)
 a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
 meta,info,_,_=_load(a.source);cfg=meta['config']
 if cfg['n']!=8 or cfg['g']!=1:raise ValueError('requires N8 g1')
 r,data=archive.generation(a.source)
 if r['sha256']!=info['checkpoint_sha256']:raise ValueError('source changed')
 idx=int(data['condition'].argmax());sweep=cfg['warmup']+(idx+1)*cfg['measure_every']
 subprocess.run([sys.executable,'-B','-m','validation.replay',str(a.source),str(a.release/'build/dqcp_cpu_fields'),str(out/'replay'),'--top-k','1','--retain'],check=True)
 replay=json.loads((out/'replay/replay.json').read_text());item=next(x for x in replay['selected'] if x['measurement']==idx)
 field=np.load(out/'replay'/f'field-{idx}.npy',allow_pickle=False)
 if hashlib.sha256(field.tobytes()).hexdigest()!=item['sha256'] or not replay['measurement_digests_verified']:
  raise ValueError('field digest mismatch')
 arrays=archive.read(a.source/'input.bin');fixed=out/'fixed.bin'
 archive.atomic(fixed,archive.pack(dict(arrays,fields=field,collective_accept=np.array([data['collective_accept'][sweep-1]],dtype='u1'))))
 report=dict(source=info,measurement=idx,field_sha256=item['sha256'],input_sha256=sha(fixed),comparisons={})
 for mode in ('ordinary','promoted'):
  results=[]
  for label,binary in (('frozen',a.release/'build/dqcp_cpu_spot'),('candidate',a.spot)):
   dest=out/(mode+'_'+label)
   cmd=[str(binary),str(fixed),str(dest),str(a.blas)]
   if label=='candidate':cmd+=['--matrices']
   if mode=='promoted':cmd+=['--promote']
   subprocess.run(cmd,check=True)
   receipt,raw=archive.generation(dest)
   if receipt['input_sha256']!=sha(fixed) or receipt['binary_sha256']!=sha(binary) or receipt['blas_sha256']!=sha(a.blas):raise ValueError('spot provenance failed')
   results.append(raw)
  x,y=results; diff={}
  for key in sorted(set(x)&set(y)):
   a1,b1=np.asarray(x[key]),np.asarray(y[key])
   if a1.shape!=b1.shape or a1.dtype!=b1.dtype:raise ValueError('shape/dtype mismatch '+key)
   delta=abs(a1-b1);scaled=delta/np.maximum(1,np.maximum(abs(a1),abs(b1)))
   diff[key]=dict(exact=bool(np.array_equal(a1,b1)),max_scaled=float(scaled.max()) if scaled.size else 0.)
  if any(x['max_scaled']>1e-12 for x in diff.values()):raise ValueError('frozen and candidate differ')
  report['comparisons'][mode]=diff
 archive.write_json(out/'compare.json',report)
 print(json.dumps({m:{'keys':len(v),'bitwise_exact':sum(x['exact'] for x in v.values()),'max_scaled':max(x['max_scaled'] for x in v.values())} for m,v in report['comparisons'].items()}))
if __name__=='__main__':main()
