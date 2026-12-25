"""Replay in node-local scratch and publish checked, weighted block sums."""
from pathlib import Path
import numpy as np
import hashlib,os,time,shutil
from tempfile import TemporaryDirectory
from frontend import archive,protocol,analysis,operators,remeasure

def process(path,dest,exe,blas):
    meta,chain,blocks,series=analysis._load(path)
    cfg=meta['config']
    if chain['binary_sha256']!=archive.digest(exe) or chain['blas_sha256']!=archive.digest(blas):
        raise ValueError('unexpected binary')
    if dest.exists():
        info,arr=read(dest)
        if chain!=info['chain']:
            raise ValueError('source changed')
        return
    pairs=np.asarray(cfg['pairs'])
    if not np.array_equal(pairs[:,1]-pairs[:,0],np.repeat(np.arange(len(pairs)//4),4)):
        raise ValueError('expected four anchors')
    start=time.monotonic()
    with TemporaryDirectory(prefix='dqcp-scale-',dir='/dev/shm') as tmp:
        folder=Path(tmp)/'matrices'
        pin=remeasure.remeasure(path,folder,fields=Path(str(exe)+'_fields'),
                                spot=Path(str(exe)+'_spot'),blas=blas)
        spec,row=remeasure._read(folder)
        info=protocol.load(folder/'report.json')
        if info['chain']!=chain or row['sha256']!=pin or info['spec']!=spec:
            raise ValueError('changed during read')
        def block(key):
            return np.array([blocks[b][key] for b in analysis.BLOCKS])
        result=dict(accept=series['accept'].mean(),weight=block('weight'),
                    w2=np.dot(series['weight'],series['weight']),energy=block('energy')[:,0],
                    m2=block('m2')[:,0],field_sha256=series['field_sha256'])
        with np.load(folder/'matrices.npz',allow_pickle=False) as z:
            if not np.array_equal(z['weight'],series['weight']) or not np.array_equal(z['field_sha256'],series['field_sha256']):
                raise ValueError('wrong series')
            w=z['weight'].reshape(3,-1)
            for j,(name,M) in enumerate(operators.widths(cfg['n'])):
                if name not in remeasure.CHANNELS:
                    continue
                x=z[name].reshape(3,len(w[0]),-1,4,M,2,2)
                y=np.einsum('bi,bitomxy->btomxy',w,x).mean(axis=(2,3))
                ref=block('spin')[:,:,j].reshape(3,-1,4).mean(axis=2)
                remeasure._compare(info['errors'],'weighted_'+name,y[:,:,0,0],ref)
                remeasure._compare(info['errors'],'sum_'+name,y.sum(axis=0),row[name].reshape(-1,4,M,2,2).mean(axis=(1,2)))
                result[name]=y
                result['native_'+name]=ref
        info.update(matrix_report_sha256=pin,trajectory=row['trajectory'],node=os.uname().nodename,
                    job=os.environ['SLURM_JOB_ID'],elapsed_s=time.monotonic()-start)
        def publish(work):
            payload=work/'blocks.npz'
            np.savez(payload,**result)
            with np.load(payload,allow_pickle=False) as z:
                if not all(np.array_equal(z[key],a) for key,a in result.items()):
                    raise ValueError('round trip')
            info['blocks_sha256']=archive.digest(payload)
            archive.write_json(work/'summary.json',info)
            archive.atomic(work/'COMPLETE',archive.digest(work/'summary.json').encode())
        protocol.publish(dest,publish,path)
        print('PROBED',cfg['n'],cfg['chain_id'],info['elapsed_s'],max(info['errors'].values()),flush=True)

def read(dest):
    if archive.digest(dest/'summary.json')!=(dest/'COMPLETE').read_text():
        raise ValueError('damaged report')
    info=protocol.load(dest/'summary.json')
    if info['blocks_sha256']!=archive.digest(dest/'blocks.npz'):
        raise ValueError('damaged sums')
    with np.load(dest/'blocks.npz',allow_pickle=False) as z:
        arr=dict(z)
    if hashlib.sha256(arr['field_sha256'].tobytes()).hexdigest()!=info['trajectory']:
        raise ValueError('damaged fields')
    return info,arr
