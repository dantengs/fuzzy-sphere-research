"""One job hosts a small group of isolated single-core solvers."""
import os,sys,json,hashlib,time,traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from frontend import config,run,archive,analysis

R = Path(__file__).parent.resolve()
n = int(sys.argv[1])
plan = json.loads((R/f'n{n}.json').read_text())
cfg = config.validate(plan['config'])
exe = R/'bin/dqcp_cpu'
blas = Path('/scratch/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so')
folder = R/f'n{n}'
tables = folder/'static.npz'

def frozen(k):
    c = dict(cfg,chain_id=k)
    with np.load(tables,allow_pickle=False) as t:
        static = dict(t)
    blob = config.encode(c,config.tensors(c,static))[0]
    return c,(static,hashlib.sha256(blob).hexdigest())

def worker(k):
    try:
        path=folder/f'chain-{k:04}'
        c,registration=frozen(k)
        if sys.argv[2] in ('run','both'):
            run.launch(c,path,exe,blas,frozen=registration)
        meta,chain,blocks,series=analysis._load(path)
        if meta['input_sha256']!=registration[1]:
            raise ValueError('input changed')
        if sys.argv[2] in ('probe','both'):
            import probe
            probe.process(path,folder/f'probe-{k:04}',exe,blas)
        return True
    except Exception:
        print('failed',n,k,flush=True)
        traceback.print_exc()
        return False

if __name__=='__main__':
    if sys.argv[2]=='freeze':
        folder.mkdir(exist_ok=True)
        with tables.open('xb') as f:
            np.savez(f,**config.static_tables(cfg))
        print(n,archive.digest(tables),frozen(0)[1])
    else:
        workers=int(sys.argv[3])
        start=int(os.environ['SLURM_ARRAY_TASK_ID'])*workers
        count=plan['train']+plan['test']
        assert 0<=start<count
        print(sys.argv,os.uname().nodename,os.sched_getaffinity(0),start,flush=True)
        with ProcessPoolExecutor(workers) as pool:
            ok=list(pool.map(worker,range(start,min(start+workers,count))))
        if not all(ok):
            raise SystemExit(1)
