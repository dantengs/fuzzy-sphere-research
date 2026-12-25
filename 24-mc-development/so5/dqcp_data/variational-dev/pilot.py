from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os,json
from frontend.run import launch
D=Path(os.environ['D'])
def run(k):
    n = 8 if k<6 else 12
    cfg=json.load(open('configs/blind_n12.json'))
    L = 268 if n==8 else 344
    steps = range(1,11) if n==8 else range(1,19)
    cfg.update(slices=L, n=n, relatives=list(range(0,n,2)), chain_id=k%6,
               task_id=f'var-check-20261212-n{n}', warmup=80, block_length=2,
               checkpoint_every=40, trace=1, pairs=[[L//2-a,L//2+a] for a in steps])
    launch(cfg,D/f'pilot/n{n}/chain-{k%6}', D/'bin/dqcp_cpu',os.environ['BLAS'])
with ThreadPoolExecutor(4) as pool:
    list(pool.map(run,range(12)))
