"""Data schema and conventions used throughout the A replication."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[v]='1'
import csv,sys,hashlib,json,platform
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import scipy
N=np.array([7,13,25,49,69,97,137,193])
theta=np.r_[np.arange(1,16)/32,255/512]*np.pi
panels=['M','S1','S2','S3','S4']
with open('vectors.csv') as inp:
    data=list(csv.DictReader(inp))
assert all((d['panel'],int(d['N']),int(d['j']))==(panels[h//128],N[h%128//16],h%16+1) for h,d in enumerate(data))
def column(key):
    return np.array([float(d[key]) for d in data]).reshape(5,8,16)
Q,sigma=column('Q'),column('sigma')
g=1-Q
u=(np.sin(np.pi/2*column('gamma_prime')[:,0,0])/np.sin(np.pi/2*column('gamma')[:,0,0]))
def gstar(delta):
    return 1-u**(2*delta)
def csvfile(filename,rows):
    rows=list(rows)
    with open(filename,'w',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
def stamp(path):
    import threadpoolctl
    d=dict(time=datetime.now(timezone.utc).isoformat(),python=sys.version,
           platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,
           threads=threadpoolctl.threadpool_info(),sha256={
               str(fn):hashlib.sha256(fn.read_bytes()).hexdigest()
               for ext in ['*.py','*.md','geometry.json','vectors.csv','sources/*'] for fn in Path('.').glob(ext)})
    Path(path).write_text(json.dumps(d,indent=2))

labels=['fig2_a']+['figs1_r'+str(i) for i in range(4)]
t=.5*np.log(N/N[-1])
r=gstar(.613735)
y=3-2.258388
rd=gstar(.79)
def points():
    csvfile('points.csv',(dict(panel=labels[panels.index(d['panel'])],N=d['N'],j=d['j'],Q=d['Q'],sigma=d['sigma']) for d in data))
