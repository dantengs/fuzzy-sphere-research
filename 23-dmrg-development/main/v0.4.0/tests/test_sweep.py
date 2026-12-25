"""Smoke and state roundtrip using only publicly released model points."""
import sys
from time import monotonic
import numpy as np
from spin_dmrg.sweep import Sweeps,end_sites,peak
from spin_dmrg.verify import verify

N,cap,extra,count = map(int,sys.argv[1:5])
if N not in range(4,9):
    raise ValueError
g = .8903705662882018 if N==8 else .957361
params = (N,g,4,1200702+N*10000,cap,extra)
t = monotonic()
a = Sweeps(*params)
print("init",monotonic()-t,peak(),flush=True)
for i in range(count):
    report = a.sweep(cap)
    print("sweep",i,report["elapsed"],peak(),flush=True)
    if i==0 and N<=6:
        b = Sweeps(*params,state=(a.rev,dict(a.frames),a.x))
    if i==1 and N<=6:
        check = b.sweep(cap)
        np.testing.assert_allclose(check["aux"],report["aux"],rtol=0,atol=1e-8)
    if N<=6 or i==count-1:
        sites = end_sites(N,a.frames,a.x,not a.rev)
        rows = verify(sites,g,4)
        print("check",rows,flush=True)
        np.testing.assert_allclose([r["energy"]+8*r["L2"] for r in rows],report["aux"],atol=1e-8,rtol=0)
