"""Two isolated processes: large vs small candidate cache, same direct basis.

Reports actual process peak RSS and explicit cache payload separately. Neither
is a comparison to Zhou DQCP (a different model) nor a large-N speed forecast.
"""
import argparse
import ctypes
import gc
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def rss():
    if os.name!='nt':
        import resource
        value=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return dict(peak_rss_bytes=value*(1 if sys.platform=='darwin' else 1024))
    class Counters(ctypes.Structure):
        _fields_=[('cb',ctypes.c_uint32),('PageFaultCount',ctypes.c_uint32)]+[
          (x,ctypes.c_size_t) for x in ('PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage',
           'QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage',
           'PagefileUsage','PeakPagefileUsage')]
    c=Counters(); c.cb=ctypes.sizeof(c)
    handle=ctypes.windll.kernel32.GetCurrentProcess
    handle.restype=ctypes.c_void_p
    query=ctypes.windll.psapi.GetProcessMemoryInfo
    query.argtypes=[ctypes.c_void_p,ctypes.c_void_p,ctypes.c_uint32]
    if not query(handle(),ctypes.byref(c),c.cb): raise OSError('GetProcessMemoryInfo failed')
    return dict(peak_rss_bytes=c.PeakWorkingSetSize,current_rss_bytes=c.WorkingSetSize)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--worker',action='store_true')
    ap.add_argument('--cache-mib',type=float,default=8)
    args=ap.parse_args()
    if args.worker:
        os.environ['OPENBLAS_NUM_THREADS']='1'
        from direct_basis import build_basis,verify_basis
        import numpy as np
        baseline=rss()
        start=time.perf_counter()
        b=build_basis(6,0,'singlet',22,basis_cache_mib=args.cache_mib)
        checks=verify_basis(b)
        lifted=b.lift(np.ones(22)/np.sqrt(22))
        result=dict(Norb=6,L=0,channel='singlet',dimension=b.dim,cache_mib=args.cache_mib,
                    seconds=time.perf_counter()-start,baseline_process_memory=baseline,
                    final_process_memory=rss(),basis=b.diagnostics,checks=checks,
                    basis_cache_peak_bytes=b.states.peak,basis_regenerations=b.states.regenerations,
                    lifted_support=len(lifted))
        print(json.dumps(result))
        return
    result=[]
    for budget in (8,.05):
        output=subprocess.check_output([sys.executable,__file__,'--worker','--cache-mib',str(budget)],text=True)
        result.append(json.loads(output))
    from reduced_model import atomic_json
    atomic_json(Path(__file__).parent/'results/memory_comparison.json',dict(cases=result,
       scope='N6 same direct basis and verification; cache policy comparison only'))
    print(json.dumps(result,indent=2))


if __name__=='__main__': main()
