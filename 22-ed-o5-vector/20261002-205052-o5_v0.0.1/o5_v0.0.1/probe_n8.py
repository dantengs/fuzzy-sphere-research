"""Bounded scale probe; a timeout/support guard is not a valid basis result."""
import time
from direct_basis import build_basis
from reduced_model import atomic_json
from benchmark_memory import rss
start=time.perf_counter()
try:
    b=build_basis(8,0,'singlet',209,basis_cache_mib=8,max_entries=100000,max_seconds=30)
    result=dict(status='complete',dim=b.dim,diagnostics=b.diagnostics)
except (MemoryError,TimeoutError) as error:
    result=dict(status=type(error).__name__,error=str(error))
result.update(Norb=8,L=0,channel='singlet',max_entries=100000,time_budget_seconds=30,
              seconds=time.perf_counter()-start,process_memory=rss())
from pathlib import Path
atomic_json(Path(__file__).parent/'results/n8_support_probe.json',result)
print(result)
