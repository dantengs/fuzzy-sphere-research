"""Compare baseline/shared full physical KK/OPE exports, including actual calibrated cancellation.
CLI: BASELINE_EXTENDED CANDIDATE_EXTENDED OUTPUT_JSON
Both directories must separately pass their producer-specific independent verifier.
"""
import csv,json,sys,hashlib,tomllib
from pathlib import Path
import numpy as np

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig',newline='')))
def main(args):
 a,b,out=map(Path,args);sa=tomllib.loads((a/'summary.toml').read_text(encoding='utf-8-sig'));sb=tomllib.loads((b/'summary.toml').read_text(encoding='utf-8-sig'))
 for k in ('N','g','source_run_sha','normalization_receipt_sha','calibration_receipt_sha','basis_sha','package_sha'):
  assert sa[k]==sb[k],k
 reports={}
 files=sorted(p.relative_to(a) for p in a.rglob('*.csv'))
 assert files==sorted(p.relative_to(b) for p in b.rglob('*.csv'))
 for rel in files:
  x,y=read(a/rel),read(b/rel);assert len(x)==len(y),(rel,'rows');error=0.
  for xx,yy in zip(x,y):
   assert xx.keys()==yy.keys(),rel
   for k in xx:
    try:u,v=float(xx[k]),float(yy[k])
    except ValueError:
     assert xx[k]==yy[k],(rel,k);continue
    if k=='K2_expectation' and np.isnan(u) and np.isnan(v):continue # Raw energy rows intentionally defer K classification to the primary audit.
    assert np.isfinite(u) and np.isfinite(v),(rel,k)
    error=max(error,abs(u-v)/max(1.,abs(u)))
  assert error<=1e-10,(rel,error)
  reports[str(rel)]={'scaled_max_error':error,'baseline_sha':sha(a/rel),'candidate_sha':sha(b/rel)}
 coeff=tomllib.loads((b/'calibration.toml').read_text(encoding='utf-8-sig'))['coefficients'];cancel={}
 for edge in ('kk_L0_L1','kk_L1_L0'):
  arrays=[]
  for root in (a,b):
   cs=[]
   for p in (1,2):
    rows=read(root/'exports'/edge/f'candidate{p}.csv');cs.append(np.array([complex(float(r['real']),float(r['imag'])) for r in rows]))
   arrays.append(coeff[0]*cs[0]+coeff[1]*cs[1])
  err=float(np.linalg.norm(arrays[0]-arrays[1])/max(1.,np.linalg.norm(arrays[0])));assert err<=1e-10
  cancel[edge]=err
 result={'status':'passed_all_physical_exports','N':sa['N'],'g':sa['g'],'baseline_producer_sha':sa['script_sha'],'candidate_producer_sha':sb['script_sha'],'CSV_comparisons':reports,'actual_calibrated_combination_errors':cancel,'coefficients':coeff}
 assert not out.exists();out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8');print(json.dumps({'status':result['status'],'csv_count':len(files),'calibrated_errors':cancel}))
if __name__=='__main__':main(sys.argv[1:])
