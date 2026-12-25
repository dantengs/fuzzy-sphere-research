"""Validate separate archive layers against immutable sources and formal factors."""
from pathlib import Path
import csv,json,math,hashlib,collections,re
R=Path(__file__).resolve().parents[2];O=Path(__file__).resolve().parent;W=O.parent/'worker'
def read(p):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
table=read(R/'ope_conversion_blind_astra_20261108/independent_conversion_15x5.csv')
factors={(tuple(sorted(t['channel'].split('->')[0])),t['channel'].split('->')[1].replace("prime","p").replace("'","p").replace('′','p'),int(t['ell'])):t for t in table}
for ell in range(5):factors[(('t','t'),'35p',ell)]=factors.pop((('t','t'),'35',ell))
assert len(table)==75 and sum(t['allowed']=='True' for t in table)==52
for t in table:
 if t['allowed']=='True':assert abs(float(t['total_STF_to_solver_numeric'])**4-int(t['d_R'])/(int(t['d_a'])*int(t['d_b'])))<1e-14
cache={};stats={};maxerr=0
for fn,field in [('raw_v034_archive_alignment.csv','archive_status'),('v055_independent_raw_alignment.csv','alignment_status'),('raw_N12_review_archive_alignment.csv','alignment_status')]:
 rows=read(W/fn);keys=set();status=collections.Counter();converted=0
 for r in rows:
  p=Path(r['source_file']);line=int(r['source_key'].rsplit(':',1)[1]);key=(str(p),line)
  if p not in cache:cache[p]=read(p)
  s=cache[p][line-2];assert key not in keys;keys.add(key)
  for k in ['N','route','rank','X_track','Z_track','X_blind_name','Z_blind_name','X_phys_id','Z_phys_id','cg_status','phase_convention','publishable','Bose_forbidden','odd_tensor_unverified']:
   if k in r:assert r.get(k,'')==s.get(k,''),(fn,line,k)
  assert r['lambda_iso_magnitude']==s['lambda_iso_magnitude']
  status[r[field]]+=1
  if r['beta_magnitude']:
   converted+=1
   assert s.get('parity_allowed')!='False',(fn,line,'parity')
   assert s.get('odd_tensor_unverified')!='True',(fn,line,'odd tensor')
   assert s.get('Bose_forbidden')!='True',(fn,line,'Bose')
   assert r.get('parity_allowed')==s.get('parity_allowed'),(fn,line,'missing parity provenance')
   rank=int(s['rank']);c=math.sqrt(math.prod(range(1,2*rank+2,2))/math.factorial(rank))
   iso=abs(c*float(s['me'])/float(s['normalization_Z_used'])/float(s['cg_iso']))
   assert abs(iso-float(s['lambda_iso_magnitude']))<1e-9
   g=float(r['group_factor']);new=float(r['beta_magnitude']);maxerr=max(maxerr,abs(new-g*float(s['lambda_iso_magnitude'])))
   assert abs(new-g*float(s['lambda_iso_magnitude']))<1e-12
   pair=tuple(sorted({'phi':'v','s':'s','t':'t'}[n]for n in r['bootstrap_pair'].split()))
   key2=pair,r['exchange_rep'],int(r['exchange_spin'])
   f=factors[key2];assert f['allowed']=='True'
   # Source-leg G may differ from AB->R table through scalar internal recoupling.
   rep=lambda v:int(v.replace('p',''))
   zdim=int(s['Z_rep'].replace('p','')) if s.get('Z_rep') else {0:1,2:5,3:10,5:14,6:35,8:35,9:30,10:81,14:55}[int(float(s['Z_C2']))]
   assert abs(g-float(f['total_STF_to_solver_numeric'])*math.sqrt(zdim/rep(r['exchange_rep'])))<1e-13
 for p in {Path(k[0])for k in keys}:assert {n for q,n in keys if q==str(p)}==set(range(2,len(cache[p])+2))
 stats[fn]={'rows':len(rows),'converted':converted,'status':dict(status),'sha256':sha(W/fn)}

curves=read(W/'v055_independent_series_alignment.csv');series_keys=set();counts=collections.Counter();nvalues=0
for r in curves:
 p=Path(r['source_file']);line=int(r['source_key'].split(':')[-1]);series_keys.add(line)
 if p not in cache:cache[p]=read(p)
 s=cache[p][line-2]
 for k,v in s.items():assert r[k]==v,('series preservation',line,k)
 counts[r['alignment_status']]+=1
 if r.get('beta_N5') or any(r.get(f'beta_N{n}')for n in range(6,13)):
  assert r.get('parity_allowed')!='False' and r.get('odd_tensor_unverified')!='True'
  # Independently parse the physical parity labels; no extra (-1)^rank.
  px=int(re.search(r'\|P([+-]?\d+)\|',r['X_blind_name'])[1]);pz=int(re.search(r'\|P([+-]?\d+)\|',r['Z_blind_name'])[1])
  assert px*pz=={'phi':-1,'S':1,'T':1}[r['route']]
  assert not(r['route']=='T' and int(r['rank'])%2)
  g=float(r['group_factor'])
  for n in range(5,13):
   old=r[f'lambda_iso_N{n}'];new=r.get(f'beta_N{n}','')
   if old:assert abs(float(new)-g*float(old))<1e-12;nvalues+=1
   else:assert not new
assert series_keys==set(range(2,701))
stats['v055_independent_series_alignment.csv']={'series':len(curves),'converted_size_values':nvalues,'status':dict(counts),'sha256':sha(W/'v055_independent_series_alignment.csv')}
report={'verdict':'PASS','formal_table_sha256':sha(R/'ope_conversion_blind_astra_20261108/independent_conversion_15x5.csv'),'layers':stats,'max_multiplication_error':maxerr,'source_versions_separate':True,'original_series_fits_unchanged':True,'new_fit_or_adoption_certified':False}
(O/'archive_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
