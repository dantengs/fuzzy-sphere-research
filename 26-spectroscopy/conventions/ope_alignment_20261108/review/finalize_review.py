from pathlib import Path
import json,hashlib,csv,collections
O=Path(__file__).resolve().parent;W=O.parent/'worker'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
hashes=json.loads((W/'output_hashes.json').read_text(encoding='utf-8'))
for name,h in hashes.items():assert sha(W/name)==h,name
qa=json.loads((W/'QA.json').read_text(encoding='utf-8'))
for path,h in qa['input_sha256'].items():assert sha(Path(path))==h,path
audits={n:json.loads((O/n).read_text(encoding='utf-8'))for n in ['worker_audit.json','archive_audit.json']}
for name,h in audits['worker_audit.json']['outputs_sha256'].items():assert hashes[name]==h
for name,q in audits['archive_audit.json']['layers'].items():assert hashes[name]==q['sha256']
def rows(p):
 with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
missing=rows(W/'unavailable_publication_cells.csv');assert len(missing)==5 and all(not r['value']for r in missing)
actual=collections.Counter()
for file,dataset,field in [('all_routes_alignment.csv','adopted','alignment_status'),('raw_v034_archive_alignment.csv','raw_v034','archive_status'),('raw_N12_review_archive_alignment.csv','raw_N12_review','alignment_status'),('v055_independent_raw_alignment.csv','raw_v055','alignment_status')]:
 for r in rows(W/file):actual[dataset,r['N'],r[field]]+=1
listed={(r['dataset'],r['N'],r['status']):int(r['count'])for r in rows(W/'coverage_by_size.csv')}
assert dict(actual)==listed
manifest={
 'VERDICT':'PASS_WITH_EXPLICIT_SCOPE',
 'publication':'PASS: all 53 nonempty FS cells, 5 missing cells retained; 7 distinct stress values change in 9 table cells; no other displayed numeric changes.',
 'factor':'PASS: actual convolved-block replay, independent internal basis and angular checks; bound to formal 75-row table with 52 allowed rows.',
 'adopted_scope':'PASS: 687 observations; 396 aligned, 291 outside external scalar system; original lambda_iso strings preserved.',
 'archives':'PASS: v034 36844, N12 reviewed 845, v055 37689 raw rows, 699 series; source identities and fields preserved; forbidden/unverified tensor entries receive no beta.',
 'original_series_fit_columns':'Unchanged; no new fit, uncertainty or adoption certification.',
 'phase_scope':'Signed only for existing signed diagonal scalar paths. Other aligned entries are magnitudes; no global mixed relative-phase claim.',
 'component_scope':'Raw component conversion does not confer primary identity, publishability, strict acceptance, or individual bootstrap pairing.',
 'independence_scope':'v055 is a separately retained source release, not additional independent measurement evidence; do not double count shared low-N records or Hermitian/copy routes.',
 'limitations':['Historical production block binary/cache hash binding was not available.','N12 current was rechecked from saved machine-readable ME and normalization, not from a new binary contraction.','No new CFT fit, cluster computation, arbitrary spinning-external tensor conversion or crossing-version investigation was performed.'],
 'resolved_findings':['Higher rep10 spin-one publication row restored to original b3/T0066 at Delta11=4.5085629; b2 rejected.','Explicit parity-forbidden and odd-tensor-unverified archive entries now retain raw diagnostics but no converted beta.','Original source lambda_iso and numerical replay are separately retained.'],
 'worker_output_hashes_verified':hashes,
 'worker_manifest_sha256':sha(W/'output_hashes.json'),
 'independent_QA_sha256':{n:sha(O/n)for n in ['independent_checks.py','independent_checks.json','check_worker.py','worker_audit.json','check_archives.py','archive_audit.json']}
}
(O/'FINAL_REVIEW.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'VERDICT':manifest['VERDICT'],'verified_worker_files':len(hashes),'missing_cells':len(missing),'coverage_rows':len(listed),'final_review':str(O/'FINAL_REVIEW.json')},ensure_ascii=False,indent=2))
