"""Validate and package the audit companion. Does not edit production artifacts."""
from __future__ import annotations
import argparse, csv, hashlib, json, math, sys, unittest, zipfile
from collections import Counter
from pathlib import Path
import pandas as pd

HERE=Path(__file__).resolve().parents[1]
PROJECT=HERE.parents[1]
VERDICTS={'已验证','需限定','错误','未核实'}

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def write(p,d):Path(p).write_text(json.dumps(d,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def validate_claims(rows,exists):
    if len({r['id'] for r in rows})!=len(rows):raise ValueError('Duplicate claim ID')
    for r in rows:
        if r['verdict'] not in VERDICTS or not r['correction'] or not r['evidence']:raise ValueError('Incomplete verdict')
        if not all(exists(e) for e in r['evidence']):raise ValueError('Missing claim evidence '+r['id'])

class DeliveryTests(unittest.TestCase):
    def test_valid(self):validate_claims([dict(id='a',verdict='未核实',correction='scope',evidence=['source'])],lambda _:True)
    def test_missing_evidence(self):
        with self.assertRaises(ValueError):validate_claims([dict(id='a',verdict='已验证',correction='scope',evidence=['source'])],lambda _:False)
    def test_duplicate_id(self):
        x=dict(id='a',verdict='错误',correction='scope',evidence=['source'])
        with self.assertRaises(ValueError):validate_claims([x,x],lambda _:True)
    def test_unknown_verdict(self):
        with self.assertRaises(ValueError):validate_claims([dict(id='a',verdict='PROVED',correction='scope',evidence=['source'])],lambda _:True)

def evidence_path(e):
    p=Path(e);return p if p.is_absolute() else HERE/p

def receipt_checks():
    checked=[]
    ope=read(HERE/'ope/receipt.json')
    for r in ope['source_files']+ope['audit_files']:
        p=Path(r['path'])
        if sha(p)!=r['sha256']:raise RuntimeError('OPE frozen receipt mismatch: '+str(p))
        checked.append(str(p))
    kk=read(HERE/'kk/audit_completion_receipt.json')
    for r in kk['required_compact_files']:
        p=HERE/'kk'/r['name']
        if sha(p)!=r['sha256']:raise RuntimeError('KK frozen receipt mismatch: '+str(p))
        checked.append(str(p))
    if not ope['test_receipt']['fixtures_all_passed'] or kk['tests']['failed']!=0:raise RuntimeError('Subaudit test gate')
    root=read(HERE/'tests/root_tests.json')
    if not root['success'] or root['tool_sha256']!=sha(HERE/'tools/root_audit.py'):raise RuntimeError('Root tests stale')
    return checked

def build():
    tests=read(HERE/'tests/delivery_tests.json')
    if not tests['success'] or tests['tool_sha256']!=sha(__file__):raise RuntimeError('Delivery tests absent/stale')
    rows=read(HERE/'claims.json');validate_claims(rows,lambda e:evidence_path(e).is_file())
    checked=receipt_checks()
    with (HERE/'claims.csv').open('w',encoding='utf-8-sig',newline='') as f:
        keys=['id','domain','record_type','original_claim','verdict','correction','evidence','claim_scope']
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
        for r in rows:writer.writerow({**r,'evidence':' ; '.join(r['evidence'])})
    lines=['# 逐项审计裁决','', '原答复见 evidence/。','部分条目审查用户引述或科学前提。','较强推论不伪称旧答复原话。','', '| ID | 范围 | 待审命题 | 裁决 | 更正 | 证据 |','|---|---|---|---|---|---|']
    for r in rows:
        links='、'.join(f'[{Path(e).name}](<{evidence_path(e).as_posix()}>)' for e in r['evidence'])
        cells=[r['id'],r['domain'],r['original_claim'],r['verdict'],r['correction'],links]
        lines.append('| '+' | '.join(s.replace('|','\\|') for s in cells)+' |')
    (HERE/'CLAIM_BY_CLAIM.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    result=PROJECT/'analysis/Nle10_stable_release_20261019/results/kk_update_20261019'
    core=pd.read_csv(result/'ope/normalized_named_core.csv',low_memory=False)
    core=core.rename(columns={c:'previous_'+c for c in core if c.startswith('physical_')})
    core['audit_value_scope']='finite_window_microscopic_three_point_response_extrapolation'
    core['audit_crossN_identity']='fixed_quantum_numbers_and_rank_hypothesis'
    core['audit_error_scope']='residual_SE_plus_linear_window_only_not_full_physical_uncertainty'
    core['audit_CFT_primary_certified']=False
    core['audit_universal_CFT_OPE_certified']=False
    core['audit_global_signed_invariant_certified']=False
    core['audit_global_oddT_physical_certified']=False
    core['audit_oddT_diagnostic_only']=(core.route=='T')&(core.spin%2==1)
    core.to_csv(HERE/'results/core_ope_with_audit_flags.csv',index=False)
    tracks=pd.read_csv(HERE/'kk/corrected_cross_N_tracks.csv')
    tracks['audit_CFT_primary_certified']=False
    tracks['audit_crossN_identity']='quantum_number_rank_track_not_wavefunction_identity'
    tracks.to_csv(HERE/'results/corrected_candidate_tracks.csv',index=False)
    fit=read(HERE/'results/fit_summary.json');historical=read(HERE/'results/historical_fit_summary.json')
    primitives=read(HERE/'kk/primitive_reconstruction_summary.json')
    if fit['arithmetic_failures'] or primitives['discrepancy_count']:raise RuntimeError('Independent numerical gate failed')
    novelty=read(HERE/'kk/inventory_summary.json');impact=read(HERE/'ope/legacy_620_join_summary.json')
    metrics={'claims':len(rows),'verdicts':dict(Counter(r['verdict'] for r in rows)),
             'receipt_hashes_verified':len(checked),'core_annotation_rows':len(core),'candidate_track_rows':len(tracks),
             'independent_current_fits':fit['fits'],'historical_fits':historical['checked'],
             'primitive_edges':primitives['edge_count'],'primitive_modes':primitives['mode_count'],
             'primitive_discrepancies':primitives['discrepancy_count'],
             'old_preferred_channels_requiring_fullQ_reduction':impact['final_channels_preferred_raw_curve_affected'],
             'scientific_unknowns_are_explicit_verdicts':True,'original_production_artifacts_modified':False}
    write(HERE/'delivery_validation.json',metrics)

def compact_files():
    omit={'raw_exact_audit.csv','primitive_raw_K2_reconstruction.csv','physical_level_threshold_inventory.csv'}
    for p in sorted(HERE.rglob('*')):
        rel=p.relative_to(HERE)
        if not p.is_file() or any(x in ('delivery','_verification','__pycache__','primitive_export') for x in rel.parts):continue
        if rel.parts[0]=='kk' and p.name in omit:continue
        if p.suffix in ('.pyc','.zip'):continue
        yield p

def package():
    if not (HERE/'delivery_validation.json').exists():raise RuntimeError('Run build gate first')
    dest=HERE/'delivery';dest.mkdir(exist_ok=True)
    files=list(compact_files());manifest={p.relative_to(HERE).as_posix():sha(p) for p in files if p.name!='AUDIT_SHA256.json'}
    write(HERE/'AUDIT_SHA256.json',manifest);files=list(compact_files())
    archive=dest/'scientific_audit_v1_20261019.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in files:z.write(p,'scientific_audit_v1_20261019/'+p.relative_to(HERE).as_posix())
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None:raise RuntimeError('Archive CRC failure')
        for name,digest in manifest.items():
            if hashlib.sha256(z.read('scientific_audit_v1_20261019/'+name)).hexdigest()!=digest:raise RuntimeError('Archive manifest mismatch')
    write(dest/'archive_receipt.json',{'archive':str(archive),'sha256':sha(archive),'bytes':archive.stat().st_size,'manifest_files':len(manifest),'CRC':'PASS','role':'Audit companion; original project inputs and Git history required for full replay.'})
    print(json.dumps(read(dest/'archive_receipt.json'),ensure_ascii=False))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('action',choices=['test','build','package']);a=ap.parse_args()
    if a.action=='test':
        r=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(DeliveryTests))
        write(HERE/'tests/delivery_tests.json',{'success':r.wasSuccessful(),'tests_run':r.testsRun,'tool_sha256':sha(__file__)})
        sys.exit(0 if r.wasSuccessful() else 1)
    build() if a.action=='build' else package()

if __name__=='__main__':main()
