"""Freeze reproducibility hashes of audit files and read-only evidence."""
import csv
import datetime
import hashlib
import json
import platform
import numpy
import scipy
from oracle import HERE

A=HERE.parents[1]
R=A/'Nle10_stable_release_20261019'
O=A/'xy_ope_final_20261017'
inputs=[R/'code/ope.py',R/'inputs/cg/cg_factors.json',R/'inputs/cg/tensor_odd_crosssector_audit.json',
 O/'review_norm/trusted_reps_numeric_v1.npz',O/'remote_job/xy_blocks_half.jl',
 O/'inputs/code/ZhouGenerator.jl',O/'tables/per_N_rows.csv',O/'tables/per_N_selected.csv',O/'combined_tables/final.csv',
 A/'stress_norm_review/independent_derivation.txt',A/'stress_norm_review/cg_bridge_review.txt',
 A/'xy_missing_submit_20261017/report_20261017_2141/fullQ/N11/xy_blocks_raw.csv',
 A/'xy_missing_submit_20261017/report_20261017_2141/fullQ/N11/run_manifest.toml',
 HERE.parent/'results/N11_producer_stages.json',HERE.parent/'evidence/fresh_remote_snapshot.json']
for n in range(5,11):
    inputs += [R/f'inputs/fullQ/N{n}/xy_blocks_raw.csv',R/f'inputs/fullQ/N{n}/run_manifest.toml',
      R/f'inputs/half/N{n}/xy_blocks_raw.csv',R/f'inputs/half/N{n}/projected_catalog.csv',
      R/f'inputs/physics/N{n}/parity_kk.csv',R/f'inputs/physics/N{n}/ope3.toml']
for n in range(5,12):inputs.append(O/f'inputs/N{n}/xy_blocks_raw.csv')
for name in ['2306.16435.pdf','2303.08844.pdf','2310.08343.pdf']:
    inputs.append(A/'paper_tables_ope_spectrum_audit_20261012/papers'/name)

def rec(path):return {'path':str(path),'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}

report=(HERE/'REPORT.md').read_text(encoding='utf-8')
assertions=[]
for line in report.splitlines():
    if line.startswith('| ') and any(f'| {s} |' in line for s in ['已验证','需限定','错误','未核实']):
        cols=[p.strip() for p in line.strip('|').split('|')]
        if len(cols)==3:assertions.append(dict(zip(['assertion','verdict','evidence_scope'],cols)))
with (HERE/'assertions.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,['assertion','verdict','evidence_scope']);w.writeheader();w.writerows(assertions)
fixture=json.loads((HERE/'fixtures.json').read_text(encoding='utf-8'))
geom=json.loads((HERE/'geometry_checks.json').read_text(encoding='utf-8'))
prim=json.loads((HERE/'primitive_summary.json').read_text(encoding='utf-8'))
assert fixture['all_passed'] and geom['all_passed'] and prim['calibration_all_passed']
exchange=geom['representation_boundary']['exchange_boundary']
assert exchange['symmetric_copies']==2 and exchange['antisymmetric_copies']==0
producer=json.loads((HERE.parent/'results/N11_producer_stages.json').read_text(encoding='utf-8'))
producer_by_stage={r['stage']:r for r in producer['stages']}
assert producer_by_stage['basis']['version']=='0.1.16'
assert producer_by_stage['basis']['commit']=='e772bab9e5aaff5c6f319fb1ef4fc8a3f7dd6742'
for stage in ['spectrum','targets','kk','summary','ope']:
    assert producer_by_stage[stage]['version']=='0.2.7'
    assert producer_by_stage[stage]['commit']=='232da369f399e6ec09574dc5f1a67df1e6352a6a'
result={'audit_version':'scientific_audit_v1_20261019/ope','timestamp_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'scope':'N5..10 science normalization; N11 legacy-tail/provenance only',
 'runtime':{'python':platform.python_version(),'numpy':numpy.__version__,'scipy':scipy.__version__},
 'test_receipt':{'fixtures':len(fixture['fixtures']),'fixtures_all_passed':fixture['all_passed'],
   'independent_lower_CG_checks':len(geom['SO5_lower']['CG_checks']),'geometry_all_passed':geom['all_passed'],
   'primitive_anchor_checks':prim['calibration_checks'],'primitive_anchor_all_passed':prim['calibration_all_passed'],
   'exchange_boundary':exchange,'N11_producer_stage_checks_passed':True},
 'N11_producer_stages':producer,
 'assertion_count':len(assertions),'source_files':[rec(p) for p in inputs],
 'audit_files':[rec(p) for p in sorted(HERE.iterdir()) if p.is_file() and p.name!='receipt.json'],
 'restrictions':'No original artifact overwritten; no jobs, external messages or goal/automation changes.'}
(HERE/'receipt.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'tests':result['test_receipt'],'input_hashes':len(inputs),'audit_file_hashes':len(result['audit_files']),'assertions':len(assertions)}))
