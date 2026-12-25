"""Audit measured memory and compare new12 with actual legacy cache labels.
Does not diagonalize anything or read the legacy eigenvectors.
"""
from pathlib import Path
import json,tomllib,struct,hashlib,math
ROOT=Path(__file__).resolve().parent
WORKSPACE=ROOT.parents[1]
NEW=WORKSPACE/'o5_v0.0.4/results'
new=json.loads((NEW/'n10_acceptance.json').read_text(encoding='utf-8'))
worker=tomllib.loads((NEW/'n10_spectrum.toml').read_text(encoding='utf-8'))
monitor=json.loads((NEW/'n10_spectrum.supervisor.json').read_text(encoding='utf-8'))
assert new['status']=='passed' and worker['status']=='complete' and monitor['status']=='complete'
assert hashlib.sha256((NEW/'n10_spectrum.toml').read_bytes()).hexdigest()==new['worker_receipt_sha256']
entries=json.loads((ROOT/'remote_old_labels.json').read_text(encoding='utf-8-sig'))
receipt_path=Path('E:/CodeXFiles/O5 vector model fuzzy sphere/migration/o5_legacy_20260914/artifacts/integrated_release_o5_run_7e0a637/fitzpatrick_n10_mergedcache_reviewed_receipt.json')
reviewed=json.loads(receipt_path.read_text(encoding='utf-8'))
comparison=[]
def clusters(energies,tolerance=1e-8):
    output=[]
    for e in energies:
        if output and abs(e-output[-1][0])<tolerance:output[-1][1]+=1
        else:output.append([e,1])
    return output
for source in entries:
    header=tomllib.loads(source['header_toml']);identity=header['identity']
    assert identity['model']=='o5-vector-highest-weight-v1'
    assert (identity['nm'],identity['nf'],identity['ne'],identity['lz2'])==(10,6,10,0)
    assert identity['sector']==dict(parity=0,q1=0,q2=0,ry=1,x=0,z1=0,z2=0)
    parameters={key:struct.unpack('>d',bytes.fromhex(identity[key+'_bits']))[0] for key in ['u1','h1','eig_tol']}
    assert parameters['u1']==.197 and parameters['h1']==-.0985
    assert len(source['levels'])==identity['state_count']
    label_rows=sorted((r for r in source['levels'] if r['ell']==0),key=lambda x:x['energy'])
    assert len(label_rows)>12
    assert max(x['h_residual'] for x in label_rows[:12])<1e-10
    assert max(x['l2_residual'] for x in label_rows[:12])<1e-8
    assert max(x['c2_residual'] for x in label_rows[:12])<1e-8
    assert max(abs(x['l2']) for x in label_rows[:12])<1e-8
    differences=[abs(a-b['energy']) for a,b in zip(new['energies_first12'],label_rows[:12])]
    assert max(differences)<1e-10
    all_runs={key:max(abs(a-b['energy']) for a,b in zip(run['energies'][:12],label_rows[:12]))
              for key,run in new['solver_runs'].items()}
    assert max(all_runs.values())<1e-10
    oldclusters=clusters([x['energy'] for x in label_rows[:12]])
    assert [x[1] for x in oldclusters]==[x[1] for x in clusters(new['energies_first12'])]
    assert label_rows[12]['energy']-label_rows[11]['energy']>1e-7
    marker=source['completion_marker'].split()
    prior=next((r for r in reviewed['files'] if r['name']==Path(source['path']).name),None)
    if prior:
        assert prior['data_sha256']==marker[0] and prior['bytes']==source['file_bytes']
        assert prior['marker_sha256']==source['completion_marker_sha256']
    # Retain the complete extracted labels, not just a nearest-energy match.
    comparison.append(dict(kind='coarse' if identity['state_count']==48 else 'fine',
        path=source['path'],identity=identity,parameters=parameters,
        full_stored_state_count=identity['state_count'],stored_L0_state_count=len(label_rows),
        compared_count=12,max_absolute_energy_error=max(differences),differences=differences,
        all_new_solver_runs_max_error=all_runs,
        ground_energy=label_rows[0]['energy'],new_ground_energy=new['energies_first12'][0],
        matched_old_cache_indices=[x['index_one_based'] for x in label_rows[:12]],
        matched_old_C2=[x['c2'] for x in label_rows[:12]],
        old_L0_levels=label_rows,multiplicities=[x[1] for x in oldclusters],
        next_old_L0_energy=label_rows[12]['energy'],boundary_gap=label_rows[12]['energy']-label_rows[11]['energy'],
        matched_max_h_residual=max(x['h_residual'] for x in label_rows[:12]),
        matched_max_l2_residual=max(x['l2_residual'] for x in label_rows[:12]),
        matched_max_c2_residual=max(x['c2_residual'] for x in label_rows[:12]),
        header_sha256=source['header_sha256'],completion_marker=source['completion_marker'],
        historical_coarse_manifest_match=prior is not None,
        bytes_read_from_cache=source['bytes_read_from_cache'],integrity_scope=source['integrity_scope']))
samples=monitor['samples']
peak=worker['latest_memory']['peak_rss_bytes']
assert peak==max(x['peak_rss_bytes'] for x in samples)
memory=dict(peak_working_set_bytes=peak,peak_working_set_GiB=peak/2**30,
    sampled_peak_private_commit_GiB=max(x['private_bytes'] for x in samples)/2**30,
    peak_commit_GiB=max(x['peak_pagefile_bytes'] for x in samples)/2**30,
    sample_count=len(samples),scope='Julia process and all its threads; no recursive process-tree census',
    Python_and_Julia_peak_values_equal=True)
result=dict(status='passed',date='2026-10-04',memory=memory,
    computed_spectrum_scope='12 lowest states, repeated with two solver configurations; not full619436 spectrum',
    new_dimension=619436,old_00p_dimension=47451204,
    old_dimension_div_new=47451204/619436,
    full_new_eigenvectors_Float64_payload_TiB=619436**2*8/2**40,
    comparisons=comparison,
    coverage='Absolute energies and multiplicities of the common lowest12 L0 window; old C2 labels are historical, no new vector overlap/OPE/KK comparison',
    remote_extraction_sha256=hashlib.sha256((ROOT/'remote_old_labels.json').read_bytes()).hexdigest(),
    new_receipt_sha256=new['worker_receipt_sha256'])
(ROOT/'comparison.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(dict(status=result['status'],memory=memory,comparisons=[{k:r[k] for k in ['kind','stored_L0_state_count','max_absolute_energy_error','ground_energy','boundary_gap']} for r in comparison]),ensure_ascii=False,indent=2))
