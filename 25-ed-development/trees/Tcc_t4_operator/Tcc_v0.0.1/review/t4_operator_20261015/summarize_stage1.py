"""Aggregate only completed audited N4-N7 runs; no fitting or implied CFT limit."""
from pathlib import Path
import csv
import hashlib
import json
import tomllib

ROOT=Path(__file__).resolve().parent
rows=[]
for n in range(4,8):
    folder=ROOT/'local_results'/f'N{n}'
    r=tomllib.loads((folder/'stage1_report.toml').read_text(encoding='utf-8'))
    a=tomllib.loads((folder/'stage1_audit.toml').read_text(encoding='utf-8'))
    assert a['status'].startswith('PASS_algebra_states_reference')
    assert a['report_sha256']==hashlib.sha256((folder/'stage1_report.toml').read_bytes()).hexdigest()
    v=r['results']; g=r['gates']
    rows.append(dict(N=n,g=r['g'],full_sector_dimension=r['solver']['dim'],
        Z4=v['Z4'],vvt=a['vvt_density_calibration'],
        lambda444_finite_N=v['O_lambda444'],lambda444_over_vvt=a['O_lambda444_over_vvt'],
        lambda224_O=v['O_lambda224'],lambda224_QG=v['QG_lambda224'],
        abs_lambda224_route_ratio=a['abs_lambda224_ratio_O_over_QG'],
        lambda442_O=v['O_lambda442'],lambda442_QG=v['QG_lambda442'],
        lambda442_relative_route_difference=a['lambda442_ratio_O_over_QG']-1,
        QG_TTT=v['QG_lambdaTTT'],
        max_same_g_Tcc_error=max(a['same_g_Tcc_absolute_errors'].values()),
        max_state_residual=a['max_state_residual'],max_PH_residual=max(a['PH_residuals']),
        max_forbidden_zero_relative=max(g['O_zero_relative_'+s] for s in ['vacuum','S','phi']),
        pole_gram_relative=g['pole_terms_vs_gram_relative'],pole_M0_relative=g['pole_vs_M0_relative'],
        hermiticity=max(g['O_hermiticity'],g['QG_hermiticity'])))
with (ROOT/'stage1_summary.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
receipt={
    'date':'2026-10-15','runtime':'Julia 1.11.7','FuzzifiED':'2.0.1','KrylovKit':'0.10.4',
    'julia_threads':4,'scope':'local full Fock sector N4-N7; no cluster submission or continuum fit',
    'files_hash_convention':'SHA256 of UTF-8 text bytes with CRLF normalized to LF',
    'verdict':'algebra, state, parity and same-g reference checks pass; cross-insertion physical agreement is not established',
    'files_sha256':{str(p.relative_to(ROOT)).replace('\\','/'):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
        for p in [ROOT/'stage1_fullbasis.jl',ROOT/'stage1_audit.jl',ROOT/'stage1_tcc_reference.jl',
                  ROOT/'north_operator.csv',ROOT/'north_creators.csv',ROOT/'local_env'/'Manifest.toml']},
    'summary':rows}
(ROOT/'stage1_receipt.json').write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print('| N | dimension | lambda444 | lambda444/vvt | 224 O / QG | 442 O / QG |')
print('|---|---:|---:|---:|---:|---:|')
for r in rows:
    print(f"| {r['N']} | {r['full_sector_dimension']} | {r['lambda444_finite_N']:.6f} | {r['lambda444_over_vvt']:.6f} | {r['lambda224_O']:.6f} / {r['lambda224_QG']:.6f} | {r['lambda442_O']:.6f} / {r['lambda442_QG']:.6f} |")
print('worst gates:',{k:max(r[k] for r in rows) for k in ['max_same_g_Tcc_error','max_state_residual',
    'max_PH_residual','max_forbidden_zero_relative','pole_gram_relative','pole_M0_relative','hermiticity']})
