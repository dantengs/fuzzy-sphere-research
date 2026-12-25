#!/usr/bin/env python3
"""Independent create-only validator; only this process may write SUCCESS."""
from __future__ import annotations
import argparse, csv, hashlib, json, math
from pathlib import Path
REQUIRED={"finite_n_ope.csv","finite_n_proxy_estimators.csv","singlet_isolation.csv","component_matrix_elements.csv","external_state_ledger.csv","cache_audit.csv","channel_checks.csv","forbidden_controls.csv","resource_telemetry.json","time-v.txt","pilot_admission.json","SHARD_READY","SHA256SUMS","provenance.json"}
OPE={"lambda_VVT","lambda_SSS","lambda_STT","lambda_TTT_trace","lambda_TTT_isometric"}
ROLES={"vacuum","S","stress","T_G","T_F","V"}
CHANNELS={"SSS","STT_G","STT_F","STT_permutation_G","STT_permutation_F","STT_cross_proxy","TTT_GGG","TTT_FGF"}
FORBIDDEN={"lambda_VVV","lambda_VSS","lambda_VST","lambda_VTT","lambda_SST"}
def sha(p):
 h=hashlib.sha256();
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def exact_columns(rows, names, what):
 if not rows or set(rows[0]) != set(names): raise SystemExit(f'{what} schema mismatch')
def finite(row, *names):
 for name in names:
  if not math.isfinite(float(row[name])): raise SystemExit(f'nonfinite {name}')
def validate_provenance(root, input_lock):
 p=json.loads((root/'provenance.json').read_text())
 required={'protocol_id','nm','manifest_sha256','source_commit','source_tree_sha256','operator_contract_sha256','result_root','solver','projection_thresholds'}
 if not required.issubset(p): raise SystemExit('provenance contract incomplete')
 if p['protocol_id']!='dqcp-vst-blind-comparison/v1' or not all(p[k] for k in ('source_commit','source_tree_sha256','operator_contract_sha256','result_root')): raise SystemExit('provenance identity mismatch')
 if set(p['solver']) != {'nstates','eig_tol','ncv','threads'}: raise SystemExit('solver freeze mismatch')
 if p['projection_thresholds'] != [0.2,0.25,0.3]: raise SystemExit('projection threshold contract mismatch')
 if sha(input_lock)!=p['manifest_sha256']: raise SystemExit('input-lock digest mismatch')
 return p
def validate_legs(root):
 rows=list(csv.DictReader((root/'external_state_ledger.csv').open()))
 exact_columns(rows, {'role','state_id','source_cache_sha256','basis_hash','channel_id','mode_index','k2','energy_variance','coefficient_real','coefficient_imag'}, 'external-leg')
 if len(rows)!=6 or {r['role'] for r in rows}!=ROLES or len({r['state_id'] for r in rows})!=6: raise SystemExit('external-leg identity mismatch')
 for row in rows:
  if not row['source_cache_sha256'] or not row['basis_hash'] or not row['channel_id']: raise SystemExit('external-leg provenance absent')
  finite(row,'k2','energy_variance')
  re=row['coefficient_real'].split(';'); im=row['coefficient_imag'].split(';')
  if len(re)!=len(im) or not re: raise SystemExit('signed KK coefficient schema mismatch')
  if abs(sum(float(a)**2+float(b)**2 for a,b in zip(re,im))-1)>1e-10: raise SystemExit('KK coefficient norm mismatch')
 return rows
def validate_components(root):
 rows=list(csv.DictReader((root/'component_matrix_elements.csv').open()))
 exact_columns(rows, {'channel_id','probe_id','operator_sha256','cg_convention','value','normalized_value','status'}, 'component')
 wanted={('TTT_GGG','GGG_trace'),('TTT_FGF','FGF_trace')}
 found={(r['channel_id'],r['probe_id']) for r in rows}
 if len(rows)!=2 or found!=wanted or any(r['status']!='PASS' or not r['operator_sha256'] or len(r['operator_sha256'])!=64 for r in rows): raise SystemExit('TTT probe identity mismatch')
 for r in rows: finite(r,'value','normalized_value')
def main(argv=None):
 p=argparse.ArgumentParser();p.add_argument('--shard-root',type=Path,required=True);p.add_argument('--input-lock',type=Path,required=True);p.add_argument('--validation-root',type=Path,required=True);a=p.parse_args(argv)
 if a.validation_root.exists(): raise SystemExit('create-only validation root exists')
 if not a.input_lock.is_file(): raise SystemExit('missing input lock')
 files={x.name for x in a.shard_root.iterdir() if x.is_file()}
 if files!=REQUIRED: raise SystemExit('producer file set mismatch: '+','.join(sorted(files^REQUIRED)))
 if (a.shard_root/'SHARD_READY').read_text()!='PASS\n': raise SystemExit('SHARD_READY content mismatch')
 receipt_lines=[line.strip().split(',',1) for line in (a.shard_root/'SHA256SUMS').read_text().splitlines() if line.strip()]
 if any(len(row)!=2 or len(row[1])!=64 for row in receipt_lines): raise SystemExit('malformed producer receipt')
 listed=dict(receipt_lines)
 if len(listed)!=len(receipt_lines): raise SystemExit('duplicate producer receipt entry')
 for name,digest in listed.items():
  if not (a.shard_root/name).is_file() or sha(a.shard_root/name)!=digest: raise SystemExit('receipt mismatch '+name)
 if set(listed)!=files-{'SHA256SUMS','SHARD_READY'}: raise SystemExit('receipt does not cover exact producer file set')
 provenance=validate_provenance(a.shard_root,a.input_lock)
 rows=list(csv.DictReader((a.shard_root/'finite_n_ope.csv').open())); exact_columns(rows, {'protocol_id','nm','observable_id','value','ratio_to_lambda_VVT','convention','status'}, 'OPE'); passed={r['observable_id'] for r in rows if r['status']=='PASS'}
 if len(rows)!=5 or passed!=OPE or len({r['observable_id'] for r in rows})!=5: raise SystemExit('OPE set/status/duplicate mismatch')
 by={r['observable_id']:r for r in rows}
 for row in rows:
  value=float(row['value']); ratio=float(row['ratio_to_lambda_VVT'])
  if not math.isfinite(value) or not math.isfinite(ratio): raise SystemExit('nonfinite OPE')
  if row['observable_id']=='lambda_VVT':
   if ratio!=1.0: raise SystemExit('VVT ratio must equal one')
  elif abs(ratio-value/float(by['lambda_VVT']['value']))>1e-10*max(abs(ratio),1): raise SystemExit('OPE ratio mismatch')
 if abs(float(by['lambda_TTT_isometric']['value'])/float(by['lambda_TTT_trace']['value'])-math.sqrt(27/20))>1e-8: raise SystemExit('TTT convention mismatch')
 iso=list(csv.DictReader((a.shard_root/'singlet_isolation.csv').open()))
 exact_columns(iso, {'candidate','stress_amp','singlet_amp','action_norm','beta','normalized_condition','stress_residual','Zs','vacuum_expectation','common_phase_leakage','hamiltonian_stress','rescaling_replay_error'}, 'singlet isolation')
 if len(iso)!=2 or any(float(r['stress_residual'])>1e-8 or float(r['normalized_condition'])>1e5 or float(r['common_phase_leakage'])>1e-8 for r in iso): raise SystemExit('singlet isolation gate')
 checks=list(csv.DictReader((a.shard_root/'channel_checks.csv').open()))
 exact_columns(checks, {'channel_id','status'}, 'channel check')
 if len(checks)!=len(CHANNELS) or {r.get('channel_id') for r in checks}!=CHANNELS: raise SystemExit('channel check set failed')
 for row in checks:
  expected='DEFERRED_CONTINUUM_GATE' if row['channel_id']=='STT_cross_proxy' else 'PASS'
  if row.get('status')!=expected: raise SystemExit('channel check status failed')
 proxies=list(csv.DictReader((a.shard_root/'finite_n_proxy_estimators.csv').open()))
 exact_columns(proxies, {'observable_id','estimator_id','value','status'}, 'proxy estimator')
 wanted={('lambda_STT','OS_diagonal_primary'),('lambda_STT','OT_cross_permutation'),('lambda_SSS','density_squared_normalized'),('lambda_SSS','symplectic_pair_squared_normalized')}
 if len(proxies)!=4 or {(r['observable_id'],r['estimator_id']) for r in proxies}!=wanted: raise SystemExit('proxy estimator set mismatch')
 for row in proxies: finite(row,'value')
 validate_legs(a.shard_root); validate_components(a.shard_root)
 forbidden=list(csv.DictReader((a.shard_root/'forbidden_controls.csv').open()))
 exact_columns(forbidden, {'channel_id','value','normalized_solver_residual','status'}, 'forbidden')
 if len(forbidden)!=len(FORBIDDEN) or {r['channel_id'] for r in forbidden}!=FORBIDDEN or any(r.get('status')!='PASS' for r in forbidden): raise SystemExit('forbidden exact set mismatch')
 if any(abs(float(r['value']))>max(1e-10,10*float(r['normalized_solver_residual'])) for r in forbidden): raise SystemExit('forbidden control exceeds residual')
 telemetry=json.loads((a.shard_root/'resource_telemetry.json').read_text())
 if not {'threads','julia_child_pid','peak_rss_kb','peak_swap_kb','elapsed_seconds','cpu_percent','time_v_sha256','pilot_admission_sha256'}.issubset(telemetry): raise SystemExit('telemetry schema incomplete')
 if sha(a.shard_root/'time-v.txt')!=telemetry['time_v_sha256'] or sha(a.shard_root/'pilot_admission.json')!=telemetry['pilot_admission_sha256']: raise SystemExit('telemetry sidecar digest mismatch')
 admission=json.loads((a.shard_root/'pilot_admission.json').read_text())
 if set(admission)!={'status','pilot_nm','cpu_percent','peak_rss_kb','peak_swap_kb','elapsed_seconds','admit_parallelism'} or admission['status']!='PASS': raise SystemExit('pilot admission schema/status mismatch')
 if not isinstance(admission['pilot_nm'],int) or not isinstance(admission['admit_parallelism'],int) or admission['admit_parallelism']<1: raise SystemExit('pilot admission identity mismatch')
 if any(not math.isfinite(float(admission[k])) or float(admission[k])<0 for k in ('cpu_percent','peak_rss_kb','peak_swap_kb','elapsed_seconds')): raise SystemExit('pilot admission telemetry mismatch')
 audit=list(csv.DictReader((a.shard_root/'cache_audit.csv').open()))
 exact_columns(audit, {'cache_path','cache_sha256','basis_sha256','status'}, 'cache audit')
 if not audit or len({r['cache_path'] for r in audit})!=len(audit) or any(r['status']!='PASS' or len(r['cache_sha256'])!=64 or len(r['basis_sha256'])!=64 for r in audit): raise SystemExit('cache audit mismatch')
 staging=Path(str(a.validation_root)+'.staging')
 if staging.exists(): raise SystemExit('validation staging collision')
 try:
  staging.mkdir(parents=True); receipt={'shard_root':str(a.shard_root),'shard_receipt_sha256':sha(a.shard_root/'SHA256SUMS'),'input_lock_sha256':sha(a.input_lock),'manifest_sha256':provenance['manifest_sha256'],'validated_files':sorted(REQUIRED)}
  (staging/'validation.json').write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n');(staging/'SUCCESS').write_text('PASS\n'); staging.rename(a.validation_root)
 except Exception:
  if staging.exists():
   for child in staging.iterdir(): child.unlink()
   staging.rmdir()
  raise
 print('PASS independent shard validation')
if __name__=='__main__': main()
