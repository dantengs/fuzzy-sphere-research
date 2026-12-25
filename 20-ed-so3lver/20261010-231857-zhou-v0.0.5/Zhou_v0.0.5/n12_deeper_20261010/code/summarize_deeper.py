"""Plain-text inventory of an independently verified deeper window; never primary naming.
Usage: summarize_deeper.py EXTENDED_OUTPUT OUTPUT.txt
"""
import csv,hashlib,json,sys,tomllib
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main(args):
 root,out=map(Path,args);proof=json.loads((root/'independent_verification.json').read_text(encoding='utf-8'))
 assert proof['status']=='passed_independent_extended_matrix_replay'
 for name,digest in proof['artifact_sha256'].items():assert sha(root/name)==digest,name
 summary=tomllib.loads((root/'summary.toml').read_text(encoding='utf-8'))
 assert sha(root/'summary.toml')==proof['summary_sha256']
 with (root/'phi_phi_scalar_tower.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
 raw=[r for r in rows if r['context']=='raw_full_saved'];sing=[r for r in raw if int(r['C2'])==0]
 vacuum=min(float(r['energy']) for r in sing)
 lines=[f"N={summary['N']} g={summary['g']}",f"Source run SHA: {summary['source_run_sha']}",f"Raw singlet scalars: {len(sing)} including vacuum; nonvacuum={len(sing)-1}",f"Raw tensor14 scalars: {sum(int(r['C2'])==5 for r in raw)}",'Raw ratios include descendants, zeros and unresolved states. No S-prime names are assigned.']
 for context in sorted({r['context'] for r in rows if r['context']!='raw_full_saved'}):
  candidate=[r for r in rows if r['context']==context and int(r['C2'])==0 and float(r['energy'])>vacuum+1e-6]
  for cutoff in (1e-8,1e-6,1e-4):
   selected=[r for r in candidate if float(r['finite_N_magnitude'])>cutoff and float(r['energy_mixing_residual'])<=.05]
   lines.append(f'{context}: nonvacuum low-K modes={len(candidate)}; nonzero at {cutoff:g}, sigma_E<=0.05: {len(selected)} (includes leading S; not a primary certificate)')
 for p in sorted((root/'projections').glob('threshold_*/C2_0/guard.toml')):
  lines.append(str(p.relative_to(root))+': '+json.dumps(tomllib.loads(p.read_text(encoding='utf-8')),sort_keys=True))
 lines.append('Goal S-prime/S-double-prime/S-triple-prime means THREE excited primaries beyond S. A finite k40 window or three total nonvacuum modes does not guarantee this goal.')
 assert not out.exists();out.write_text('\n'.join(lines)+'\n',encoding='utf-8');print('\n'.join(lines[:6]))
if __name__=='__main__':main(sys.argv[1:])
