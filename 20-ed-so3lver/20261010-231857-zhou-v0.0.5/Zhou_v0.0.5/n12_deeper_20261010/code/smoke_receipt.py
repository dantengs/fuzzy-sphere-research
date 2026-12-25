"""Bind the actual fresh N6 k40 end-to-end smoke to old/new source digests.
Usage: OLD_K24 NEW_K40 NEW_RESULTS REJECTED_OLD_POST_LOG OUTPUT.json
"""
import hashlib,json,sys,tomllib
from pathlib import Path
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def toml(p):return tomllib.loads(p.read_text(encoding='utf-8-sig'))
def cksha(p):
 digest=(p/'sha256.txt').read_text().strip()
 # Smoke only, small N6 payloads: independently hash actual bytes.
 assert sha(p/'payload.jls')==digest
 return digest
def main(args):
 old,new,out,negative,dest=map(Path,args)
 oldrun,newrun=cksha(old/'run.ckpt'),cksha(new/'run.ckpt');assert oldrun!=newrun
 assert cksha(old/'segment_spaces.ckpt')==cksha(new/'segment_spaces.ckpt')
 blocks={}
 for p in sorted((new/'blocks').iterdir()):
  a,b=cksha(old/'blocks'/p.name/'eig.ckpt'),cksha(p/'eig.ckpt');assert a!=b
  blocks[p.name]={'old_eig_sha':a,'new_eig_sha':b}
 assert len(blocks)==7
 for name in ('calibration.toml','normalization.toml'):
  d=toml(out/'full_post'/name);assert d['N']==6 and d['g']==.95 and d['source_run_sha']==newrun
 s=toml(out/'extended_ope/summary.toml');assert s['source_run_sha']==newrun and s['N']==6
 e=toml(out/'extended_ope/exports/kk_L0_L1/identity.toml');assert e['source_count']>10 and e['target_count']>10
 assert e['source_sha']==blocks['s0_s0_L0']['new_eig_sha'] and e['target_sha']==blocks['s0_s0_L1']['new_eig_sha']
 proof=json.loads((out/'extended_ope/independent_verification.json').read_text(encoding='utf-8'));assert proof['status']=='passed_independent_extended_matrix_replay'
 mainproof=json.loads((out/'main_independent_audit.json').read_text(encoding='utf-8'));assert mainproof['status']=='numerical_pass_finite_window_not_CFT' and mainproof['all_selected_sources_covered'] and mainproof['selected_source_count']==40
 for name,digest in proof['artifact_sha256'].items():assert sha(out/'extended_ope'/name)==digest
 assert 'Completed normalization/calibration from different source run' in negative.read_text(encoding='utf-8-sig')
 receipt={'status':'passed_fresh_solve_N6_k40_gauge_e2e','old_run_sha':oldrun,'new_run_sha':newrun,'same_original_basis':True,'blocks':blocks,'full_L0_count':e['source_count'],'full_L1_count':e['target_count'],'extended_producer_sha':s['script_sha'],'calibration_sha':sha(out/'full_post/calibration.toml'),'normalization_sha':sha(out/'full_post/normalization.toml'),'main_audit_sha':sha(out/'main_independent_audit.json'),'extended_audit_sha':sha(out/'extended_ope/independent_verification.json'),'actual_stale_calibration_rejected':True,'rejection_log_sha':sha(negative),'scope':'Actual old ordinary solver rerun k40; no sign-flip fixture, no old eigenstate/cache/calibration import. Finite-window primary identities remain unclaimed.'}
 assert not dest.exists();dest.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8');print(json.dumps(receipt))
if __name__=='__main__':main(sys.argv[1:])
