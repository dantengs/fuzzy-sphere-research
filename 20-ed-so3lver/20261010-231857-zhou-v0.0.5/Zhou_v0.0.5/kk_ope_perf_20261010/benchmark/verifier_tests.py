"""Semantic negative tests against actual N6 exports; original files remain read-only."""
import copy,json,sys
from pathlib import Path
import compare_share as v

def main(args):
 root,out=map(Path,args);tests={}
 def rejected(name,change,gate=v.certify):
  r=v.Run(root);change(r)
  try:gate(r)
  except AssertionError as e:tests[name]={'status':'rejected','reason':str(e)}
  else:raise AssertionError('Mutation was accepted: '+name)
 def mutate(r,key):
  r.a[key]=r.a[key].copy();r.a[key].flat[0]+=.01
 rejected('wrong_projection',lambda r:mutate(r,'cold_01_M1'))
 rejected('wrong_full_image_Gram',lambda r:mutate(r,'cold_10_Gram'))
 rejected('wrong_signed_reverse',lambda r:mutate(r,'cold_10_cross1'))
 rejected('wrong_OPE_magnitude',lambda r:r.r['OPE'].__setitem__('f_phi_phi_S',1e8))
 rejected('lowN_OPE_skip',lambda r:r.r.__setitem__('OPE',{'status':'skipped_missing_saved_anchors'}))
 rejected('missing_SG_immutability_gate',lambda r:r.r['passes']['cold']['directions']['01'].__setitem__('SG_readonly_verified',False))
 rejected('wrong_input_digest',lambda r:r.spec['X0'].__setitem__('sha256','0'*64),lambda r:v.paired(v.Run(root),r))
 rejected('wrong_source_provenance',lambda r:r.i.__setitem__('source_run_sha','0'*64),lambda r:v.paired(v.Run(root),r))
 assert not out.exists();out.write_text(json.dumps({'status':'passed_negative_gate_tests','tests':tests},indent=2)+'\n',encoding='utf-8');print(json.dumps({'status':'passed','negative_cases':len(tests)}))
if __name__=='__main__':main(sys.argv[1:])
