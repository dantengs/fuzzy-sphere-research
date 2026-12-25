from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,sys
root=Path(r'E:/CodeXFiles/fuzzy sphere计算事务/Tcc_manuscript_validation_20261106');version=sys.argv[1] if len(sys.argv)>1 else 'v054';old=root/'blind_base_v051_N5_N12';new=root/f'astra/{version}_N5_N12';out=root/f'astra/{version}_impact';out.mkdir(exist_ok=True)
checks={
'run/raw_levels_all_copies.csv':(['N','block','L','C2','X','P','basis_index'],['cls','guarded','w_primary','w_descendant','parent_pid','parent_level']),
'run/primary_modes_all_copies.csv':(['N','block','L','C2','X','P','dominant_index','pid'],['Delta','K2','kappa','dominant_weight','phys_id']),
'harden/T3_window_shrink_raw.csv':(['N','dDelta','phys_level_key','block','L'],['status','cls_variant']),
'harden/T3_window_shrink_modes.csv':(['N','dDelta','pid'],['sector_state','stable','best_overlap']),
'harden/T7_levels_revised.csv':(['phys_level_key'],['window_status','revised_class','revised_reason','primary_mode_status']),
'harden/T7_primary_modes_status.csv':(['N','pid'],['window_status','mode_status']),
'resolve/S3_raw_copies_resolved.csv':(['N','block','L','C2','X','P','basis_index'],['cls_final','S3_a','S3_b','S3_c','S3_reason']),
'resolve/S3_modes_resolved.csv':(['N','pid'],['mode_identity','S3_a','S3_b','S3_c']),
'resolve/S4_levels_final.csv':(['phys_level_key'],['cls_final_phys','classes_final']),
}
opekeys=['N','sector','insertion','rank','X_phys_id','Z_phys_id','phase_convention']
for f in ('run/ope_rows_integer_exact.csv','run/ope_rows_stageB_exact.csv','run/ope_rows_half_production.csv','harden/T7_ope_rows_identity_status.csv','resolve/S4_ope_rows_identity.csv'):
 d=pd.read_csv(old/f,nrows=0)
 keys=opekeys+(['raw_row_id'] if 'raw_row_id' in d else ['X_label'])
 fields=[c for c in ['me_1','me_2','me','lambda_iso_signed','lambda_iso_magnitude','lambda_blind','lambda_iso_blind','lambda_3j_blind','lambda_iso_component_signed','normalization_Z_used','normalization_Z_abs','normalization_Z','spin_factor','cg_iso','contraction_status','publishable','ope_identity_status','ds_identity_status','publishable_ds'] if c in d]
 checks[f]=(keys,fields)
report={'version':version,'reference':str(old),'new':str(new),'numeric_tolerance':'abs(new-old) <= 1e-10 + 1e-10*abs(old); exact numeric differences also counted','comparisons':{}}
for f,(keys,fields) in checks.items():
 a=pd.read_csv(old/f,low_memory=False);b=pd.read_csv(new/f,low_memory=False)
 assert not a.duplicated(keys).any() and not b.duplicated(keys).any(),f
 c=a.merge(b,on=keys,how='outer',suffixes=('_old','_new'),indicator=True,validate='one_to_one')
 both=c._merge.eq('both');changed=~both;details={};keepcols=keys+['_merge']
 for field in fields:
  x,y=c[field+'_old'],c[field+'_new'];null=x.isna()&y.isna()
  if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y) and not pd.api.types.is_bool_dtype(x):
   eq=np.isclose(x,y,atol=1e-10,rtol=1e-10,equal_nan=True)
   eqabs=np.isclose(abs(x),abs(y),atol=1e-10,rtol=1e-10,equal_nan=True)
   dd=(x-y).abs();details[field]={'changed_above_tolerance':int((~eq&both).sum()),'exact_differences':int(((x!=y)&~null&both).sum()),'max_abs_difference':float(dd[both].max()) if dd[both].notna().any() else 0.,'magnitude_changed_above_tolerance':int((~eqabs&both).sum())}
  else:
   eq=(x.eq(y)|null);details[field]={'changed':int((~eq&both).sum())}
  changed|=(~eq&both)
  keepcols += [field+'_old',field+'_new']
 c.loc[changed,keepcols].to_csv(out/(f.replace('/','__')+'.changes.csv'),index=False)
 report['comparisons'][f]={'old_rows':len(a),'new_rows':len(b),'matched_rows':int(both.sum()),'old_only':int(c._merge.eq('left_only').sum()),'new_only':int(c._merge.eq('right_only').sum()),'changed_rows':int(changed.sum()),'fields':details}
# Track comparison by physical membership, never by renumberable T IDs.
a=pd.read_csv(old/'run/primaries_per_N.csv');b=pd.read_csv(new/'run/primaries_per_N.csv')
def signatures(x):
 g=x.groupby('track_id').phys_id.agg(lambda s:'|'.join(sorted(s)))
 return pd.DataFrame({'phys_id':x.phys_id,'track_members':x.track_id.map(g).fillna('UNTRACKED'),'track_id':x.track_id,'blind_name':x.blind_name})
t=signatures(a).merge(signatures(b),on='phys_id',suffixes=('_old','_new'),validate='one_to_one');tc=t[t.track_members_old!=t.track_members_new];tc.to_csv(out/'track_membership_changes.csv',index=False)
report['tracking']={'old_tracks':int(a.track_id.nunique()),'new_tracks':int(b.track_id.nunique()),'changed_physical_memberships':len(tc),'affected_phys_ids':tc.phys_id.tolist()}
# Full output byte-level inventory and input manifest check.
report['byte_identical_files']=[];report['byte_different_files']=[]
for p in sorted(old.rglob('*')):
 if p.is_file():
  rel=p.relative_to(old);q=new/rel
  same=q.is_file() and hashlib.sha256(p.read_bytes()).digest()==hashlib.sha256(q.read_bytes()).digest()
  report['byte_identical_files' if same else 'byte_different_files'].append(rel.as_posix())
ma=json.loads((old/'run/MANIFEST.json').read_text());mb=json.loads((new/'run/MANIFEST.json').read_text())
def normalized_inputs(m, runroot):
 cfgpath=Path(json.loads((runroot/'harden_config.json').read_text())['baseline']['config'])
 base=cfgpath.parent.parent
 return {str((base/p).resolve()).lower():h for p,h in m['input_files_sha256'].items()}
report['input_manifest_hashes_identical']=normalized_inputs(ma,old)==normalized_inputs(mb,new);report['input_file_count']=len(ma['input_files_sha256'])
(out/'IMPACT.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps({'version':version,'identical_files':len(report['byte_identical_files']),'different_files':len(report['byte_different_files']),'input_manifest_hashes_identical':report['input_manifest_hashes_identical'],'tracking':report['tracking'],'changed_rows':{f:r['changed_rows'] for f,r in report['comparisons'].items()}},indent=2))
