exec(open(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\harden\inspect_saved.py',encoding='utf-8-sig').read().split("print('first vs worst phys'")[0])
w=pd.read_csv(b/'T3_window_shrink_modes.csv')
z=m[(m.Delta<=6.25)&m.window_status.eq('sector_absent')]
print('sector_absent in range',len(z));print(z[['N','pid','block','L','C2','X','P','Delta','mode_status']].to_string(index=False))
print('affected primary rows',r[r.primary_mode_phys_id.isin(z.phys_id)][['N','Delta','cls','window_status','revised_class']].to_string(index=False))
a=w.merge(m[['N','pid','block','L','C2','X','P','Delta','mode_status']],on=['N','pid'],suffixes=('','_m'))
print('one variant absent present another', a.groupby(['N','pid']).sector_present.nunique().value_counts().to_dict())
print('current manifest config comparison',json.loads((base/'MANIFEST.json').read_text(encoding='utf8'))['config_sha256'])
# OPE continuation identity of cross-N ambiguous tracks
amb=set(tr[tr.any_ambiguous].track_id)
v=o[o.publishable & o.ope_identity_status.eq('ok') &(o.X_track.isin(amb)|o.Z_track.isin(amb))]
print('publishable OPE ok with ambiguous track',len(v));v.to_csv(out/'ope_ok_ambiguous_tracks.csv',index=False)
print(v[['N','X_track','Z_track','X_mode_status','Z_mode_status','ope_identity_status']].head().to_string(index=False))
