exec(compile((__import__('pathlib').Path(__file__).parent/'review_core.py').read_text(encoding='utf-8').split('rows=[];')[0], 'setup', 'exec'))
m=pd.read_csv(hr/'T7_primary_modes_status.csv'); rep0=pd.read_csv(RUN/'primaries_per_N.csv'); rp=pd.read_csv(hr/'T7_levels_revised.csv'); trk=pd.read_csv(RUN/'primary_tracks.csv'); actual=pd.read_csv(hr/'T5_track_status.csv')
order=['conflict_mode_in_descendant_span','uncertain_near_short_descendant','uncertain_window','kappa_sensitive','no_flag']
agg=m.groupby('phys_id').mode_status.agg(lambda s:min(s,key=order.index))
first=m.drop_duplicates('phys_id').set_index('phys_id').mode_status
diff=agg[agg!=first.reindex(agg.index)]
cols=['phys_id','mode_status','K2','kappa','window_status','near_short_consistent','six_Delta_inside_interval']
rep=rep0[['N','phys_id','track_id','blind_name','Delta']].merge(m.drop_duplicates('phys_id')[cols],on='phys_id',how='left')
levels=rp[rp.primary_mode_phys_id.notna()].groupby('primary_mode_phys_id').revised_class.agg(lambda s:'|'.join(sorted(set(s))))
rep['dominant_level_revised']=rep.phys_id.map(levels)
# Aggregate flags independently as well as mode_status; no new physical criterion introduced.
rep['mode_status']=rep.phys_id.map(agg)
rep['window_status']=rep.phys_id.map(m.groupby('phys_id').window_status.agg(lambda s:'window_unstable' if (s=='window_unstable').any() else s.iloc[0]))
rep['near_short_consistent']=rep.phys_id.map(m.groupby('phys_id').near_short_consistent.any())
out=[]
for t in trk.itertuples():
    g=rep[rep.track_id==t.track_id].sort_values('N')
    conflict=bool((g.mode_status=='conflict_mode_in_descendant_span').any() or g.dominant_level_revised.fillna('').str.contains('ambiguous').any())
    st=('insufficient_points' if t.nN<3 else 'identity_ambiguous' if t.any_ambiguous else 'conflict' if conflict else 'near_short_candidate' if g.near_short_consistent.fillna(False).any() else 'window_sensitive' if (g.window_status=='window_unstable').any() else 'kappa_sensitive' if (g.mode_status=='kappa_sensitive').any() else 'no_flag')
    old=actual.set_index('track_id').loc[t.track_id,'track_status']
    if st!=old:out.append(dict(track_id=t.track_id,blind_name=t.blind_name,old=old,aggregated=st))
res={'physical_modes_aggregate_differs_from_first':len(diff),'tracks_changed':out,'physical_mode_examples':diff.reset_index().head(10).to_dict('records')}
json.dump(res,open(OUT/'review_track_aggregate_results.json','w',encoding='utf-8'),indent=2,ensure_ascii=False)
print(json.dumps(res,indent=2,ensure_ascii=False))
