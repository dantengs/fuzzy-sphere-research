exec(open(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\harden\inspect_saved.py',encoding='utf-8-sig').read().split("print('first vs worst phys'")[0])
s=pd.read_csv(out/'surviving_sectors_no_primary.csv'); s=s[s.guarded_sector_states>0]
keys=set(zip(s.N,s.pid));hit=m[[k in keys for k in zip(m.N,m.pid)]]
print('guarded failures',len(s),'unique modes',len(hit),'by status',hit.mode_status.value_counts().to_dict())
hit=hit[hit.mode_status.eq('no_flag')];ids=set(hit.phys_id)
print('no flag affected phys',len(ids))
miss=o[o.publishable&o.ope_identity_status.eq('ok')&(o.X_phys_id.isin(ids)|o.Z_phys_id.isin(ids))]
print('publishable OPE incorrectly ok',len(miss));miss.to_csv(out/'ope_ok_missed_window_failure.csv',index=False)
print(miss[['N','X_phys_id','Z_phys_id','ope_identity_status']].head().to_string(index=False))
print('distinct failed example N12 pid36',m[(m.N==12)&(m.pid==36)].to_dict('records'))
