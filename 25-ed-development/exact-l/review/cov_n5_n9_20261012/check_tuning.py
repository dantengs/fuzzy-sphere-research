import pathlib,json,tomllib
r=pathlib.Path(__file__).parent
j=json.loads((r/'comparison.json').read_text(encoding='utf-8'))
out=[]
for x in j['datasets']:
    s=tomllib.loads((r/'evidence/new'/('N'+str(x['N']))/'tune/selected_g.toml').read_text())
    a,b=s['bracket'];points={float(p['g']):float(p['F']) for p in s['points']}
    e=s['energies'];f=2*(e['stress']-e['ground'])/(e['current']-e['ground'])-3
    overlap=min(s['continuity_overlaps'].values())
    assert points[a]*points[b]<0 and a<=s['g']<=b
    assert b-a<=1e-4 and abs(f)<=1e-5 and abs(f-s['F'])<1e-12
    assert overlap>=0.95 and s['final_energy_difference']<=1e-7
    out.append(dict(N=x['N'],old_g=x['g_old'],new_g=s['g'],change=s['g']-x['g_old'],
        relative_change_percent=100*(s['g']-x['g_old'])/x['g_old'],old_F=x['F_old'],new_F_recomputed=f,
        bracket=[a,b],bracket_width=b-a,old_reported_g_in_new_bracket=a<=x['g_old']<=b,
        min_anchor_neighbor_overlap=overlap,ordinary_check_energy_difference=s['final_energy_difference']))
report=dict(status='PASS_saved_tuning_acceptance_checks',
    criterion='F=2*(ET-E0)/(EJ-E0)-3; |F|<=1e-5; signed bracket width<=1e-4',
    scope='recomputed from saved tuning energies and receipts; no fresh many-body calculation',
    N5_old_g_precision='approximately five decimals; full original precision unavailable',
    brackets_are_not_statistical_confidence_intervals=True,results=out)
(r/'coupling_comparison.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
for x in out:print(x['N'],x['old_g'],x['new_g'],x['change'],x['new_F_recomputed'],x['bracket'],x['old_reported_g_in_new_bracket'])
