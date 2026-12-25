"""Read-only comparison of retuned source spectra; no wavefunction identity claim."""
import csv, json, math, pathlib, collections, tomllib

HERE=pathlib.Path(__file__).parent;DATA=HERE/'evidence'
CORE=list(csv.DictReader(open('analysis/so5_spectrum_extrapolation_20260925/inputs/n5_n10_core_input_snapshot.csv',encoding='utf-8')))
CORE={int(r['nm']):r for r in CORE}
OLD_G={5:0.86429,6:0.8617,7:0.8717,8:0.8904,9:0.9150}
def rows(path,delimiter=','):
    with open(path,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=delimiter))
def clusters(rs):
    g=collections.defaultdict(list)
    for r in rs:g[(int(r['L']),round(float(r['C2'])))].append(r)
    out=[]
    for (l,c),xx in sorted(g.items()):
        chunk=[];start=None
        for x in sorted(xx,key=lambda x:float(x['energy'])):
            e=float(x['energy'])
            if start is None or e-start<=1e-7:chunk.append(x);start=e if start is None else start
            else:
                out.append(dict(L=l,C2=c,energy=start,delta=float(chunk[0]['delta']),copies=len(chunk)));chunk=[x];start=e
        if chunk:out.append(dict(L=l,C2=c,energy=start,delta=float(chunk[0]['delta']),copies=len(chunk)))
    return out
def anchor(rs,a,b,L,C,ordinal=0):
    v=sorted([r for r in rs if int(r['sA'])==a and int(r['sB'])==b and int(r['L'])==L and abs(float(r['C2'])-C)<1e-5],key=lambda r:float(r['energy']))
    return float(v[ordinal]['delta'])
reports=[];summary=[];raw_matches=[];channel_counts=[]
near_rows=[]
for n in range(5,10):
    p=DATA/'new'/f'N{n}';rs=rows(p/'summary.tsv','\t');sp=rows(p/'spectrum.tsv','\t')
    phy=tomllib.loads((p/'physics_report.toml').read_text());man=tomllib.loads((p/'manifest.toml').read_text())
    ope=tomllib.loads((p/'ope/ope.toml').read_text());cc=rows(p/'kk/channel_coverage.csv')
    groups=collections.defaultdict(list)
    for r in sp:groups[(int(r['sA']),int(r['sB']),int(r['L']),int(r['X']))].append(r)
    coverage=[]
    for key,v in sorted(groups.items()):
        dim=int(v[0]['sector_dim']);top=phy['alpha']*(max(float(x['energy']) for x in v)-phy['E0_kk'])
        full=len(v)>=dim;ok=full or top>=8-1e-8
        coverage.append(dict(block=key,states=len(v),sector_dim=dim,top_delta=top,full_sector=full,coverage_pass=ok))
    assert all(x['coverage_pass'] for x in coverage)
    bad=[r for r in rs if not (math.isfinite(float(r['H_res'])) and math.isfinite(float(r['C2_res'])) and float(r['H_res'])<=1e-6 and float(r['C2_res'])<=1e-6)]
    sg=sorted([r for r in rs if r['sA']=='0' and r['sB']=='0' and r['L']=='0' and abs(float(r['C2']))<1e-5],key=lambda r:float(r['energy']))
    tw=rows(p/'ope/phi_phi_towers.csv');sgp=[r for r in tw if r['basis']=='projected_t0.25' and r['C2']=='0']
    cl=clusters(rs)
    aa={'phi':anchor(rs,0,0,0,2),'s':anchor(rs,0,0,0,0,1),'t':anchor(rs,0,0,0,5),'j':anchor(rs,0,1,1,3),'stress':anchor(rs,0,0,2,0)}
    old=CORE[n]
    comp={k:{'old':float(old['delta_'+k]),'new':v,'difference':v-float(old['delta_'+k])} for k,v in aa.items()}
    oc={'s':ope['raw:phi_phi_S'],'j':ope['f_phi_phi_J'],'t':ope['raw:phi_phi_T14'],'stress':ope['raw:phi_phi_stress']}
    opcomp={k:{'old':float(old['f_'+k+'_raw']),'new':v,'difference':v-float(old['f_'+k+'_raw'])} for k,v in oc.items()}
    oldpath=DATA/'old/atlas_v6'/f'N{n}'/'spectrum_normalized.csv';orows=rows(oldpath) if oldpath.exists() else []
    osg=sorted([r for r in orows if int(r['ell'])==0 and abs(float(r['c2']))<1e-5],key=lambda r:float(r['energy']))
    used=set();matches=[]
    for x in osg:
        i,y=min(((i,y) for i,y in enumerate(sg) if i not in used),key=lambda z:abs(float(z[1]['delta'])-float(x['delta'])))
        diff=float(y['delta'])-float(x['delta']);assert abs(diff)<0.001
        used.add(i);matches.append(dict(N=n,old_delta=float(x['delta']),new_delta=float(y['delta']),difference=diff,old_parity=x['parity'],new_source_index=int(y['index'])))
    raw_matches.extend(matches)
    new_cas=sorted({x['C2'] for x in cl});old_cas=sorted({round(float(x['c2'])) for x in orows if int(x['ell'])<=4})
    available=collections.defaultdict(list)
    for i,x in enumerate(cl):available[(x['L'],x['C2'])].append((i,x['delta']))
    near=[];unmatched=[];ambiguous=0
    for x in sorted([x for x in orows if int(x['ell'])<=4],key=lambda x:float(x['delta'])):
        k=(int(x['ell']),round(float(x['c2'])));d=float(x['delta']);v=available[k]
        distances=sorted((abs(y-d),j,y) for j,(i,y) in enumerate(v))
        if not distances or distances[0][0]>0.001:unmatched.append(x);continue
        amb=len(distances)>1 and distances[1][0]<0.001;ambiguous+=int(amb)
        err,j,newdelta=distances[0];i,_=v.pop(j)
        item=dict(N=n,old_key=x['raw_key'],L=k[0],C2=k[1],old_SO5_rep=x['so5_rep'],old_parity=x['parity'],old_delta=d,new_delta=newdelta,absolute_difference=err,ambiguous_at_tolerance=amb)
        near.append(item);near_rows.append(item)
    channel_counts.extend(dict(N=n,L=l,C2=c,energy_clusters=sum(x['L']==l and x['C2']==c for x in cl),clusters_delta_le8=sum(x['L']==l and x['C2']==c and x['delta']<=8 for x in cl)) for l,c in sorted({(x['L'],x['C2']) for x in cl}))
    rec=dict(N=n,job_ids=[3348+n] if n<9 else [3357,3375],g_old=OLD_G[n],g_new=phy['g'],delta_g=phy['g']-OLD_G[n],
        version=man['tcc_version'],git_commit=man.get('git_commit'),source_rows=len(rs),source_blocks=len({(r['sA'],r['sB'],r['L']) for r in rs}),
        source_sectors=len(groups),full_sectors=sum(x['full_sector'] for x in coverage),source_L=[0,1,2,3,4],
        energy_casimir_clusters=len(cl),clusters_delta_le8=sum(x['delta']<=8 for x in cl),
        max_raw_delta=max(float(r['delta']) for r in rs),source_max_rH=max(float(r['H_res']) for r in rs),source_max_rC2=max(float(r['C2_res']) for r in rs),
        source_residual_gate='FAIL' if bad else 'PASS_recorded_residuals_only',bad_source_rows=bad,
        source_singlets_L0=len(sg),source_singlets_L0_delta_le8=sum(float(x['delta'])<=8 for x in sg),
        old_source_singlets_L0=len(osg) if osg else None,additional_raw_singlets=len(sg)-len(osg) if osg else None,
        old_source_singlets_retained_near_g=len(matches),max_common_raw_singlet_delta_difference=max((abs(x['difference']) for x in matches),default=None),
        new_raw_singlet_deltas_without_old_match=[float(x['delta']) for i,x in enumerate(sg) if i not in used] if osg else None,
        projected_singlets_t025_including_vacuum=len(sgp),projected_singlet_tower=[dict(delta=float(x['delta_current_scaled']),phiphi=float(x['finite_N_magnitude']),Hmix_raw=float(x['energy_mixing_residual'])) for x in sgp],
        primary_component_rows_t025=phy['primary_candidates'],old_physical_spectrum_rows=len(orows) if orows else None,
        old_rows_L_le4=sum(int(x['ell'])<=4 for x in orows) if orows else None,old_rows_L_gt4=sum(int(x['ell'])>4 for x in orows) if orows else None,
        old_L_range=sorted({int(x['ell']) for x in orows}),old_max_delta=max((float(x['delta']) for x in orows),default=None),
        additional_C2_channels_vs_old_Lle4=sorted(set(new_cas)-set(old_cas)) if old_cas else None,
        old_Lle4_near_g_matching=dict(tolerance=0.001,matched=len(near),unmatched=len(unmatched),max_delta_difference=max((x['absolute_difference'] for x in near),default=None),
            ambiguous_close_levels=ambiguous,scope='L,C2,Delta energy matching only; different g; no wavefunction or physical-parity identity transfer'),
        F_old=float(old['delta_stress'])-3,F_new=phy['F'],anchors=comp,OPE_anchors=opcomp,
        stages_done=sorted(k for k,v in man['stages'].items() if v.get('status')=='done'),
        KK_channel_statuses=dict(collections.Counter(r['status'] for r in cc)),sector_coverage=coverage)
    reports.append(rec)
    summary.append(dict(N=n,g_old=OLD_G[n],g_new=phy['g'],source_rows=len(rs),energy_clusters=len(cl),clusters_delta_le8=rec['clusters_delta_le8'],old_L0_singlets=rec['old_source_singlets_L0'],new_L0_singlets=len(sg),new_L0_singlets_delta_le8=rec['source_singlets_L0_delta_le8'],new_projected_L0_singlets_t025=len(sgp),delta_S_old=comp['s']['old'],delta_S_new=comp['s']['new'],delta_S_difference=comp['s']['difference'],source_rC2_max=rec['source_max_rC2'],source_residual_gate=rec['source_residual_gate']))
def savecsv(name,rs):
    with open(HERE/name,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
savecsv('comparison_summary.csv',summary);savecsv('common_raw_singlets.csv',raw_matches);savecsv('new_energy_clusters_by_channel.csv',channel_counts);savecsv('near_g_spectrum_matches.csv',near_rows)
result=dict(scope='read-only small saved data; no full wavefunction/H action replay; couplings retuned, so near-g comparison only',N5_old_scope='five named core anchors, no same-scope full-spectrum inventory found',
    identity_limits='new clusters group L,C2,energy only; not full SO5 representation or physical-parity certification',datasets=reports,
    N5_empty_target_check=dict(pair=[2,2],source_L=4,target_L=5,target_dim=0,target_status='empty_block',source_deltas=[6.432376554325586,6.4443537392354475],
        C2=[14,15],K2_from_existing_nonempty_edges=[0.5891796075206541,0.6998834647840466],report_incomplete_records=8,
        interpretation='empty L5 incorrectly reported as missing; both K2 exceed all configured thresholds through 0.5, so no low-K candidate added by this metadata correction'))
(HERE/'comparison.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
