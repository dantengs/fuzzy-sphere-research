"""Read-only independent classification, provenance, and normalization review.
Writes only independent_review.json and REVIEW.md, never imports the pipeline.
"""
from pathlib import Path
import hashlib,json,sys,re,math
import numpy as np
import pandas as pd

R=Path(__file__).resolve().parent
OLD=R.parent/'N12_blind_dual_gate_20261025'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def js(p):return json.loads(Path(p).read_text(encoding='utf-8'))
checks={}; details={}; failures=[]
def ck(name,ok,detail=None):
    checks[name]=bool(ok)
    if detail is not None:details[name]=detail
    if not ok:failures.append(name)

cfgs={t:js(R/f'config/gate{t}.json') for t in ['090','085']}
diff={k:[cfgs['090'].get(k),cfgs['085'].get(k)] for k in set(cfgs['090'])|set(cfgs['085']) if cfgs['090'].get(k)!=cfgs['085'].get(k)}
ck('only_two_physical_threshold_fields_differ',set(diff)=={'run_id','raw_class_weight','raw_class_rule'} and {k:v for k,v in diff['raw_class_rule'][0].items() if k!='gate'}=={k:v for k,v in diff['raw_class_rule'][1].items() if k!='gate'},diff)
plan=js(R/'frozen_spectral_plan.json')
ck('frozen_configs_and_adapter',all(sha(R/f'config/gate{t}.json')==plan['configs'][t] for t in cfgs) and sha(R/'source_snapshot/blindpd/run_spectrum_only.py')==plan['adapter_sha256'])
source_files=[p for d in ['blindpd','cluster','tests'] for p in (OLD/'source_snapshot'/d).glob('*') if p.suffix in ['.py','.jl']]
ck('old_core_sources_byte_identical',all(sha(p)==sha(R/'source_snapshot'/p.relative_to(OLD/'source_snapshot')) for p in source_files),{'files':len(source_files)})
original=(OLD/'source_snapshot/blindpd/run.py').read_text(encoding='utf-8').split('    # ---- step 6a: exact recontraction (integer sector)')[0]
adapter=(R/'source_snapshot/blindpd/run_spectrum_only.py').read_text(encoding='utf-8').split('    # No OPE coefficients are computed or imported in this scope.')[0]
def striproots(s,start):
    a=s.index(start);b=s.index('    input_tree_start = tree_hashes(input_roots)',a)
    return s[:a]+s[b:]
ck('adapter_preserves_original_spectrum_prefix',striproots(original,'    # v0.3.2 (A5): every input tree')==striproots(adapter,'    # Spectrum-only adapter:'))
reg=js(R/'spectral_adapter_regression.json')
ck('shadow_spectrum_regression_actual_bytes',all(sha(R/'runs/baseline090'/f)==sha(OLD/'runs/gate090'/f) for f in reg),reg)
regx=js(R/'readonly_export_regression.json')
ck('shadow_export_recorded_byte_regression',not regx['different_byte_files'] and regx['metadata_semantically_identical'],{'files':regx['files'],'limitation':'receipt plus actual exported file hashes checked below; no remote re-export during review'})
ck('shadow_export_actual_receipt_hashes',all(sha(R/'exported/shadow/kk/N12'/p)==h for p,h in regx['new'].items()) and regx['new']==regx['accepted'])
receipt=js(R/'mainchain_export_receipt.json')
ck('mainchain_export_receipt_actual_hashes',all(sha(R/'exported/mainchain/kk/N12'/p)==v['sha256']==sha(R/'inputs/kk/N12'/p) and (R/'inputs/kk/N12'/p).stat().st_size==v['bytes'] for p,v in receipt['files'].items()),{'files':len(receipt['files'])})
for t in cfgs:
    run=R/f'runs/gate{t}';man=js(run/'MANIFEST.json')
    ck(t+'_manifest_inputs',all(sha(p)==h for p,h in man['input_files_sha256'].items()),{'files':len(man['input_files_sha256'])})
    ck(t+'_manifest_code',all(sha(R/'source_snapshot'/p)==h for p,h in man['code'].items()),{'files':len(man['code'])})
    ck(t+'_manifest_outputs',all(sha(run/p)==h for p,h in man['outputs'].items()),{'files':len(man['outputs'])})
    ck(t+'_manifest_config',man['config']==cfgs[t] and man['config_sha256']==sha(R/f'config/gate{t}.json'))
    ck(t+'_runtime', (man['python'],man['numpy'],man['pandas'])==('3.10.12','2.2.6','2.3.3'))
    ck(t+'_frozen_kappa_pool',cfgs[t]['kappa_rule']['pool_sizes']==[6,7,8,9,10])

m=js(R/'inputs/kk/N12/meta.json');par=pd.read_csv(R/'inputs/physics/N12/parity.csv')
ck('mainchain_run_identity','supp_v0116_20261012/N12' in m['run_dir'] and 'shadow' not in m['run_dir'])
ck('mainchain_12blocks_30edges',len(m['blocks'])==12 and len(m['edges'])==30)
ck('mainchain_manifest_sha',sha(R/'inputs/physics/N12/manifest.toml')==m['run_manifest_sha256'])
ck('parity_1072_rows_24windows',len(par)==1072 and len(par.groupby(['sA','sB','L','window']))==24)
ck('parity_is_downloaded_mainchain_bytes',all(sha(R/'inputs/physics/N12'/f)==sha(R/'cluster_records/parity_20261013/N12'/f) for f in ['parity.csv','parity_kk.csv','parity_summary.toml']))
ck('parity_kk_411_rows',len(pd.read_csv(R/'inputs/physics/N12/parity_kk.csv'))==411)
emax=cmax=0.;par_ok=True;edge_ok=True;guard={};source_sha_consistency=True;srcsha={}
for key,b in m['blocks'].items():
    a,bb,L=map(int,re.match(r's(\d+)_s(\d+)_L(\d+)',key).groups())
    pp=par[(par.sA==a)&(par.sB==bb)&(par.L==L)&(par.window==b.get('source_window','block'))].sort_values('index')
    par_ok &= len(pp)==len(b['energy']) and list(pp['index'])==list(range(1,len(pp)+1))
    emax=max(emax,float(np.max(abs(pp.energy.to_numpy()-b['energy']))));cmax=max(cmax,float(np.max(abs(pp.C2.to_numpy()-b['c2']))))
    par_ok &= np.array_equal(pp.X.to_numpy(),b['x']) and set(pp.P).issubset({-1,1})
    edges=[e for e in m['edges'] if (e['a'],e['b'],e['li'])==(a,bb,L)]
    needed=[1] if L==0 else [L-1,L,L+1]
    ids=set()
    if sorted(e['lf'] for e in edges)==needed:
        for i,en in enumerate(b['energy'],1):
            if all(e['target_frontier'] is None or en<e['target_frontier']-e['energy_atol'] for e in edges):ids.add(i)
    guard[(f's{a}_s{bb}',L)]=ids
    for e in edges:
        edge_ok &= list(e['source_E'])==list(b['energy']) and max(abs(np.array(e['source_C2'])-b['c2']))<1e-5 and e['identity']['source_sha']==b['eig_ckpt_sha']
        if key in srcsha:source_sha_consistency &= srcsha[key]==e['source_colsha']
        srcsha[key]=e['source_colsha']
        edge_ok &= sha(R/'inputs/kk/N12'/e['bin'])==e['bin_sha256']
        edge_ok &= (R/'inputs/kk/N12'/e['bin']).stat().st_size==8*(2*e['ns']*e['nt']+4*e['ns'])
ck('all_block_parity_energy_C2_X_index_checks',par_ok and emax<1e-9 and cmax<1e-5,{'max_energy_error':emax,'max_C2_error':cmax})
ck('edge_source_identity_shape_and_binary_sha',edge_ok)
ck('all_source_columns_consistent_across_outgoing_edges',source_sha_consistency)
target_ok=True;target_parity_ok=True;target_e=target_c=0.;target_checks=0;container_sha_differences=[];target_only_no_parity=[]
for e in m['edges']:
    key=f"s{e['a']}_s{e['b']}_L{e['lf']}"
    isblock=e['target_status'] in ['reused_run_window','block_top_frontier']
    if isblock and key in srcsha:
        target_ok &= e['target_colsha']==srcsha[key] and list(e['target_E'])==m['blocks'][key]['energy'] and max(abs(np.array(e['target_C2'])-m['blocks'][key]['c2']))<1e-5;target_checks+=1
        if e['identity']['target_sha']!=m['blocks'][key]['eig_ckpt_sha']:container_sha_differences.append(e['key'])
    pp=par[(par.sA==e['a'])&(par.sB==e['b'])&(par.L==e['lf'])&(par.window==('block' if isblock else 'target'))].sort_values('index')
    if len(pp)==0 and key not in m['blocks']:
        target_only_no_parity.append(e['key']);continue
    target_parity_ok &= len(pp)==len(e['target_E'])
    if len(pp)==len(e['target_E']):
        target_e=max(target_e,float(max(abs(pp.energy.to_numpy()-e['target_E']))));target_c=max(target_c,float(max(abs(pp.C2.to_numpy()-e['target_C2']))))
ck('target_source_gauge_column_identity_E_C2',target_ok,{'edges_checked':target_checks,'container_sha_differences_despite_equal_columns':container_sha_differences})
ck('all_classification_target_parity_E_C2_bindings',target_parity_ok and target_e<1e-9 and target_c<1e-5,{'max_energy_error':target_e,'max_C2_error':target_c,'L4_target_only_without_parity_rows':target_only_no_parity})

order=['primary','descendant','nonprimary_partial_family_coverage','nonprimary_no_family_coverage','mixed_primary_descendant','unclassifiable_unguarded','unclassifiable_not_KK_source']
tables={};summary={}
for t,cfg in cfgs.items():
    run=R/f'runs/gate{t}';raw=pd.read_csv(run/'raw_levels_all_copies.csv',float_precision='round_trip');phys=pd.read_csv(run/'raw_levels_classified.csv',float_precision='round_trip');w=cfg['raw_class_weight']
    pred=[]
    for r in raw.itertuples():
        if r.guarded and r.w_primary>=w:c='primary'
        elif r.w_descendant>=w:c='descendant'
        elif not r.guarded:c='unclassifiable_not_KK_source' if pd.isna(r.block_index) else 'unclassifiable_unguarded'
        elif r.w_primary<=1-w:c='nonprimary_no_family_coverage' if r.w_descendant<=.3 else 'nonprimary_partial_family_coverage'
        else:c='mixed_primary_descendant'
        pred.append(c)
    ck(t+'_independent_allcopy_classification',list(raw.cls)==pred,{'rows':len(raw)})
    n=raw[raw.N==12];p=phys[phys.N==12]
    ck(t+'_independent_N12_guard',all(bool(r.guarded)==(not pd.isna(r.block_index) and int(r.block_index) in guard[(r.block,r.L)]) for r in n.itertuples()))
    ck(t+'_no_unguarded_primary',not ((~raw.guarded)&(raw.cls=='primary')).any())
    # Independently recreate physical keys, class set and chosen complete representative row.
    genkeys=[f'N{r.N}:C{r.C2}:L{r.L}:P{r.P:+d}:{r.energy:.7f}' for r in raw.itertuples()]
    ck(t+'_physical_keys',genkeys==list(raw.phys_level_key))
    rows={r.phys_level_key:r for r in phys.itertuples()};aggok=True
    for key,g in raw.groupby('phys_level_key'):
        pr=rows[key];classes='|'.join(sorted(set(g.cls)));best=g.sort_values(['cls','w_primary'],key=lambda s:s.map({c:i for i,c in enumerate(order)}) if s.name=='cls' else s,ascending=[True,False]).iloc[0]
        aggok &= pr.n_copies==len(g) and pr.classes==classes and bool(pr.copy_class_consistent)==('|' not in classes) and abs(pr.w_primary_min-g.w_primary.min())<1e-14 and abs(pr.w_primary_max-g.w_primary.max())<1e-14
        aggok &= pr.cls==best.cls and pr.block==best.block and pr.basis_index==best.basis_index and abs(pr.w_primary-best.w_primary)<1e-14
    ck(t+'_independent_copy_aggregation',aggok,{'physical_rows':len(phys),'class_inconsistent':int((~phys.copy_class_consistent).sum())})
    ck(t+'_parent_phys_only_for_descendants',phys.loc[phys.cls!='descendant','parent_phys_id'].isna().all())
    unknown=p[p.cls.str.startswith('unclassifiable')]
    summary[t]={'N12_all_copies':len(n),'N12_physical_rows':len(p),'allcopy_counts':n.cls.value_counts().to_dict(),'physical_counts':p.cls.value_counts().to_dict(),'unguarded_copies':int((~n.guarded).sum()),'unknown_physical':unknown[['phys_level_key','block','L','C2','Delta','guarded']].to_dict('records'),'descendant_total_pass_parent_below_gate':p[(p.cls=='descendant')&(p.parent_weight<w)][['phys_level_key','w_descendant','parent_weight','parent_pid']].to_dict('records'),'N12_copy_inconsistent':int((~p.copy_class_consistent).sum())}
    tables[t]=(raw,phys)

g0=js(R/'runs/gate090/gates.json');g1=js(R/'runs/gate085/gates.json');gb=js(R/'runs/baseline090/gates.json')
ck('kappa_threshold_and_histogram_identical_to_old_pool',g0['kappa_threshold']==g1['kappa_threshold']==gb['kappa_threshold'] and g0['kappa_rule']==g1['kappa_rule']==gb['kappa_rule'],{'threshold':g0['kappa_threshold']})
# Independent matrix-level reconstruction of the prespecified N6-10 pool.
pool=[]
for N in [6,7,8,9,10]:
    mm=js(R/f'inputs/kk/N{N}/meta.json');pp=pd.read_csv(R/f'inputs/physics/N{N}/parity.csv',float_precision='round_trip');aa=mm['calibration']['alpha'];e0=mm['calibration']['E0'];coef=mm['calibration']['coefficients']
    for key,b in mm['blocks'].items():
        a,bb,L=map(int,re.match(r's(\d+)_s(\d+)_L(\d+)',key).groups())
        if L>cfgs['090']['L_max']:continue
        E=np.array(b['energy']);C=np.array(b['c2']);X=np.array(b['x']);P=pp[(pp.sA==a)&(pp.sB==bb)&(pp.L==L)&(pp.window==b.get('source_window','block'))].sort_values('index').P.to_numpy()
        edges=[e for e in mm['edges'] if (e['a'],e['b'],e['li'])==(a,bb,L)];needed=[1] if L==0 else [L-1,L,L+1]
        if sorted(e['lf'] for e in edges)!=needed:continue
        guarded=np.ones(len(E),dtype=bool)
        for e in edges:
            if e['target_frontier'] is not None:guarded &= E<e['target_frontier']-e['energy_atol']
        for c in sorted(set(np.rint(C).astype(int))):
            ids=np.flatnonzero(guarded&(abs(C-c)<1e-5))
            if not len(ids):continue
            K=np.zeros((len(ids),len(ids)))
            for e in edges:
                v=np.fromfile(R/f'inputs/kk/N{N}'/e['bin'],dtype='<f8');nt,ns=e['nt'],e['ns'];M=coef[0]*v[:nt*ns].reshape((nt,ns),order='F')+coef[1]*v[nt*ns:2*nt*ns].reshape((nt,ns),order='F');tid=np.flatnonzero(abs(np.array(e['target_C2'])-c)<1e-5)
                A=M[np.ix_(tid,ids)]*(np.array(e['target_E'])[tid,None]<E[ids][None,:]-e['energy_atol'])
                K+=(2*e['lf']+1)/(2*L+1)*(A.T@A)
            for x,p in sorted(set(zip(X[ids],P[ids]))):
                pick=(X[ids]==x)&(P[ids]==p);ev,U=np.linalg.eigh(K[np.ix_(pick,pick)]);db=aa*(np.einsum('ij,i,ij->j',U,E[ids[pick]],U)-e0);kap=np.where(ev<1e-12,0.,ev/(2*np.maximum(db,1e-12)));pool.extend(kap[db<=cfgs['090']['Delta_max']])
positive=np.array([k for k in pool if k>0]);hist,bins=np.histogram(np.log10(positive),np.arange(-12,1+1e-9,.25));choices=[(int(hist[i]),float(bins[i])) for i in range(len(hist)) if bins[i]>=-3-1e-9 and bins[i+1]<=-.5+1e-9];count,left=min(choices);indthr=10**(left+.125)
ck('independent_matrix_level_kappa_pool_valley',indthr==g0['kappa_threshold'] and count==g0['kappa_rule']['bin_count'],{'pool_modes':len(pool),'positive_modes':len(positive),'bin_left':left,'bin_count':count,'threshold':indthr})
ck('primary_modes_tracks_normalization_gate_invariant',all(sha(R/'runs/gate090'/f)==sha(R/'runs/gate085'/f) for f in ['primary_modes_all_copies.csv','primaries_per_N.csv','primary_tracks.csv','family_spans.csv','normalization_constants.csv']))
ck('scope_explicit_no_OPE_outputs',all(js(R/f'runs/gate{t}/gates.json')['OPE_status']=='new_mainchain_fullQ_not_available' and not any('ope' in p.name.lower() for p in (R/f'runs/gate{t}').iterdir()) for t in cfgs))
norm=pd.read_csv(R/'runs/gate090/normalization_constants.csv');norm=norm[norm.N==12].set_index('quantity').value.to_dict()
cal=m['calibration'];E0=cal['E0'];alpha=cal['alpha']
J=m['blocks']['s0_s1_L1']['energy'][cal['current']-1]
S=m['blocks']['s0_s0_L0']['energy'][cal['singlet']-1]
dS=m['blocks']['s0_s0_L1']['energy'][cal['descendant']-1]
Tstress=min(e for e,c in zip(m['blocks']['s0_s0_L2']['energy'],m['blocks']['s0_s0_L2']['c2']) if abs(c)<1e-5)
norminfo={'E0':E0,'alpha':alpha,'current_energy':J,'current_Delta':alpha*(J-E0),'stress_Delta':alpha*(Tstress-E0),'singlet_Delta':alpha*(S-E0),'singlet_descendant_gap':alpha*(dS-S),'singlet_descendant_gap_error':cal['descendant_gap_error']}
ck('N12_normalization_anchor',abs(alpha*(J-E0)-2)<1e-10 and abs(alpha-2/(J-E0))<1e-12 and norm['E0']==E0 and abs(norm['alpha']-alpha)<1e-14,norminfo)
ck('all_N12_raw_Delta_formula',max(abs(tables['090'][0].query('N==12').Delta-alpha*(tables['090'][0].query('N==12').energy-E0)))<1e-12)
ck('parity_Delta_same_calibration',float(max(abs(par.Delta-alpha*(par.energy-E0))))<1e-9)
c14=[]
for (bl,L),ids in guard.items():
    b=m['blocks'][bl+f'_L{L}']
    if L==3 and bl=='s0_s0':c14=[i for i,c in enumerate(b['c2'],1) if abs(c-14)<1e-5]
ck('L3_C14_zero_guarded',bool(c14) and not set(c14)&guard[('s0_s0',3)],{'source_indices':c14})
low=pd.read_csv(R/'runs/gate090/primaries_per_N.csv').query('N==12').sort_values('Delta').head(12)
joined=tables['090'][1].merge(tables['085'][1],on='phys_level_key',suffixes=('_090','_085'))
changed=joined[(joined.N_090==12)&(joined.cls_090!=joined.cls_085)][['phys_level_key','Delta_090','cls_090','cls_085','w_primary_090','w_descendant_090']]
# Static audit only: this does not execute or submit the fullQ job.
job=R/'fullq_job';jp=js(job/'PLAN.json');sb=(job/'fullq_mainchain.sbatch').read_text();driver=(job/'xy_full_sources_sectors.jl').read_text()
old_driver=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/N12_Lle3_preliminary_20261025/01_cluster_records/Tcc_v0.0.1_20261011/review/n12_blind_prep_20261024/xy_full_sources_sectors.jl')
ck('pending_fullQ_driver_byte_identical',sha(job/'xy_full_sources_sectors.jl')==sha(old_driver)==jp['source_script_sha256'])
ck('pending_fullQ_input_guards_match',jp['parity_sha256']==sha(R/'inputs/physics/N12/parity_kk.csv') and jp['config_sha256']==sha(R/'inputs/physics/N12/coverage_run.toml') and all(jp[k] in sb for k in ['source_script_sha256','parity_sha256','config_sha256']))
ck('pending_fullQ_scope_static',"TCC_XY_SECTORS='0,1;0,2;0,0'" in sb and '"$PARITY" 3' in sb and 'test ! -e "$OUT/N12"' in sb and 'flock -n 9' in sb and 'fullQ_mainchain_20261028' in sb)
job_review={'status':'STATIC_REVIEW_ONLY_NOT_SUBMITTED','script_sha256':sha(job/'xy_full_sources_sectors.jl'),'sbatch_sha256':sha(job/'fullq_mainchain.sbatch'),'requested_cpus':64,'requested_memory':'350G','requested_walltime':'12:00:00','scope':'3 integer sectors, scalar sources Delta<=5, target ranks 0..3 Delta<=6.6, production KK threshold 0.25, complete coefficients without tail clipping','findings':['No obvious wrong run/parity/output identity in static inspection; frozen script matches accepted old driver byte for byte.','Full Q contraction will read existing large eigenvector windows and do new operator contractions; it is not the small read-only streaming exporter.','350G allocation is above the supplied old-shadow 97GiB measured peak, but this review does not guarantee new peak or runtime.','Wrapper locks its own launch path and refuses an existing N12 output directory; it does not detect arbitrary writers bypassing that lock.','COMMIT value is checked; source tree digest is recorded by the driver. No independent expected source-tree digest is enforced by this wrapper.','After authorization, confirm no same-output live task before launch, verify exact source-tree/input identities, then audit output manifest and projection/parity/Q basis hashes before connecting blind OPE.'],'not_executed':True}
result={'status':'PASS_WITH_SCOPE_LIMITATIONS' if not failures else 'FAIL','scope':'N12 mainchain integer spectrum-only, frozen v0.3.5 adapter; not blind OPE completion','reviewer':'independent child agent; did not import pipeline or read unblind/published values','checks':checks,'details':details,'failures':failures,'classification':summary,'N12_gate_changes':changed.to_dict('records'),'N12_low_modes':low[['rep','L','P','Delta','sigma_Delta','kappa','n_copies','blind_name']].to_dict('records'),'normalization':norminfo,'limitations':['No new-mainchain fullQ, blind OPE remains unavailable.','Source windows cover only three integer subgroup blocks at L0-3; L4 is target-only.','All three L4 guard targets have no rows in parity.csv; they are only K/P-norm targets, not classification source windows. No L4 primary/parity classification is certified.','Parity binding checks metadata, energies, C2, X, order and mainchain receipts; parity table has no independent eigenvector-column hash, so this is not an eigenvector-level fresh parity recomputation.','Some reused target checkpoint-container hashes differ from block eig checkpoint hashes; identical ordered column hashes, energies and C2 support their gauge equivalence.','Total descendant weight certifies membership of the aggregate descendant span; the strongest single parent may be below the raw gate.','Physical-copy class aggregation retains a priority-selected complete row and explicit class inconsistencies; it does not mean all copies independently agree.','Production KK projected-state count 411 uses producer criterion and is not the blind-primary mode count.','No remote writes, new cluster jobs or raw eigenvector reads performed in this review.']}
result['pending_fullQ_static_review']=job_review
(R/'independent_review.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
lines=['# Independent review — N12 mainchain blind spectrum, 2026-10-28','',f"Status: **{result['status']}**. {len(checks)-len(failures)}/{len(checks)} checks passed.",'','The reviewed result is an integer **spectrum-only** analysis. It must not be described as completed mainchain blind OPE. The independent checker did not import pipeline functions or read unblind/published numerical tables.','', '## Independent findings','',f"- Frozen core matches {len(source_files)} earlier source files byte for byte; adapter prefix differs only in frozen input roots. Seven shadow spectrum/normalization CSV files match accepted old outputs byte for byte.",'- Both manifests were checked against actual config, code, every input and every output SHA. Only run_id and the two intended raw-threshold fields differ between configurations.',f"- Kappa pool remains N6–10; histogram and threshold {g0['kappa_threshold']:.16g} are identical to the accepted shadow regression.",f"- New mainchain has 12 source blocks and 30 edges; 1072 parity rows in 24 windows and 411 production parity-KK rows. Energy/C2/X/order and source/target column identities passed the checks recorded in JSON.",f"- Normalization: E0={E0:.15g}, alpha={alpha:.15g}; current Delta={norminfo['current_Delta']:.12g}, stress Delta={norminfo['stress_Delta']:.12g}. Singlet descendant spacing is {norminfo['singlet_descendant_gap']:.12g}, retaining finite-N deviation rather than forcing it to one.",'- Every raw row was reclassified from weights, guard and block membership independently. Every physical-copy aggregate and selected representative was checked. Zero unguarded rows were promoted to primary.','']
for t,s in summary.items():
    lines += [f"### Raw threshold {cfgs[t]['raw_class_weight']}",'',f"N12: {s['N12_all_copies']} copy rows / {s['N12_physical_rows']} physical rows; physical classes: `{json.dumps(s['physical_counts'],ensure_ascii=False)}`.",'',f"Unknown physical rows: {len(s['unknown_physical'])}; copy-inconsistent physical rows: {s['N12_copy_inconsistent']}. Descendant rows with total-span weight passing but strongest single parent below the gate: {len(s['descendant_total_pass_parent_below_gate'])}.",'']
lines += [f"There are {len(changed)} N12 physical-class changes between the two gates. The old count of 18 unknowns was not reused. The (0,0), L3, C2=14 source indices {c14} have zero guarded membership and remain excluded from primary certification.",'','## Scope and interpretation limits','']+['- '+x for x in result['limitations']]
lines += ['','## Pending fullQ job — static review only','',job_review['scope']+'.','']+['- '+x for x in job_review['findings']]
if failures:lines += ['','## Failed checks','']+['- '+x for x in failures]
lines += ['','The machine-readable detail is `independent_review.json`; the self-contained checker is `independent_review.py`.']
(R/'REVIEW.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print(json.dumps({'status':result['status'],'checks':len(checks),'failures':failures,'N12_counts':{t:s['physical_counts'] for t,s in summary.items()},'normalization':norminfo},indent=2))
