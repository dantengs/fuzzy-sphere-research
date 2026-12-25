"""Read existing result tables only; no eigensolves or remote mutation."""
import csv, hashlib, json, math, pathlib, re, tomllib

BASE = pathlib.Path(__file__).resolve().parent
OPT = pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化')
ROWS = []

def add(N, g, windows, E0, EJ, ET, source, revision='', scope=''):
    r = dict(N=N, Ne=2*N, nf=4, g_V_over_U=g, E0=E0, EJ=EJ,
             Estress=ET, current_gap=EJ-E0, Delta_stress=2*(ET-E0)/(EJ-E0),
             source=str(source), revision=revision, identity_scope=scope,
             global_ground_verified=False, PH_parity_verified=False)
    for c2, label in [(0,'S'),(2,'phi'),(5,'T14'),(9,'M6'),(14,'M8')]:
        vals=[]
        for L, energies, cs in windows:
            if L != 0: continue
            vals += [e for e,c in zip(energies,cs) if abs(c-c2)<1e-5 and (c2 != 0 or e>E0+1e-6)]
        if vals:
            r['E_'+label+'_candidate']=min(vals)
            r['Delta_'+label+'_candidate']=2*(min(vals)-E0)/(EJ-E0)
        else:
            r['E_'+label+'_candidate']=''
            r['Delta_'+label+'_candidate']=''
    ROWS.append(r)

for f in sorted((BASE/'remote'/'zhou_gscan_small').glob('scan-*.toml')):
    d=tomllib.loads(f.read_text())
    for p in d.get('points',[]):
        states=p['states']; ws=[]
        for w in p['windows']:
            sa,sb,L=map(int,re.findall(r'\d+',w['block']))
            ws.append((L,w['energies'],w['c2_values']))
        add(d['N'],p['g'],ws,states['ground']['energy'],states['current']['energy'],
            states['stress']['energy'],f,scope='historical observed low windows; rank-by-energy C2 candidates; no parity or blind identity receipt')

f=OPT/'zhou_v0.0.4'/'cpu_ab_20261005'/'allocations'/'job3068_points.json'
d=json.loads(f.read_text())
for p in d['points']:
    q=tomllib.loads(p['toml']); t=q['targets']
    ws=[(0,t['ground']['energies'],t['ground']['c2_values'])]
    add(10,q['g'],ws,t['ground']['energy'],t['current']['energy'],t['stress']['energy'],
        f,revision=q.get('tag',''),scope='N10 observed low windows; local archived point TOML with original SHA; targets checked ordinary vs locked; no parity')

for f in sorted((BASE/'remote'/'n12_tune_points').glob('*.json')):
    if f.name=='selected_g.json': continue
    d=json.loads(f.read_text()); t=d['targets']
    ws=[(0,t['ground']['energies'],t['ground']['C2_values'])]
    add(12,d['g'],ws,t['ground']['energy'],t['current']['energy'],t['stress']['energy'],f,
        revision=d['solver']+'_'+d['revision'],scope='N12 adaptive tuning low windows; no new spectrum or blind identity acceptance; no parity')

fields=list(ROWS[0])
with (BASE/'existing_zhou_scans_current_normalized.csv').open('w',newline='',encoding='utf-8-sig') as f:
    w=csv.DictWriter(f,fields); w.writeheader(); w.writerows(ROWS)

remote_receipts={}
for line in (BASE/'remote_sha256_20261023.txt').read_text(encoding='utf-8-sig').splitlines():
    sha,remote=line.split(None,1); remote_receipts[pathlib.PurePosixPath(remote).name]=(sha,remote)
files=[]
for f in sorted((BASE/'remote').rglob('*')):
    if not f.is_file(): continue
    sha=hashlib.sha256(f.read_bytes()).hexdigest(); expected,remote=remote_receipts[f.name]
    assert sha==expected,(f,sha,expected)
    files.append(dict(local=str(f),remote=remote,size_bytes=f.stat().st_size,sha256=sha,remote_sha256_matches=True))

wide=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N6_wide_tuning_20261023\results\wide_scan.json')
w=json.loads(wide.read_text()); widecsv=wide.with_name('N6_wide_coupling_scan.csv')
wide_rows=list(csv.DictReader(widecsv.open(encoding='utf-8-sig')))
counts={str(n):dict(records=sum(r['N']==n for r in ROWS),
    distinct_g=sorted(set(r['g_V_over_U'] for r in ROWS if r['N']==n))) for n in sorted(set(r['N'] for r in ROWS))}
manifest=dict(schema='2306-allfig-readonly-data-audit-v1',audit_date='2026-10-23',
    remote_available=True,remote_checked='2026-10-23T21:28+08:00',
    policy='existing data only; no sbatch; no remote mutation; initial discovery read-only, followed by explicitly authorized local small-matrix postprocessing',
    normalization='Delta_X=2*(E_X-E0)/(EJ-E0), Delta_J=2; g=V/U; four fermion flavors, total Ne=2*Norb',
    downloaded_files=files,extracted_csv=str(BASE/'existing_zhou_scans_current_normalized.csv'),
    extracted_counts=counts,
    n6_wide=dict(path=str(wide),csv=str(widecsv),csv_rows=len(wide_rows),
        total_evaluations=w['evaluations'],production_commit=w['production_commit'],
        data_sha256=hashlib.sha256(wide.read_bytes()).hexdigest(),csv_sha256=hashlib.sha256(widecsv.read_bytes()).hexdigest(),
        accepted_numerical_receipt=r'E:\CodeXFiles\fuzzy sphere计算事务\N6_wide_tuning_20261023\worker\verify_wide_scan.json',
        scope='full target-C2 spaces in four exported blocks; no global ground or PH/primary identity proof away from reference'),
    rejected_substitutes=[dict(path=str(OPT/'o5_locked_tuning_20261005'/'results'),reason='nf=6, Ne=N; ordinary O5 vector+scalar U1,h1; different model from nf4 SO5 Ne=2N V/U'),
        dict(path=r'E:\CodeXFiles\fuzzy sphere技术学习\remote_results\protected_tuning_a168450',reason='two-parameter u1,h1 tuning; no established conversion to target V/U Hamiltonian'),
        dict(path=r'E:\CodeXFiles\fuzzy sphere技术学习\dqcp_reproduction\paper_reader',reason='paper source, tables, plots and copied/digitized values are reference only')],
    gaps=[dict(target='Fig3a-c',status='unavailable_in_audited_existing_outputs',required='m2(g,N), vacuum-to-vector m(g,N), same fixed g for N5-10; operator normalization, vacuum and state provenance',note='not found is not a proof no historical computation exists'),
        dict(target='Fig5b,d',status='partial_low_window_candidates_only',required='correct parity-resolved J-curl and vector L2 descendant identity across common g,N'),
        dict(target='Fig5a,c; Fig6a; Fig7a,b',status='available_partial',required='N6 wide candidate curves plus N4/N10/N12 narrow historical low windows; other N wide grids missing'),
        dict(target='Fig6b; TableI',status='insufficient_common_g_cross_N_grid',required='fixed V/U singlet S dimensions across N; tuned-g size series is different observable'),
        dict(target='Fig7c,d',status='partial_candidates_only',required='C2=9/14 rank3/4 L0 low windows exist only at selected sizes/couplings; no independent PH/primary certification'),
        dict(target='Fig8',status='unavailable_accepted_grid',required='same common multi-N multi-g primary spectrum as Fig7 plus CPT joint fitting; tuned-g series or foreign-model fits do not suffice'),
        dict(target='Fig9a,b',status='unavailable_in_audited_existing_outputs',required='C_V(theta,N,g) with density operator and vacuum-to-phi normalization, antipodal and spatial-integral reductions',note='OPE data and truncated spectra cannot replace equal-time correlators')],
    search_scope=dict(local_roots=[r'E:\CodeXFiles\fuzzy sphere计算优化',r'E:\CodeXFiles\fuzzy sphere计算事务',r'E:\CodeXFiles\fuzzy sphere技术学习',r'E:\CodeXFiles\SO5 DQCP fuzzy sphere'],
        local_content_search='antipodal|magnetization|structure.factor|C_V|correlation_function|two.point.correl on csv,json,toml,tsv within analysis/remote_results/dqcp_reproduction/optimization/current project; paper-only matches; some intentionally inaccessible negative-fixture directories excluded',
        remote_bounded='top-level /nfs/work/researcher inventory; Zhou*/zhou*/Tcc* data scan names maxdepth3; correlation/order-parameter filename search maxdepth4 in original SO5 results, GScan small, N11Complete, N12Extended, Tcc_XY_Final, blind_pd, zhou_so5_bench and KK backend; no checkpoints read',
        limitations='No exhaustive search of all remote/home backups; inaccessible local fixture directories not assumed missing data'))
manifest['historical_n6_regression_to_current_wide'] = {
    'common_g':[0.9,0.98], 'maximum_anchor_energy_difference':2.842170943040401e-14,
    'method':'compare saved result tables only; no eigensolve'}
manifest['table_I_required_grid'] = {'N':[5,6,7,8,9,10],
    'g':[0.3,0.7,0.9,1.0,1.5,3.0,10.0], 'required_cells':42,
    'existing_complete_size_rows':[6]}
extension_qa=BASE/'n6_extended_candidates_QA.json'
if extension_qa.exists():
    extension=json.loads(extension_qa.read_text(encoding='utf-8'))
    manifest['authorized_local_extension']={
        'csv':extension['csv_path'],'csv_sha256':extension['csv_sha256'],
        'qa_path':str(extension_qa),'verdict':extension['verdict'],
        'rows':extension['rows'],'source':'existing N6 exported affine matrices',
        'remote_compute':False,'new_fit_or_adaptive_scan':False,
        'identity':'C2,L,energy-rank candidates; reference-g agreement only; no off-reference PH/primary/descendant certification'}
    for gap in manifest['gaps']:
        if gap['target']=='Fig5b,d':
            gap['status']='N6_wide_candidates_available_physical_identity_limited'
            gap['required']='other sizes plus off-reference PH/descendant certification for extracted N6 curl-J rank2 and vector L2 candidates'
        if gap['target']=='Fig7c,d':
            gap['required']='N6 wide C2=9/14 L0 candidate curves now extracted; common multi-N/g grid and independent PH/primary certification still missing'
(BASE/'data_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(counts=counts,downloaded=len(files),sha_verified=True,csv=str(BASE/'existing_zhou_scans_current_normalized.csv')),ensure_ascii=False,indent=2))
