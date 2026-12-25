"""Read-only remote stat/metadata inventory. Never loads full large eig payloads."""
import csv,json,pathlib,subprocess,textwrap
BASE=pathlib.Path(__file__).resolve().parent
INPUT=BASE.parents[1]/'paper2306_all_figures_20261023'/'tuning_details'/'all_saved_tuning_F.csv'
points=list(csv.DictReader(INPUT.open(encoding='utf-8-sig')))
REMOTE=textwrap.dedent(r'''
import pathlib,os,json,struct,tomllib,hashlib,subprocess,csv,io,datetime
P=pathlib.Path
ROOT=P('/nfs/work/researcher/Tcc_v0.0.1_20261011')
JULIA='/cluster/releases/current/software/julia/1.11.7/bin/julia'
def stat(p):
    p=P(p); out={'path':str(p),'exists':p.exists(),'is_symlink':p.is_symlink()}
    if p.exists():
        s=p.stat(); out.update(bytes=s.st_size,mtime_ns=s.st_mtime_ns,is_file=p.is_file(),is_dir=p.is_dir())
    return out
def small(p,limit=2_000_000):
    p=P(p)
    if not p.is_file() or p.stat().st_size>limit:return None
    return p.read_text()
def ck(p):
    p=P(p); r={'directory':stat(p),'payload':stat(p/'payload.jls'),'index':stat(p/'index.jls'),
        'recorded_payload_sha256':(small(p/'sha256.txt') or '').strip()}
    if r['payload'].get('bytes',999999999)<1_000_000:
        r['actual_small_payload_sha256']=hashlib.sha256((p/'payload.jls').read_bytes()).hexdigest()
        r['small_payload_sha_matches']=r['actual_small_payload_sha256']==r['recorded_payload_sha256']
    return r
def toml(p):
    s=small(p)
    return tomllib.loads(s) if s else None
def bits(g):return format(struct.unpack('>Q',struct.pack('>d',g))[0],'064b')
def readtiny(p):
    p=P(p)
    if not p.is_file() or p.stat().st_size>65536:return {'not_loaded':'absent_or_larger_than_64KiB'}
    # Serialization and TOML only, no FuzzifiED load. Tiny primitive metadata.
    script='using Serialization,TOML; clean(x::NamedTuple)=Dict(string(k)=>clean(v) for (k,v) in pairs(x)); clean(x::Tuple)=[clean(y) for y in x]; clean(x::AbstractArray)=[clean(y) for y in x]; clean(x::AbstractDict)=Dict(string(k)=>clean(v) for (k,v) in x); clean(x::Union{AbstractString,Int64,Float64,Bool})=x; clean(x)=string(x); x=open(deserialize,ARGS[1]); TOML.print(stdout,Dict("fields"=>clean(x)))'
    q=subprocess.run([JULIA,'--startup-file=no','--history-file=no','-e',script,str(p)],capture_output=True,text=True,timeout=30)
    if q.returncode:return {'load_error':q.stderr[:1200]}
    try:return tomllib.loads(q.stdout)
    except Exception:return {'parse_error':q.stdout[:1200]}
final_roots={n:ROOT/'results'/'supp_v027_20261016'/f'N{n}' for n in range(5,11)}
final_roots[11]=ROOT/'results'/'supp_v0116_20261012'/'N11'
final_roots[12]=P('/nfs/work/researcher/Zhou005_N12Gstar_20261008/checkpoints/k24_pair00')
finals={}
for n,r in final_roots.items():
    m=toml(r/'manifest.toml')
    sp=small(r/'spectrum.tsv')
    rows=list(csv.DictReader(io.StringIO(sp),delimiter='\t')) if sp else []
    l0=[x for x in rows if int(x.get('L','-1'))==0 and int(x.get('sA','-1'))==0 and int(x.get('sB','-1'))==0]
    targets={}
    for label,c in [('ground',0),('phi',2)]:
        q=[(i+1,x) for i,x in enumerate(l0) if abs(float(x['C2'])-c)<1e-5]
        if q:
            i,x=min(q,key=lambda v:float(v[1]['energy'])); targets[label]={'expected_energy_order_column':i,'spectrum_row':x}
    block=r/'blocks'/'s0_s0_L0'
    f={'N':n,'root':str(r),'root_stat':stat(r),'manifest':m,
       'basis':ck(r/'segment_spaces.ckpt'),'segment_split_stat':stat(r/'segment_split'),
       'eig':ck(block/'eig.ckpt'),'result':ck(block/'result.ckpt'),
       'result_h':ck(block/'result_h.ckpt'),'target_L0':ck(r/'targets'/'s0_s0_L0.ckpt'),
       'L0_spectrum_state_count':len(l0),'L0_targets':targets}
    if n==12:
        f['eig_index_metadata']=readtiny(block/'eig.ckpt'/'index.jls')
        f['result_h_metadata']=readtiny(block/'result_h.ckpt'/'payload.jls')
        f['selected_g_receipt']=json.loads(small('/nfs/work/researcher/Zhou005_N12Gstar_20261008/inputs/selected_g.json'))
    if n<=9 and f['eig']['payload']['exists']:
        f['vector_shape_expected_from_source']=[sum({int(x['X']):int(x['sector_dim']) for x in l0}.values()),len(l0)]
    if n==11:
        split=r/'segment_split'; f['segment_split_files']=[stat(p) for p in sorted(split.glob('*/*')) if p.name in ['payload.jls','sha256.txt']]
    finals[n]=f
old11=P('/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/checkpoints/n11_g0p9437_k32')
old11data={'root':str(old11),'basis':ck(old11/'segment_spaces.ckpt'),
    'eig':ck(old11/'blocks/s0_s0_L0/eig.ckpt'),
    'index_metadata':readtiny(old11/'blocks/s0_s0_L0/eig.ckpt/index.jls'),
    'result_metadata':readtiny(old11/'blocks/s0_s0_L0/result_h.ckpt/payload.jls')}
N12ROOT=P('/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/N12_scan')
n12json=[json.loads(p.read_text())|{'json_path':str(p)} for p in sorted((N12ROOT/'points').glob('*.json'))]
identity12=toml(N12ROOT/'cache/00/identity.toml')
rows=[]
for inp in POINTS:
    n=int(inp['N']);g=float(inp['g']); row={'N':n,'g':g,'input_source':inp['source'],'is_final_selected':abs(g-float(inp['selected_g']))<1e-13}
    if n<=10:
        tr=ROOT/'results'/('cov_v0114' if n<=9 else 'hiscalar_3334')/f'N{n}'
        td=tr/'tune/points'/bits(g)
        revisions=[x for x in sorted(td.glob('*')) if x.is_dir()]
        row.update(tuning_root=str(tr),tuning_basis=ck(tr/'segment_spaces.ckpt'),tuning_manifest=toml(tr/'manifest.toml'),
            point_bitstring=bits(g),tuning_directory=stat(td),
            ground_caches=[ck(p/'ground.ckpt') for p in revisions],
            explicit_phi_caches=[ck(p/'phi.ckpt') for p in revisions],
            tuning_save_scope='source saves chosen ground,current,stress vector only; full energies/C2 do not imply full-window vectors')
    elif n==11:
        src=P('/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/checkpoints')
        cached=[]
        for base in ['g_scan_points','g_overlap_points']:
            cached += [stat(p) for p in (src/base).glob('*/g_'+bits(g)+'.toml')]
        row.update(point_bitstring=bits(g),summary_caches=cached,
            tuning_save_scope='historical source explicitly does not checkpoint eigenvectors; TOML summary only',
            old9437_fixed_run=old11data if abs(g-.9437)<1e-13 else None)
    else:
        selected=[p for p in n12json if abs(p['g']-g)<1e-13]
        gr=[]
        for d in selected:
            target=d['targets']['ground'];p=P(target['checkpoint_path'])
            vt=toml(p/'vector.toml');v=stat(p/'vector.f64')
            gr.append(dict(point_json=d['json_path'],g=d['g'],solver=d['solver'],revision=d['revision'],
                checkpoint=ck(p),vector=v,vector_metadata=vt,ground_stats={k:target[k] for k in ['energy','c2','vector_dimension','selected_index','absolute_h_residual','absolute_c2_residual'] if k in target},
                byte_count_matches_shape=bool(vt and v['exists'] and v['bytes']==8*vt['dimension']),
                basis_identity=identity12['physics']['basis_sha']))
        row.update(ground_caches=gr,cache_identity=identity12,
            explicit_phi_caches=[],tuning_save_scope='selected vector only; worker roles 00/01 provide ground/current/stress, not phi')
    if row['is_final_selected']:
        row['final_production']=finals[n]
    rows.append(row)
cleanup=[]
for base in [ROOT/'review/cleanup_20261014',ROOT/'review/cleanup',ROOT/'review/cleanup_20261013']:
    for p in base.glob('*'):
        if p.is_file():cleanup.append(stat(p))
print(json.dumps({'checked_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),
    'hostname':os.uname().nodename,'points':rows,'final_production':finals,'old_N11_9437':old11data,
    'cleanup_receipt_inventory':cleanup,'large_payload_deserialization':False,
    'large_payload_sha_streaming':False,'tiny_metadata_maxbytes':65536},default=str))
''')
remote='POINTS='+repr([dict(r) for r in points])+'\n'+REMOTE
ssh=r'C:\Windows\System32\OpenSSH\ssh.exe'
p=subprocess.run([ssh,'-o','BatchMode=yes','-o','ConnectTimeout=12','ResearchCluster','/cluster/releases/current/software/python/3.13.15/bin/python3 -'],input=remote,text=True,encoding='utf-8',capture_output=True,timeout=180)
(BASE/'remote_inventory_stderr.txt').write_text(p.stderr,encoding='utf-8')
if p.returncode:raise RuntimeError(p.stderr)
d=json.loads(p.stdout)
(BASE/'REMOTE_VECTOR_RAW_INVENTORY.json').write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'points':len(d['points']),'host':d['hostname'],'final_payload_present':{n:x['eig']['payload']['exists'] for n,x in d['final_production'].items()},'cleanup_files':d['cleanup_receipt_inventory']},indent=2))
