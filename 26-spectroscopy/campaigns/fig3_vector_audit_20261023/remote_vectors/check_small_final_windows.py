import json,pathlib,subprocess,textwrap
BASE=pathlib.Path(__file__).resolve().parent
remote=textwrap.dedent(r'''
import pathlib,subprocess,tomllib,json,csv,io,hashlib,tarfile
P=pathlib.Path;R=P('/nfs/work/researcher/Tcc_v0.0.1_20261011')
def stat(p):
 p=P(p);r={'path':str(p),'exists':p.exists()}
 if p.exists():r['bytes']=p.stat().st_size
 return r
def receipt(p):
 p=P(p);r=stat(p/'payload.jls');r['recorded_sha256']=(p/'sha256.txt').read_text().strip() if (p/'sha256.txt').exists() else ''
 return r
script='using Serialization,TOML,SHA,LinearAlgebra; clean(x::NamedTuple)=Dict(string(k)=>clean(v) for(k,v) in pairs(x)); clean(x::Tuple)=[clean(y) for y in x]; clean(x::AbstractArray)=[clean(y) for y in x]; clean(x::AbstractDict)=Dict(string(k)=>clean(v) for(k,v) in x); clean(x::Union{AbstractString,Int64,Float64,Bool})=x; clean(x)=string(x); p=ARGS[1]; filesize(p)<8_000_000 || error("size cap"); x=open(deserialize,p); v=x.vectors; z=Dict{String,Any}("path"=>p,"shape"=>collect(size(v)),"fields"=>string(propertynames(x)),"energies"=>x.energy,"max_column_norm_error"=>maximum(abs.(sqrt.(sum(abs2,v;dims=1)).-1))); for k in [:N,:g,:dim,:basis_sha,:parity,:producer,:meta]; hasproperty(x,k)&&(z[string(k)]=clean(getproperty(x,k))); end; z["first_two_column_shas"]=[bytes2hex(sha256(reinterpret(UInt8,v[:,i]))) for i in 1:2]; z["first_two_column_norms"]=[norm(v[:,i]) for i in 1:2]; hasproperty(x,:colsha)&&(z["first_two_saved_column_shas"]=x.colsha[1:2]); TOML.print(stdout,Dict("record"=>z))'
records=[]
for n in range(5,9):
 root=R/'results/supp_v027_20261016'/f'N{n}';p=root/'blocks/s0_s0_L0/eig.ckpt/payload.jls'
 q=subprocess.run(['/cluster/releases/current/software/julia/1.11.7/bin/julia','--startup-file=no','--history-file=no','-e',script,str(p)],capture_output=True,text=True,timeout=30)
 records.append(tomllib.loads(q.stdout)['record'] if q.returncode==0 else {'path':str(p),'error':q.stderr[:1200]})
small_alts=[]
for root in [P('/nfs/work/researcher/ZhouOPE_v003_20260924/checkpoints/n6'),P('/nfs/work/researcher/Zhou004_CPU_AB_20261005/inputs/N8')]:
 p=root/'blocks/s0_s0_L0/eig.ckpt/payload.jls'
 q=subprocess.run(['/cluster/releases/current/software/julia/1.11.7/bin/julia','--startup-file=no','--history-file=no','-e',script,str(p)],capture_output=True,text=True,timeout=30)
 row=tomllib.loads(q.stdout)['record'] if q.returncode==0 else {'path':str(p),'error':q.stderr[:1200]}
 row['basis']=receipt(root/'segment_spaces.ckpt');small_alts.append(row)
n12=[]
for suffix in ['supp_v0116_20261012/N12','supp_v0116_20261012/N12_kkext','cross35p_N12']:
 root=R/'results'/suffix
 if not (root/'manifest.toml').is_file():
  n12.append({'root':str(root),'eig':receipt(root/'blocks/s0_s0_L0/eig.ckpt'),'missing_metadata':'manifest.toml absent','vector_shape_expected_from_source':None});continue
 m=tomllib.loads((root/'manifest.toml').read_text())
 if not (root/'spectrum.tsv').is_file():
  n12.append({'root':str(root),'manifest':m,'eig':receipt(root/'blocks/s0_s0_L0/eig.ckpt'),'missing_metadata':'spectrum.tsv absent','vector_shape_expected_from_source':None});continue
 rows=list(csv.DictReader(io.StringIO((root/'spectrum.tsv').read_text()),delimiter='\t'))
 low=[x for x in rows if int(x['sA'])==0 and int(x['sB'])==0 and int(x['L'])==0]
 split=root/'segment_split'; bases={p.name:receipt(p) for p in split.glob('*') if p.is_dir()}
 target={}
 for label,c in [('ground',0),('phi',2)]:
  matches=[(i+1,x) for i,x in enumerate(low) if abs(float(x['C2'])-c)<1e-5]
  if matches:
   i,row=min(matches,key=lambda z:float(z[1]['energy']));target[label]={'expected_energy_order_column':i,'row':row}
 n12.append({'root':str(root),'manifest':m,'eig':receipt(root/'blocks/s0_s0_L0/eig.ckpt'),
  'result':receipt(root/'blocks/s0_s0_L0/result.ckpt'),'split_basis':bases,'targets':target,
  'vector_shape_expected_from_source':[sum({int(x['X']):int(x['sector_dim']) for x in low}.values()),len(low)],
  'full_payload_loaded':False})
archives=[]
for p in (R/'xfer').glob('*.tgz'):
 if p.stat().st_size<=3_000_000:
  try:
   with tarfile.open(p) as t:
    found=[{'name':m.name,'bytes':m.size} for m in t.getmembers() if m.isfile() and (m.name.endswith('.jls') or m.name.endswith('.f64'))]
   archives.append({'archive':str(p),'vector_like_member_matches':found,'listing_only':True})
  except Exception as e:archives.append({'archive':str(p),'error':str(e)})
print(json.dumps({'small_final_windows':records,'small_alternate_windows':small_alts,'N12_surviving_final_windows':n12,'archive_metadata_listings':archives}))
''')
p=subprocess.run([r'C:\Windows\System32\OpenSSH\ssh.exe','-o','BatchMode=yes','-o','ConnectTimeout=12','ResearchCluster','/cluster/releases/current/software/python/3.13.15/bin/python3 -'],input=remote,capture_output=True,text=True,encoding='utf-8',timeout=180)
if p.returncode:raise RuntimeError(p.stderr)
d=json.loads(p.stdout);(BASE/'FINAL_WINDOW_VALIDATION.json').write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'small_final_windows':[(x.get('N'),x.get('shape'),x.get('max_column_norm_error'),x.get('error')) for x in d['small_final_windows']],
 'small_alternates':[(x.get('meta'),x.get('shape')) for x in d['small_alternate_windows']],
 'N12_shapes':[(x['root'],x['vector_shape_expected_from_source']) for x in d['N12_surviving_final_windows']],
 'archive_vectors':[(x['archive'],x.get('vector_like_member_matches')) for x in d['archive_metadata_listings']]},indent=2))
