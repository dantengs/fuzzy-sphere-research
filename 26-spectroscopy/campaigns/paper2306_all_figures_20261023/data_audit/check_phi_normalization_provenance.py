"""Bounded read-only provenance check. No Julia execution or matrix elements."""
import hashlib,json,pathlib,subprocess,tomllib
BASE=pathlib.Path(__file__).resolve().parent
DEST=BASE/'phi_normalization_provenance'
DEST.mkdir(exist_ok=True)
SSH=r'C:\Windows\System32\OpenSSH\ssh.exe'
SCP=r'C:\Windows\System32\OpenSSH\scp.exe'
prefix=['-o','BatchMode=yes','-o','ConnectTimeout=12']
ROOT='/nfs/work/researcher/Tcc_v0.0.1_20261011'
CODE=ROOT+'/code_v027/v027/Tcc_v0.0.1'
FZ='/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/FuzzifiED.jl'
paths={
    'edges.jl':CODE+'/src/edges.jl','ope3.jl':CODE+'/src/ope3.jl',
    'sphere_obs.jl':FZ+'/src/models/sphere_obs.jl',
    'ang_modes.jl':FZ+'/src/models/ang_modes.jl',
    'couple_decomp.jl':FZ+'/src/so3lver/core/couple_decomp.jl',
    'env.sh':ROOT+'/env.sh',
    'FuzzifiED_Manifest.toml':'/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/env/Manifest.toml',
    'N6_all.sbatch':ROOT+'/review/n59L4_20261016/N6_all.sbatch',
    'N11_L4_v027.sbatch':ROOT+'/review/ope3_20261012/N11_L4_v027.sbatch'}
digest=subprocess.check_output([SSH,*prefix,'ResearchCluster','sha256sum '+' '.join(paths.values())],text=True,encoding='utf-8')
(DEST/'remote_sha256.txt').write_text(digest,encoding='utf-8')
expected={s.split(None,1)[1]:s.split(None,1)[0] for s in digest.splitlines()}
files=[]
for local,remote in paths.items():
    p=DEST/local
    subprocess.run([SCP,*prefix,'ResearchCluster:'+remote,str(p)],check=True,capture_output=True)
    actual=hashlib.sha256(p.read_bytes()).hexdigest()
    assert actual==expected[remote]
    files.append(dict(local=str(p),remote=remote,sha256=actual,remote_sha256_matches=True))
OPT=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化')
archive=OPT/'analysis'/'Nle10_corrected_release_20261019'/'inputs'/'provenance'/'live_provenance_20261019.json'
old=json.loads(archive.read_text(encoding='utf-8'))
historical=[]
for name in ['edges.jl','ope3.jl']:
    remote=paths[name]
    match=expected[remote]==old['files'][remote]['sha256']
    assert match
    historical.append(dict(file=name,current_equals_20261019_receipt=True,sha256=expected[remote]))
physics=OPT/'analysis'/'blind_pd_pipeline'/'inputs'/'physics_Nle11_20261023'
sources={line.split('\t')[0]:line.split('\t')[1] for line in (physics/'SOURCES.tsv').read_text(encoding='utf-8').splitlines()}
results=[]
for N in range(5,12):
    p=physics/f'N{N}'/'ope3.toml'; blob=p.read_bytes()
    assert hashlib.sha256(blob).hexdigest()==sources[f'N{N}/ope3.toml']
    d=tomllib.loads(blob.decode('utf-8'))
    results.append(dict(N=N,g=d['g'],phi_normalization=d['phi_normalization'],
        code_tree=d['code_tree'],git_commit=d['git_commit'],tcc_version=d['tcc_version'],
        source=str(p),sha256=hashlib.sha256(blob).hexdigest(),source_manifest_matches=True))
assert len(set(r['code_tree'] for r in results))==1
vendor=OPT/'tile_segment_n11'/'vendor'/'FuzzifiED.jl'/'src'
vendor_match={name:hashlib.sha256((vendor/rel).read_bytes()).hexdigest()==expected[paths[name]]
    for name,rel in [('sphere_obs.jl','models/sphere_obs.jl'),('ang_modes.jl','models/ang_modes.jl'),('couple_decomp.jl','so3lver/core/couple_decomp.jl')]}
receipt=dict(schema='phi-normalization-bounded-provenance-v1',
    verdict='ACTUAL_TCC_OPERATOR_CHAIN_VERIFIED_BUT_FROZEN_RUNTIME_PACKAGE_CONTENT_NOT_CERTIFIED',
    conversion_certified=False,files=files,historical_code_receipt=str(archive),
    historical_tcc_source_matches=historical,production_ope_inputs=results,
    current_package_files_match_local_vendor=vendor_match,
    verified_chain=[
        'N5-11 production ope3.toml files match frozen SOURCES.tsv and all identify Tcc v0.2.7 commit 232da369 code_tree 5f4185f1...',
        'Production ope3.jl builds g0 through ope3_terms(N,:gamma2,0), then gamma2_terms(N,0); phi_normalization=abs(g0[iphi,ivac])',
        'gamma2_terms uses two-segment difference of AngModes(GetDensityObs(N,2,I;norm_r2=N)), rank zero',
        'Stored actual N6/N11 sbatch scripts source env.sh and project Zhou_v005 env; its Manifest path points to FuzzifiED.jl v2.0.1',
        'Current sphere_obs GetIntegral multiplies O00 by N*sqrt(4*pi); AngModes preserves get_comp; current files match local historical vendor copies'],
    missing_evidence=[
        'Production ope3.toml and its edge cache identity do not record the loaded FuzzifiED content digest/path',
        'env.sh + package Manifest prove configured path, not immutable bytes loaded by each historical OPE-producing process',
        'N11 rank0 gamma2 edge was reused by later v027 run; last-run metadata alone does not certify package bytes at original edge creation',
        'An earlier v0115 source-gate expected package hash exists, but this bounded check did not establish its binding to all N5-11 OPE3 producer processes'],
    conditional_formula='If the historical producer loaded the checked package implementation, Q=N*sqrt(4*pi)*Gamma2_00 and |<phi|Q/N|0>|=sqrt(4*pi)*phi_normalization',
    decision='Do not label the conversion certified from these receipts; the seven stored Zphi points may be shown under their original Gamma2_00 normalization, with tuned-g scope explicit',
    matrix_element_recomputation=False)
(BASE/'phi_normalization_provenance.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'verdict':receipt['verdict'],'files_sha_verified':len(files),'production_results_checked':len(results),'conversion_certified':False},indent=2))
