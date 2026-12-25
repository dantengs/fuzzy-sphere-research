"""Rebuild the corrected N5–10 spectrum and full-Q three-point release."""
from pathlib import Path
import argparse,datetime,hashlib,json,os,shutil,subprocess,sys,time,zipfile

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'code'))
from spectrum import build_spectrum
from ope import build_ope,clean
from descendant_responses import build_responses
from family_diagnostics import build_family_diagnostics
from kk_classification import build_candidates
from kk_candidate_fits import build_candidate_fits
from legacy_reprocessing import process_legacy
from assemble_results import assemble
from presentation import views,report
from verify_release import verify

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def dump(p,d):Path(p).write_text(json.dumps(clean(d),ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def verify_inputs(paths,cfg):
    records=[];seen=set()
    for role,p in paths.items():
        source=p.parent if role=='cg' else p
        files=[source] if source.is_file() else source.rglob('*')
        for f in files:
            if not f.is_file() or f.resolve() in seen:continue
            seen.add(f.resolve())
            records.append(dict(role=role,path=str(f.resolve()),sha256=sha(f),bytes=f.stat().st_size))
    for n in cfg['sizes']:
        for kind in ('fullQ','half'):
            folder=paths[kind]/f'N{n}';check=json.loads((folder/'validation.json').read_text(encoding='utf-8'))
            if check['status']!='ALL_PASS' or check['sha256']!=sha(folder/'xy_blocks_raw.csv'):raise ValueError(f'Invalid {kind} N{n} source')
        if not (paths['cached_raw_targets']/f'N{n}'/'export_manifest.toml').is_file():raise ValueError(f'Missing raw target binding N{n}')
    if not (paths['cg'].parent/'signed_cg_certificates.json').is_file():raise ValueError('Missing signed CG certificate')
    if not (paths['historical_reference']/'affected_reference.csv').is_file():raise ValueError('Missing affected-channel reference')
    return records

def run_tests(out):
    env={**os.environ,'PYTHONIOENCODING':'utf-8'}
    p=subprocess.run([sys.executable,'-m','unittest','discover','-s',str(ROOT/'tests'),'-p','test_*.py','-v'],capture_output=True,text=True,encoding='utf-8',env=env)
    (out/'test_output.txt').write_text(p.stdout+p.stderr,encoding='utf-8')
    if p.returncode:raise RuntimeError('Required correction fixtures failed; see test_output.txt')
    sources={str(f.relative_to(ROOT)):sha(f) for f in [*ROOT.glob('*.py'),*(ROOT/'code').glob('*.py'),*(ROOT/'tests').glob('*.py')]}
    dump(out/'tool_test_receipt.json',dict(status='PASS',runtime=sys.version,executable=sys.executable,code_sha256=sources))
    return sources

def validate_no_mutation(inputs,sources):
    for r in inputs:
        if sha(r['path'])!=r['sha256']:raise ValueError('Input changed during processing: '+r['path'])
    for rel,digest in sources.items():
        if sha(ROOT/rel)!=digest:raise ValueError('Tested source changed during processing: '+rel)

def make_archive(archive,out,cfg,paths):
    archive=Path(archive).resolve();archive.parent.mkdir(parents=True,exist_ok=True);mapping={}
    def add(base,label):
        for p in base.rglob('*'):
            if not p.is_file() or '__pycache__' in p.parts or p.suffix=='.pyc':continue
            if p.name in ('package_receipt.json',):continue
            name=label+'/'+p.relative_to(base).as_posix()
            if name in mapping and sha(mapping[name])!=sha(p):raise ValueError('Conflicting portable member: '+name)
            mapping[name]=p
    for folder in ('code','tests','review','audit_inputs'):add(ROOT/folder,folder)
    add(out,'results/current')
    portable=dict(cfg);portable['inputs']={}
    for key,p in paths.items():
        source=p.parent if p.is_file() else p;add(source,'inputs/'+key)
        portable['inputs'][key]='inputs/'+key+('/'+p.name if p.is_file() else '')
    for name in ('run_analysis.py','run.ps1','README.md','requirements.txt','SPEC_CORRECTION_v1.md'):
        if (ROOT/name).is_file():mapping[name]=ROOT/name
    config_bytes=(json.dumps(portable,ensure_ascii=False,indent=2)+'\n').encode('utf-8')
    hashes={name:sha(p) for name,p in sorted(mapping.items())};hashes['config.json']=hashlib.sha256(config_bytes).hexdigest()
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,p in sorted(mapping.items()):z.write(p,'N5_N10_corrected/'+name)
        z.writestr('N5_N10_corrected/config.json',config_bytes)
        z.writestr('N5_N10_corrected/PACKAGE_SHA256.json',json.dumps(hashes,ensure_ascii=False,indent=2))
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None:raise ValueError('ZIP CRC failed')
        for name,digest in hashes.items():
            if hashlib.sha256(z.read('N5_N10_corrected/'+name)).hexdigest()!=digest:raise ValueError('ZIP digest failed: '+name)
    return dict(path=str(archive),sha256=sha(archive),bytes=archive.stat().st_size,members=len(hashes)+1,all_member_digests_verified=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--config',type=Path,default=ROOT/'config.json')
    ap.add_argument('--out',type=Path,default=ROOT/'results'/datetime.datetime.now().strftime('run_%Y%m%d_%H%M%S'))
    ap.add_argument('--workbook',action='store_true');ap.add_argument('--archive',type=Path);ap.add_argument('--node',type=Path)
    args=ap.parse_args();cfg=json.loads(args.config.read_text(encoding='utf-8'));base=args.config.resolve().parent
    if cfg.get('global_odd_tensor_physical_certified',False):raise ValueError('Correction policy does not permit global odd-T certification')
    paths={k:(base/v).resolve() for k,v in cfg['inputs'].items()};out=args.out.resolve()
    if out.exists() and any(out.iterdir()):raise FileExistsError('Use a new empty output directory')
    out.mkdir(parents=True,exist_ok=True);t0=time.time();sources=run_tests(out);inputs=verify_inputs(paths,cfg)
    dump(out/'input_manifest.json',inputs)
    print('SPECTRUM',flush=True)
    s=build_spectrum(paths['physics'],paths['paper'],out/'spectrum',ns=tuple(cfg['sizes']),fit_ns=tuple(cfg['main_sizes']),reference_windows=cfg['window_sizes'],
        spectrum_delta_max=cfg['spectrum_delta_max'],paper_reference_max=cfg['paper_reference_max'],stability_width=cfg['stability_width'],kk_threshold=cfg['kk_threshold'],max_L=cfg['max_L'])
    print('KK_CANDIDATES',flush=True)
    k=build_candidates(paths['kk_diagnostics'],out/'spectrum',out/'kk_candidates',{**cfg,'calibration_root':paths['physics'],'delta_max':cfg['spectrum_delta_max']})
    kf=build_candidate_fits(out/'kk_candidates',out/'spectrum',out/'kk_candidates/projected_fits',cfg)
    print('FULLQ_OPE',flush=True)
    o=build_ope(paths['physics'],paths['fullQ'],paths['half'],paths['cg'],out/'spectrum/kk_to_spectrum.csv',out/'ope',{**cfg,'spectrum_all_file':str(out/'spectrum/spectra_all.csv')})
    d=build_responses(paths['physics'],paths['fullQ'],paths['cached_raw_targets'],paths['cg'],out/'spectrum',out/'descendant_responses',cfg)
    f=build_family_diagnostics(out/'spectrum',out/'family_diagnostics',cfg)
    print('HISTORICAL_97',flush=True)
    h=process_legacy(out,paths['historical_reference'],cfg);assembled=assemble(out,cfg)
    summary=dict(release='corrected_v3',package_root=str(ROOT),config_base=str(base),snapshot_date=cfg['snapshot_date'],config=cfg,
        spectrum=s,kk_candidates=k,kk_candidate_fits=kf,ope=o,descendant_responses=d,family_diagnostics=f,historical_97=h,assembled=assembled,seconds=time.time()-t0)
    dump(out/'summary.json',summary);report(out,cfg,summary);dump(out/'workbook_views.json',views(out,cfg,summary))
    verify(out);validate_no_mutation(inputs,sources)
    if args.workbook:
        node=args.node or Path.home()/'.cache/codex-runtimes/codex-primary-runtime/dependencies/node/bin/node.exe'
        if not Path(node).is_file():node=shutil.which('node')
        if not node:raise ValueError('Node required for workbook; omit --workbook for CSV-only update')
        subprocess.run([str(node),str(ROOT/'code/build_workbook.mjs'),str(out/'workbook_views.json'),str(out/'N5_N10_修正版谱与OPE总表.xlsx'),str(out/'previews')],check=True)
    package=make_archive(args.archive,out,cfg,paths) if args.archive else None
    if package:dump(out/'package_receipt.json',package)
    print(json.dumps(dict(status='COMPLETE',output=str(out),package=package),ensure_ascii=False),flush=True)

if __name__=='__main__':main()
