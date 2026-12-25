"""Read-only cluster inventory and local preparation; never submits or restores."""
from pathlib import Path
import base64
import csv
import hashlib
import json
import subprocess

ROOT = Path(__file__).resolve().parent
META = Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\stageB_export_20261021\exportB\half\N11\stageB_meta.json')
REMOTE = r'''
import base64,hashlib,json,os,pathlib
B=pathlib.Path('/nfs/work/researcher')
R=B/'Tcc_XY_Missing_20261017/resource_changes/N11_L4raw_KK3_256c_20261020'
A=pathlib.Path('/archive/researcher/fuzzy_sphere/SO5DQCP/ckpt_le11_20261022')
archive=A/'SO5DQCP_N11_ckpt_20261022.tar.zst'
prefix='Tcc_XY_Missing_20261017/stageB/half/N11/'
members={}
for line in (B/'backup_le11_20261022/manifests/N11.archive.sha256').read_text().splitlines():
 h,p=line.split(None,1);p=p.strip()
 if p.startswith(prefix) and any(p==prefix+s+'/'+f for s in ['segment.ckpt']+['windows/L%d.ckpt'%i for i in range(5)] for f in ['payload.jls','sha256.txt']):members[p]=h
sizes={}
for line in (B/'backup_le11_20261022/logs/N11.pruned.tsv').read_text().splitlines():
 size,p=line.split(None,1)
 if p.startswith(prefix):sizes[p]=int(size)
files={}
for key,p in {
 'producer.jl':R/'xy_half_resume.jl',
 'historical.sbatch':R/'resume_256c.sbatch',
 'historical.log':R/'logs/resume-4887.out',
 'window_import_manifest.toml':R/'window_import_manifest.toml',
 'historical_binding.toml':R/'output/input_binding.toml',
 'historical_stageB_manifest.toml':R/'output/stageB_manifest.toml',
 'run.toml':B/'Tcc_XY_Missing_20261017/inputs/N11/coverage_run.toml',
 'env.sh':B/'Tcc_v0.0.1_20261011/env.sh',
 'edges.jl':B/'Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/edges.jl',
 'calibration_sha.txt':B/'Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N11/kk/calibration.ckpt/sha256.txt',
}.items():
 b=p.read_bytes();assert len(b)<200000
 files[key]={'source':str(p),'sha256':hashlib.sha256(b).hexdigest(),'base64':base64.b64encode(b).decode()}
source=B/'Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src'
hh=hashlib.sha256()
for p in sorted((x for x in source.rglob('*') if x.is_file() and '.git' not in x.parts),key=lambda p:p.relative_to(source).as_posix().encode()):
 b=p.read_bytes();b=b if b'\0' in b else b.replace(b'\r\n',b'\n')
 hh.update(p.relative_to(source).as_posix().encode()+b'\0'+hashlib.sha256(b).hexdigest().encode()+b'\n')
checks=[]
for member in sorted(members):
 p=B/member
 checks.append({'member':member,'live_exists':p.is_file(),'live_path':str(p),'archive_sha256':members[member]})
print(json.dumps({'files':files,'archive':str(archive),'archive_bytes':archive.stat().st_size,
 'archive_sha_record':(A/(archive.name+'.sha256')).read_text().strip(),
 'historical_archive_verification':(A/'N11.VERIFIED').read_text().strip(),
 'archive_members':members,'pruned_payload_bytes':sizes,'live_inputs':checks,
 'tcc_source_tree_sha256':hh.hexdigest()},ensure_ascii=False))
'''

def main():
    command = ['C:/Windows/System32/OpenSSH/ssh.exe','-o','BatchMode=yes','ResearchCluster','python3 -']
    result = subprocess.run(command,input=REMOTE,encoding='utf-8',capture_output=True,check=True)
    record = json.loads(result.stdout)
    snapshots = ROOT/'reference';snapshots.mkdir(parents=True,exist_ok=True)
    for name,entry in record.pop('files').items():
        data=base64.b64decode(entry.pop('base64'))
        assert hashlib.sha256(data).hexdigest()==entry['sha256']
        (snapshots/name).write_bytes(data)
    (ROOT/'cluster_inventory.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
    meta=json.loads(META.read_text(encoding='utf-8-sig'))
    (snapshots/'stageB_meta.json').write_bytes(META.read_bytes())
    cal=meta['kk_modes']['L0']['calibration']
    windows=[];sources=[]
    checkpoint_prefix='Tcc_XY_Missing_20261017/stageB/half/N11/'
    for L in range(5):
        w=meta['windows'][f'L{L}'];n=len(w['energy'])
        sha=record['archive_members'][checkpoint_prefix+f'windows/L{L}.ckpt/payload.jls']
        assert sha==next(e['target_sha'] for e in meta['kk_edges'] if e['lf']==L)
        windows.append(dict(L=L,dim=w['dim'],states=n,sha256=sha,frontier=w['frontier'],
                            payload_bytes=record['pruned_payload_bytes'][checkpoint_prefix+f'windows/L{L}.ckpt'],
                            vector_bytes=8*w['dim']*n,raw_dmax=w['raw_dmax']))
        if L>3:continue
        for i,(energy,c,pseg) in enumerate(zip(w['energy'],w['c2'],w['pseg']),1):
            delta=cal['alpha']*(energy-cal['E0'])
            if round(c) in [15,20] and delta<=6.8+1e-10:
                sources.append(dict(L=L,index=i,C2=round(c),pseg=int(pseg),P=int(pseg)*(-1)**(11+L),
                                    energy=energy,Delta=delta,dim=w['dim'],window_sha256=sha))
    assert len(sources)==7
    spec=dict(profile='N11_C15_C20_targeted_KK_v1_review',N=11,g=0.9753477137817606,
              raw_dmax=6.8,report_delta_max=6.25,source_Lmax=3,target_Lmax=4,
              source_casimirs=[15,20],source_count=7,workers=256,chunk=1,
              slurm_memory_mib=307200,soft_memory_fraction=0.85,
              scientific_code_tree_sha=record['tcc_source_tree_sha256'],
              calibration_sha=(snapshots/'calibration_sha.txt').read_text().strip(),
              segment_sha=record['archive_members'][checkpoint_prefix+'segment.ckpt/payload.jls'],
              E0=cal['E0'],alpha=cal['alpha'],generator_coefficients=cal['coefficients'],
              windows=windows,sources=sources)
    assert spec['scientific_code_tree_sha']=='5da4202f25c0137fc4a98d9849ed3560fc7f104823c5c5f037b59a4a0d675dd6'
    (ROOT/'input_spec.json').write_text(json.dumps(spec,ensure_ascii=False,indent=2),encoding='utf-8')
    def tv(v):
        if isinstance(v,str):return json.dumps(v,ensure_ascii=False)
        if isinstance(v,list):return '['+', '.join(tv(x) for x in v)+']'
        if isinstance(v,bool):return str(v).lower()
        return repr(v)
    lines=[f'{k} = {tv(v)}' for k,v in spec.items() if k not in ['windows','sources']]
    for group in ['windows','sources']:
        for row in spec[group]:
            lines += ['',f'[[{group}]]']+[f'{k} = {tv(v)}' for k,v in row.items()]
    (ROOT/'input_spec.toml').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    with (ROOT/'sources_7.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(sources[0]));writer.writeheader();writer.writerows(sources)
    print(json.dumps({'source_count':len(sources),'archive_bytes':record['archive_bytes'],
                      'windows_live':all(x['live_exists'] for x in record['live_inputs']),
                      'payload_restore_GiB':sum(w['payload_bytes'] for w in windows)/2**30,
                      'code_sha_verified':True},ensure_ascii=False))

if __name__=='__main__':main()
