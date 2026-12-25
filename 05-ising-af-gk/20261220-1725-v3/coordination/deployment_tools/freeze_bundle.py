"""Export explicit Git blobs into separate flat roles; never import role code."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import tarfile

TOOLS = ('freeze_bundle.py', 'prepare_remote.py', 'node_preflight.py', 'render_preflight.py', 'test_deployment_tools.py', 'test_launcher_integration.py', 'test_campaign_infrastructure.py', 'README.md', 'freeze-spec.example.json')

def sha(data):
    return hashlib.sha256(data).hexdigest()

def encoded(value):
    return (json.dumps(value, sort_keys=True, indent=2, allow_nan=False)+'\n').encode()

def blob(repo, commit, path):
    if not re.fullmatch('[0-9a-f]{40}', commit):
        raise ValueError('an explicit full Git commit is required')
    p = PurePosixPath(path)
    if p.is_absolute() or '..' in p.parts or '\\' in path or not p.parts:
        raise ValueError('invalid repository-relative path')
    def git(*args):
        return subprocess.check_output(['git', '-C', str(repo), *args], stderr=subprocess.PIPE)
    if git('rev-parse', '--verify', commit+'^{commit}').decode().strip() != commit:
        raise ValueError('commit resolution changed')
    row = git('ls-tree', commit, '--', path).decode().strip()
    if not row or row.split()[0] not in ('100644', '100755') or row.split('\t', 1)[1] != path:
        raise ValueError('whitelist entry is not one regular Git file')
    return git('cat-file', 'blob', commit+':'+path)

def export_role(section,extensions=('.py',)):
    files, origins = {}, {}
    if not section['files']:
        raise ValueError('empty source whitelist')
    for path in section['files']:
        name = PurePosixPath(path).name
        if name in files or not re.fullmatch(r'[A-Za-z0-9_.-]+', name) or PurePosixPath(name).suffix not in extensions:
            raise ValueError('flat source basename collision or invalid file type')
        files[name] = blob(section['repo'], section['commit'], path)
        origins[name] = dict(commit=section['commit'], path=path)
    return files, origins

def build(spec, output):
    if spec.get('ed_backend',{}).get('freeze_blocked'):
        raise ValueError('mixed-language ED source/runtime interface is not yet reviewed for freeze')
    output = Path(output).absolute()
    archive = output.with_name(output.name+'.tar')
    if output.exists() or archive.exists():
        raise FileExistsError('output directory or archive already exists')
    if set(spec['deployment_resources'])!={'mc','ed','audit','preflight'}:
        raise ValueError('all four resource budgets must be explicitly supplied by frozen PLAN')
    from prepare_remote import validate_resources
    for resource in spec['deployment_resources'].values():validate_resources(resource)
    mc, mco = export_role(spec['mc'])
    ed, edo = export_role(spec['ed'],('.py','.jl','.md'))
    audit, ao = export_role(spec['audit'])
    test_origins={}
    test_files={}
    for role, expected_names in (('mc',{'test_synthetic.py'}),('ed',{'test_sealed.py','test_sector_contract.py','test_formal.py'})):
        files,origins=export_role(spec['synthetic_tests'][role])
        if set(files)!=expected_names:raise ValueError('unexpected synthetic test whitelist')
        test_files.update({'tests/'+role+'/'+name:data for name,data in files.items()})
        test_origins[role]=origins
    if 'supervisor.py' not in mc or any(re.search(r'^(audit|reference|exact|ed)(_|\.)', n, re.I) for n in mc):
        raise ValueError('MC whitelist must include supervisor and exclude reference/audit code')
    if set(ed) != {'sealed.py','formal.py','formal.jl','sector_contract.py','CONTRACT.md'}:
        raise ValueError('formal ED whitelist requires sealed.py, formal.py, formal.jl, sector_contract.py and CONTRACT.md; auxiliary reference.py is excluded')
    ed['supervisor.py'], edo['supervisor.py'] = mc['supervisor.py'], mco['supervisor.py']
    entries = {'mc':spec['mc']['entry'], 'ed':spec['ed']['entry']}
    if entries['mc'] not in mc or entries['mc']=='supervisor.py' or entries['ed']!='sealed.py':
        raise ValueError('invalid role entry')
    ref_mc = blob(spec['mc']['repo'],spec['mc']['commit'],spec['reference']['mc_path'])
    expected_ref = (sha(blob(spec['ed']['repo'],spec['ed']['commit'],spec['reference']['ed_path']))
                    if 'ed_path' in spec['reference'] else spec['reference']['ed_expected_sha256'])
    if sha(ref_mc) != expected_ref:
        raise ValueError('independent committed REFERENCE bytes do not match')
    if ed['CONTRACT.md']!=ref_mc:raise ValueError('formal ED contract asset differs from shared reference')
    plan = blob(spec['mc']['repo'],spec['mc']['commit'],spec['plan_path'])
    payload = {'evidence/REFERENCE.md':ref_mc,'evidence/PLAN.md':plan,
               'evidence/runtime-inventory.json':Path(spec['runtime_inventory']).read_bytes(),
               'evidence/deployment-resources.json':encoded(spec['deployment_resources'])}
    payload.update(test_files)
    if not spec['reviews']:
        raise ValueError('explicit final review reports are required')
    reviews = []
    for index, item in enumerate(spec['reviews']):
        path=Path(item)
        if not re.fullmatch(r'[A-Za-z0-9_.-]+',path.name):
            raise ValueError('review basename must be portable')
        name='evidence/reviews/'+str(index)+'-'+path.name
        payload[name]=path.read_bytes()
        reviews.append({'name':name,'sha256':sha(payload[name])})
    for role, files in (('mc',mc),('ed',ed),('audit',audit)):
        payload.update({role+'/'+name:data for name,data in files.items()})
    for name in TOOLS:
        payload['tools/'+name]=(Path(__file__).parent/name).read_bytes()
    meta = dict(schema='isolated-role-bundle/1', entries=entries,
                origins={'mc':mco,'ed':edo,'audit':ao,'synthetic_tests':test_origins},
                reference_sha256=sha(ref_mc),plan_sha256=sha(plan),reviews=reviews,
                source_commits={role:spec[role]['commit'] for role in ('mc','ed','audit')},
                deployment_resources=spec['deployment_resources'],
                files={name:sha(data) for name,data in sorted(payload.items())})
    payload['bundle.json']=encoded(meta)
    payload['SHA256SUMS']=''.join(sha(data)+'  '+name+'\n' for name,data in sorted(payload.items())).encode()
    output.mkdir(parents=False,exist_ok=False)
    for name,data in payload.items():
        target=output/name
        target.parent.mkdir(parents=True,exist_ok=True)
        with target.open('xb') as handle: handle.write(data)
    with tarfile.open(archive,'x') as tar:
        for path in sorted(output.rglob('*')):
            if path.is_file():
                info=tar.gettarinfo(str(path),arcname=path.relative_to(output).as_posix())
                info.uid=info.gid=0;info.uname=info.gname='';info.mode=0o400
                with path.open('rb') as stream:tar.addfile(info,stream)
    return {'bundle_directory':str(output),'bundle_sha256':sha(payload['bundle.json']),
            'archive':str(archive),'archive_sha256':sha(archive.read_bytes())}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--spec',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    print(json.dumps(build(json.loads(args.spec.read_text('utf8')),args.output),sort_keys=True))

if __name__=='__main__':main()
