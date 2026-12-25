"""Post-lock only. Run inside private Slurm capture. No worker imports."""
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import socket
import sys
import tarfile
import time
import traceback

OPS = Path('/nfs/work/researcher/ising_af_gk_20261220_ops')
RUN = Path('/nfs/work/researcher/ising_af_gk_20261220_run_v1')
ROOT = OPS/'custodian-v1'
OUT = ROOT/'once'
B = OPS/'frozen-v1'
PY = str(OPS/'runtime/bin/python')
NODE = 'epyc7j13-256-0'
IMAGE = '585e52384951e543b9ea13df5fea1285d8bdface06662e61072fe38b8b5cb53e'
JOBS = {'ed':'32017', 'mc':'32018'}
REG = 'ad17af252175607c8eb619f1809a8db9e31003dabe08a26368198c8a36d24a82'
PF = '4decd7d0c3cd9810108eb08ab5032ca42854b51bb11dd426760bd398b8dfeeba'
FLAGS = ('reviewed','attempts_reconciled','authorized','independent','origins_verified')


def need(ok, why):
    if not ok:
        raise ValueError(why)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def unique(pairs):
    obj = dict(pairs)
    need(len(obj)==len(pairs), 'duplicate field')
    return obj


def parse(data):
    obj = json.loads(data.decode('utf8'), object_pairs_hook=unique)
    json.dumps(obj, allow_nan=False)
    return obj


def checked(path, digest):
    need(path.is_file() and not path.is_symlink(), 'missing or linked evidence')
    data = path.read_bytes()
    need(sha(data)==digest, 'digest '+path.name)
    return data


def write(path, data):
    with path.open('xb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    fd = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def record(name, obj):
    write(OUT/name, json.dumps(obj, sort_keys=True, allow_nan=False).encode())


def secret(path):
    need(path.is_file() and not path.is_symlink() and path.stat().st_uid==os.getuid()
         and not path.stat().st_mode & 0o077, 'key permissions')
    data = path.read_bytes()
    need(len(data)==44, 'key framing')
    return data


def scheduler(raw, role, job):
    def field(k):
        found = re.findall(rb'(?:^|\s)'+k.encode()+rb'=([^\s]+)', raw)
        need(len(found)==1, 'scheduler '+k)
        return found[0].decode()
    expected = dict(JobId=job, Requeue='0', Restarts='0', NodeList=NODE,
                    Command=str(RUN/'scripts'/(role+'.sbatch')),
                    StdOut=str(RUN/'private'/role/(job+'.stdout')),
                    StdErr=str(RUN/'private'/role/(job+'.stderr')))
    need(all(field(k)==v for k,v in expected.items()), 'scheduler identity')
    state = field('JobState')
    need(state in 'COMPLETED FAILED CANCELLED TIMEOUT NODE_FAIL OUT_OF_MEMORY PREEMPTED BOOT_FAIL DEADLINE REVOKED'.split(), 'nonterminal')
    need(field('Partition')=='normal' and field('CPUs/Task')=='1' and field('NumTasks')=='1'
         and field('TimeLimit')==('12:00:00' if role=='mc' else '01:00:00')
         and ('mem='+('4G' if role=='mc' else '2G')) in field('ReqTRES').split(','),'scheduler budget')
    return dict(job=job,state=state,exit_code=field('ExitCode'))


def scheduler_observation(lock, ref):
    """Validate capture provenance against independent authorization, not self-claims."""
    fields = ('capture_revision','scheduler_observation_mode','scheduler_record_source')
    if not any(k in lock for k in fields):
        revision, mode, source = 'legacy-v1', 'live', None
    else:
        need(all(k in lock for k in fields) and lock['capture_revision']=='capture-lock/2',
             'unknown capture revision')
        revision = lock['capture_revision']
        mode, source = lock['scheduler_observation_mode'], lock['scheduler_record_source']
        need(mode in ('live','archived'), 'unknown scheduler observation mode')
    expected = ref.get('scheduler_sha256')
    if mode=='live':
        need(source is None and expected is None, 'live lock claims archived scheduler source')
    else:
        need(isinstance(source,dict) and set(source)=={
            'registered_path','registered_sha256','origin','scope'}, 'archived source schema')
        need(isinstance(expected,str) and re.fullmatch('[0-9a-f]{64}',expected) is not None,
             'independent scheduler registration required')
        need(source['registered_sha256']==expected==lock['scheduler_initial_sha256']
             ==lock['scheduler_final_sha256'], 'archived scheduler registration mismatch')
        need(isinstance(source['registered_path'],str) and PurePosixPath(source['registered_path']).is_absolute()
             and '..' not in PurePosixPath(source['registered_path']).parts
             and isinstance(source['origin'],str) and source['origin']
             and source['scope']=='independently registered archived terminal observation; no current scheduler state assertion',
             'archived observation scope')
    return dict(capture_revision=revision, scheduler_observation_mode=mode,
                scheduler_record_source=source, authorization_scheduler_sha256=expected)


def archive(role, ref, reg, bundle):
    job = JOBS[role]
    folder = Path(ref['path'])
    need(folder.is_absolute() and folder.resolve()==folder, 'lock path')
    lock = parse(checked(folder/'LOCK.json', ref['sha256']))
    observation = scheduler_observation(lock, ref)
    manifest = reg[role+'_manifest']
    need(all(lock[k]==v for k,v in {
        'schema':'opaque-role-lock/1','role':role,'job':job,'run':str(RUN),
        'manifest_sha256':manifest,'image':IMAGE,'archive':'capture.tar',
        'source_inventory_matches_manifest':True}.items()), 'lock identity')
    inv = parse(checked(folder/'inventory.json',lock['inventory_sha256']))
    scope = ['bundle.json','PREPARED.json','deployment.sha256','evidence',
             'manifests/'+role+'.json','scripts/'+role+'.sbatch','sources/'+role,
             'receipts/'+role,'private/'+role,'attempts/'+role]
    need(inv['schema']=='opaque-role-inventory/1' and inv['scope']==scope
         and inv['missing']==[n for n in scope if n not in inv['entries']],'inventory schema')
    entries = inv['entries']
    final = checked(folder/'scheduler-final.txt',lock['scheduler_final_sha256'])
    need(scheduler(final,role,job)==lock['scheduler'], 'final scheduler')
    # Never extract tar paths. Only flat role ciphertext is staged.
    path = folder/'capture.tar'
    need(path.is_file() and not path.is_symlink(),'archive path')
    stage = OUT/role
    stage.mkdir()
    files, data, seen = {}, {}, set()
    prefix = 'attempts/'+role+'/'
    with path.open('rb') as stream:
        h = hashlib.sha256()
        for chunk in iter(lambda:stream.read(1048576), b''):
            h.update(chunk)
        need(h.hexdigest()==lock['archive_sha256'],'archive digest')
        stream.seek(0)
        with tarfile.open(fileobj=stream, mode='r:') as tar:
            for m in tar:
                need(m.name not in seen and (m.isfile() or m.isdir()),'archive entry')
                seen.add(m.name)
                if m.name=='scheduler-initial.txt':
                    raw = tar.extractfile(m).read()
                    need(sha(raw)==lock['scheduler_initial_sha256'] and
                         scheduler(raw,role,job)==lock['scheduler'],'initial scheduler')
                    continue
                need(m.name.startswith('run/'),'archive prefix')
                name = m.name[4:]
                item = entries[name]
                if m.isdir():
                    need(item=={'kind':'directory'} and not name.startswith(prefix),'directory')
                    continue
                raw = tar.extractfile(m).read()
                need(item==dict(kind='file',size=len(raw),sha256=sha(raw)),'member digest')
                if name.startswith(prefix):
                    leaf = name[len(prefix):]
                    need(leaf not in ('','.','..') and '/' not in leaf,'nested product')
                    write(stage/leaf,raw)
                    files[leaf]=item['sha256']
                else:
                    data[name]=raw
    need(seen=={'scheduler-initial.txt'}|{'run/'+k for k in entries},'member inventory')
    need(len(files)+len(data)==lock['files'],'file count')
    need(all(sha(data[n])==lock['provenance_sha256'][n] for n in
             ('bundle.json','PREPARED.json','deployment.sha256')), 'provenance')
    need(sha(data['bundle.json'])==IMAGE,'bundle copy')
    prepared = parse(data['PREPARED.json'])
    need(prepared['manifests']=={r:reg[r+'_manifest'] for r in JOBS}
         and prepared['bundle_sha256']==IMAGE and prepared['run_directory']==str(RUN),'deployment')
    raw = data['manifests/'+role+'.json']
    need(sha(raw)==manifest,'manifest')
    m = parse(raw)
    sources = {n.split('/',1)[1]:v for n,v in bundle['files'].items() if n.startswith(role+'/')}
    need({n[len('sources/'+role+'/'):]:sha(v) for n,v in data.items()
          if n.startswith('sources/'+role+'/')}==sources,'source bytes')
    for n,v in bundle['files'].items():
        if n.startswith('evidence/'):
            need(sha(data[n])==v,'frozen evidence')
    for k,v in dict(role=role,entry=bundle['entries'][role],python=PY,
                    target=str(RUN/'attempts'/role),attempt=RUN.name+'-'+role,
                    image=IMAGE,config=bundle['plan_sha256'],sources=sources,
                    resources=bundle['deployment_resources'][role],
                    reference_sha256=bundle['reference_sha256'],
                    source_commits=bundle['source_commits']).items():
        need(m[k]==v,'manifest '+k)
    receipt = data.get('receipts/'+role+'/receipt.boxlines')
    need((sha(receipt) if receipt is not None else None)==lock['receipt_sha256'],'receipt hash')
    record(role+'-archive-validation.json',dict(lock_sha256=ref['sha256'],
           scheduler=lock['scheduler'],scheduler_initial_sha256=lock['scheduler_initial_sha256'],
           scheduler_final_sha256=lock['scheduler_final_sha256'],**observation))
    return dict(manifest=manifest,folder=str(stage),files=files), m, lock, data, receipt


def receipt_check(role, box, facts):
    att,m,lock,data,raw = facts
    job = JOBS[role]
    events = []
    issues = []
    if lock['scheduler']['state']=='COMPLETED' and not raw:
        issues.append('missing receipt')
    if raw:
        for line in raw.splitlines():
            try:
                events.append(parse(box.decrypt(line)))
            except Exception:
                issues.append('unreadable receipt')
    if events and 'run' in events[0]:
        head = events[0]
        alloc = head['allocation']
        need(head['run']==att['manifest'] and head['job']==job and head['host'].split('.')[0]==NODE
             and alloc['JOB_ID']==job and alloc['ARRAY_TASK_ID'] is None
             and head['executable']==PY and head['version']==sys.version
             and head['interpreter_sha256']==m['runtime']['interpreter_sha256'],'receipt identity')
    else:
        issues.append('missing receipt header')
    if len(events)!=3 or events[1].get('stage')!='starting' or 'exit' not in events[-1]:
        issues.append('incomplete supervisor receipt')
    else:
        end = events[-1]
        if end['files']!=att['files']:
            issues.append('receipt inventory mismatch')
        if end['exit']!=0 or bytes.fromhex(end['stdout'])!=b'{"process":"sealed"}\n' or end['stderr']:
            issues.append('worker failure or diagnostics')
        if not all(end[k]>=0 for k in ('cpu','rss','child_wall')):
            issues.append('resource evidence')
    base = 'private/'+role+'/'+job
    expected = {base+'.stdout',base+'.stderr','receipts/'+role+'/receipt.boxlines'}
    if {n for n in data if n.startswith(('private/','receipts/'))}!=expected:
        issues.append('startup inventory')
    if data.get(base+'.stdout')!=b'{"process":"sealed"}\n' or data.get(base+'.stderr')!=b'':
        issues.append('scheduler streams')
    sched = lock['scheduler']
    if sched['state']!='COMPLETED' or sched['exit_code']!='0:0':
        issues.append('scheduler failure')
    record(role+'-validation.json',dict(scheduler=sched,issues=issues,events=len(events)))
    return not issues


def run(digest):
    job = os.environ['SLURM_JOB_ID']
    need(job.isdecimal() and socket.gethostname().split('.')[0]==NODE and
         'SLURM_ARRAY_TASK_ID' not in os.environ and os.getenv('SLURM_RESTART_COUNT','0')=='0','allocation')
    need(sys.executable==PY and sys.flags.ignore_environment and sys.flags.no_user_site
         and sys.dont_write_bytecode and all(os.getenv(k)=='1' for k in
         ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')), 'runtime flags')
    raw = checked(ROOT/'authorization.json',digest)
    approval = parse(raw)
    need(approval['target']==str(OUT/'audit') and approval['bundle']==IMAGE and
         approval['launcher']==sha(Path(__file__).read_bytes()) and approval['reviewer']
         and approval['reviewed_utc'] and approval['instruction'] and
         all(approval[k] is True for k in FLAGS),'independent attestations')
    write(OUT/'authorization.json',raw)
    reg = parse(checked(ROOT/'pre-execution-registration.json',REG))
    need(reg['bundle_sha256']==IMAGE and reg['run']==str(RUN) and reg['node']==NODE,'registration')
    for role, number in dict(JOBS,preflight='32016').items():
        need((ROOT/(role+'-submission.txt')).read_text(encoding='utf-8-sig').strip()==number,'submission')
    checked(ROOT/'preflight-job-32016.txt','556804c6d4e06a01903d6dbd8ca9cf44381ccdc41969ae1280888c539d9fa8a7')
    bundle = parse(checked(B/'bundle.json',IMAGE))
    helper = B/'tools/prepare_remote.py'
    api = {'__name__':'verified_helper'}
    exec(compile(checked(helper,bundle['files']['tools/prepare_remote.py']),str(helper),'exec'),api)
    api['read_bundle'](B,IMAGE)
    runtime_cfg = parse((B/'evidence/runtime-inventory.json').read_bytes())
    runtime = api['runtime_check'](runtime_cfg)
    need((Path(PY).parent.parent/'pyvenv.cfg').read_text()==runtime_cfg['pyvenv_config'],'venv')
    need(approval['scope']==bundle['files']['evidence/reviews/2-CUSTODY_SCOPE.md'],'scope')
    facts = {r:archive(r,approval['locks'][r],reg,bundle) for r in JOBS}
    for r,(att,m,lock,data,receipt) in facts.items():
        need(m['runtime']==runtime and m['source_commits'][r]==reg[r+'_commit'],'runtime and commit')
        need(data['scripts/'+r+'.sbatch']==api['render_script'](RUN,r,att['manifest'],m['resources']).encode(),'launcher copy')
    need(facts['ed'][2]['provenance_sha256']==facts['mc'][2]['provenance_sha256'],'joint preparation')
    from cryptography.fernet import Fernet
    pf = OPS/'preflight-v1'
    details = parse(Fernet(secret(pf/'custody.key')).decrypt(checked(pf/'preflight.box',PF)))
    need(details['ok'] is True and details['runtime']==runtime and details['job']=='32016'
         and details['bundle_sha256']==IMAGE,'preflight')
    for r in JOBS:
        im = details['imports'][r]
        origins = parse(bytes.fromhex(im['stdout_hex']))
        need(im['returncode']==details['regressions'][r]['returncode']==0
             and origins['process']=='imports-verified' and
             {k+'.py':v['sha256'] for k,v in origins['origins'].items()}==facts[r][1]['sources'],'preflight origins')
    for name in ('dummy_mc','dummy_ed','dummy_rejection'):
        need((details[name]['returncode']==0)==(name!='dummy_rejection'),'dummy preflight')
    sys.path.insert(0,str(B/'audit'))
    import audit, evidence, transport, model, spectrum
    for mod in (audit,evidence,transport,model,spectrum):
        need(Path(mod.__file__).resolve()==B/'audit'/(mod.__name__+'.py'),'audit import')
    origins = transport.preflight()
    need(origins==[runtime['modules'][n]['path'] for n in ('numpy','scipy','cryptography')],'module paths')
    keys = {r:secret(RUN/'keys'/(r+'.key')) for r in JOBS}
    key = Fernet.generate_key()
    need(len(set(keys.values())|{key})==3 and all(sha(keys[r])==facts[r][1]['key_id'] for r in JOBS),'key binding')
    boxes = {r:Fernet(keys[r]) for r in JOBS}
    ok = [receipt_check(r,boxes[r],facts[r]) for r in JOBS]
    attestation = {k:approval[k] for k in FLAGS}
    attestation.update(locks_verified=True,scheduler_success=all(ok),
                       registration=digest,job=job,mc=facts['mc'][0],ed=facts['ed'][0])
    attestation['mc']['origins']=origins
    write(OUT/'audit.key',key)
    record('invocation.json',dict(at=time.time(),attestation=attestation))
    audit.audit_once(str(OUT/'audit'),boxes['mc'],boxes['ed'],Fernet(key),attestation)
    return dict(audit_sha256=sha((OUT/'audit/audit.box').read_bytes()),receipt_checks=all(ok))


def main():
    import resource
    os.umask(0o077)
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    start = time.monotonic()
    need(ROOT.resolve()==ROOT and not ROOT.stat().st_mode & 0o077,'private parent')
    OUT.mkdir(mode=0o700)
    summary = dict(start=time.time(),job=os.getenv('SLURM_JOB_ID'),host=socket.gethostname(),completed=False)
    record('start.json',summary)
    try:
        summary.update(run(sys.argv[1]))
        summary['completed']=True
    except BaseException:
        write(OUT/'exception.private',traceback.format_exc().encode())
        raise
    finally:
        u = resource.getrusage(resource.RUSAGE_SELF)
        summary.update(end=time.time(),wall=time.monotonic()-start,cpu=u.ru_utime+u.ru_stime,rss=u.ru_maxrss)
        record('termination.json',summary)


if __name__=='__main__':
    main()
