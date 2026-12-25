"""Run plans for 14 at fixed coupling and an independent three-point N=16 screen."""
from pathlib import Path
from policy import digest, need, read, save, ROLES
from plans import validate

OLD = Path('/work/example/dqcp_dmrg/v0.4.0/calibration-n14-01')
SOURCE = 'db6b85f56185d6f10a10021283a10599b6bb08bbd5eade4afbb634bd444ffaad'
POINTS = {'qa6':(6,.86), 'fine14':(14,1.081747608217717),
          'low16':(16,1.135), 'center16':(16,1.156), 'high16':(16,1.165)}
PARENTS = {
    'pair':(OLD/'recoverp/pair','44792',6,
            'a189610403b73f6c35ee741d2a78e4e245d19c8ad4f35a5fc3f4c73f2a068fa9',
            '9c6a4e5a05559733d23d597a1e9f238d0bf9ff7efbb1cb1de055ca326f1ed0b1'),
    'current':(OLD/'priorj/current','44618',3,
               'f2a98f33a688a62129139c04169f321aade10172b98fbc2673d277f59b04e21c',
               '8782cafe006a75839a4025a2012ea2f532609e99c7df7fd0480bcd51f6396cec'),
    'stress':(OLD.parents[1]/'jt-repeat14-1223/stress14-a/runs/ta','44816',4,
              'e89b8ebf1a79b8afe8c20428211f0c476bbe40119bc5efe3f0686d1a44e62bf9',
              '06f853ba42e2e3ae8d0a2aaf2e64da98173e21393c9fc2364f2292a7bba55770')
}

def repeat_stress(data):
    x, r = data['identity'], data['rows'][-1]
    need(x['problem']=='ab-repeat14-v1' and x['job']=='44816' and x['tag']=='ta'
         and x['channel']=='stress' and x['sector']==[0,0,4] and x['penalty']==8.
         and x['parent']['source']==SOURCE and x['N']==14 and x['g']==POINTS['fine14'][1]
         and r['dot']==2 and r['sweeps']==8 and r['stable'] and r['labels']
         and r['M']==16000 and abs(r['norm']-1)<1e-8,'incompatible replay')
    return dict(g=x['g'],M=r['M'],energy=[r['E']],slope=[r['slope']],
                L2=[r['L2']],C2=[r['C2']],stable=r['stable'],drift=r['drift'])

def labels(role,row):
    l,c = {'pair':(0,0),'current':(2,3),'stress':(6,0)}[role]
    return (len(row['energy'])==len(row['L2'])==len(row['C2'])==(2 if role=='pair' else 1)
            and all(abs(a-l)<.01 and abs(b-c)<.01 for a,b in zip(row['L2'],row['C2'])))

def decide(p,role,row):
    row['labels'] = labels(role,row)
    m = row['M']
    # The open smallq pair reference deliberately completes six sweeps.
    if p['name']=='qa6' and role=='pair' and row['sweeps']<6:
        return 'repeat'
    if m!=p['caps'][role][-1]:
        # Two warm-up round trips at M=1000, also at M=4000 for the single roots.
        return 'repeat' if role!='pair' and m in (1000,4000) and row['sweeps']<4 else 'raise'
    if not row['stable']:
        return 'repeat'
    return 'finish' if row['labels'] else 'unresolved'

def bind(p,meta,role):
    n,g = POINTS[p['name']]
    cfg = p['settings']
    need(n==p['N'] and g==p['g'] and not cfg['full_fci'] and cfg['keep_one']
         and p['revision']==Path('revision').read_text().strip(), 'wrong plan')
    meta.update(campaign='cal1416', revision=p['revision'])
    if n!=14:
        need(p['parent'] is None,'expected cold start')
        return p,meta,None,None,None
    root,job,gen,result_hash,manifest_hash = PARENTS[role]
    fp = root/'checkpoints'/f'generation_{gen:08d}'/'manifest.json'
    need(p['parent'][role]==str(root) and digest(root/'result.json')==result_hash
         and sorted((root/'checkpoints').glob('generation_*/manifest.json'))[-1]==fp
         and digest(fp)==manifest_hash==(fp.parent/'COMPLETE').read_text().strip(), 'changed parent')
    result = read(root/'result.json')
    i = result['identity']
    need(i['job']==job and i['N']==n and i['g']==g and read(fp)['identity']==i,'wrong generation')
    if role=='stress':
        old = repeat_stress(result)
        meta['parent_format']=i['problem']
    else:
        old = result['rows'][-1]
        need(i['source']==SOURCE and i['role']==role and result['manifest']==manifest_hash,'wrong origin')
    need(old['stable'] and old['drift']<=5e-5 and labels(role,old)
         and old['M']==(6000 if role=='pair' else 16000),'unqualified parent')
    meta.update(parent=str(root),parent_digest=manifest_hash,upstream=i['source'],parent_job=job)
    print('PARENT',role,job,gen,manifest_hash,flush=True)
    return p,meta,root,old,fp

def create():
    for tag,(n,g) in POINTS.items():
        pair,ab,stack,nt = {6:([256],[1200],2,4),14:([8000],[24000],280,32),
                            16:([1800,3000,4500],[1000,2000,4000,8000,12000],132,32)}[n]
        cfg = dict(N=n,g=g,seed=1200702+10000*n,keep_one=True,noises=[1e-5,1e-6],
                   later_noise=1e-7,threshold=1e-14,subspace=16,full_fci=False,
                   lowmem_noise=True,penalties=dict(L2=8.,C2=8.),threads=nt,
                   stack_gib=stack,adaptive_ceiling=ab[-1])
        p = dict(name=tag,campaign='cal1416',N=n,g=g,settings=cfg,
                 source=digest('inputs.sha256'),revision=Path('revision').read_text().strip(),
                 caps=dict(current=ab,stress=ab,pair=pair),
                 parent={k:str(v[0]) for k,v in PARENTS.items()} if n==14 else None,
                 init=128 if n==6 else 1280,extra=256 if n==6 else 1600,
                 pair_threads=nt,local_tolerance=1e-9,readout='boundary',
                 readout_sha=digest('readout.sha256'),extension=digest('speed/extension/bundle.sha256'),
                 svd_retry=digest('svdretry/svd_retry.py'),solver=digest('probe/solve14.py'))
        validate(p)
        Path(tag).mkdir()
        save(Path(tag)/'plan.json',p)

if __name__=='__main__':
    create()
