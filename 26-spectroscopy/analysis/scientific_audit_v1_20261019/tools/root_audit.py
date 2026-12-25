"""Independent audit: no imports from the production analysis pipeline.

Test first: `python tools/root_audit.py test`.
Process only after the recorded test pass: `python tools/root_audit.py process`.
The source snapshot is read-only. Outputs live under this audit directory.
"""
from __future__ import annotations
import argparse, hashlib, json, math, subprocess, sys, unittest, zipfile, re, ast
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
PROJECT = HERE.parents[1]
PACKAGE = PROJECT / 'analysis/Nle10_stable_release_20261019'
RESULT = PACKAGE / 'results/kk_update_20261019'
TOL = 1e-10

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1<<20), b''): h.update(block)
    return h.hexdigest()

def dump(path, obj):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+'\n',encoding='utf-8')

def finite(x):
    try: return math.isfinite(float(x))
    except (ValueError, TypeError): return False

def boolval(x): return str(x).lower() in ('true','1','1.0')

def linear_fit(ns, ys, power=1):
    """Closed form centered linear regression, independent of lstsq pipeline."""
    n = np.asarray(ns, dtype=float); y = np.asarray(ys, dtype=float)
    if n.ndim!=1 or y.shape!=n.shape or len(n)<3 or len(set(n))!=len(n):
        raise ValueError('Invalid size axis or degrees of freedom')
    if not np.all(np.isfinite(y)) or np.any(n<=0): raise ValueError('Non-finite input')
    x = n**(-power); u=x-x.mean(); v=y-y.mean(); suu=float(u@u)
    if suu<=0: raise ValueError('Singular axis')
    slope=float(u@v/suu); intercept=float(y.mean()-slope*x.mean())
    residual=y-(intercept+slope*x)
    variance=float(residual@residual)/(len(n)-2)
    se=math.sqrt(variance*(1/len(n)+float(x.mean())**2/suu))
    return {'value':intercept,'slope':slope,'se':se,'rms':float(np.sqrt(np.mean(residual**2)))}

def qr_fit(ns, ys, degree=2, power=1):
    n=np.asarray(ns,float); y=np.asarray(ys,float); x=n**(-power)
    if len(n)<degree+2: raise ValueError('Insufficient degrees of freedom')
    a=np.stack([x**i for i in range(degree+1)],axis=1)
    q,r=np.linalg.qr(a,mode='reduced')
    c=np.linalg.solve(r,q.T@y)
    return float(c[0])

def audit_fit(values):
    sizes=sorted(values); main=[n for n in [6,7,8,9,10] if n in values]
    if len(main)<4: return None
    f=linear_fit(main,[values[n] for n in main])
    windows=[]
    for w in ([5,6,7,8,9],[7,8,9,10]):
        nn=[n for n in w if n in values]
        if len(nn)>=4: windows.append(linear_fit(nn,[values[n] for n in nn])['value'])
    window=max([abs(x-f['value']) for x in windows],default=float('nan'))
    result={**f,'main_sizes':';'.join(map(str,main)),'window':window,
            'err_main':math.hypot(f['se'],window),'N_count':len(sizes)}
    result['quadratic_same_main_window']=qr_fit(main,[values[n] for n in main])
    result['sqrt_same_main_window']=linear_fit(main,[values[n] for n in main],.5)['value']
    result['same_window_model_shift_over_err']=max(abs(result['quadratic_same_main_window']-f['value']),abs(result['sqrt_same_main_window']-f['value']))/result['err_main'] if result['err_main']>0 else float('inf')
    if len(sizes)>=4:
        ys=[values[n] for n in sizes]
        result['quadratic']=qr_fit(sizes,ys)
        result['sqrt']=linear_fit(sizes,ys,.5)['value']
        result['quadratic_shift']=abs(result['quadratic']-f['value'])
        result['sqrt_shift']=abs(result['sqrt']-f['value'])
        result['model_shift_over_err']=max(result['quadratic_shift'],result['sqrt_shift'])/result['err_main'] if result['err_main']>0 else float('inf')
    # Leave-one-out prediction within observed sizes tests interpolation only.
    errors=[]
    for n in main:
        nn=[m for m in main if m!=n]
        if len(nn)>=3:
            z=linear_fit(nn,[values[m] for m in nn]); errors.append(abs(values[n]-z['value']-z['slope']/n))
    result['max_leave_one_out_prediction_error']=max(errors,default=0)
    return result

def assert_digest(expected, observed):
    if expected!=observed: raise ValueError('Stale or corrupted input digest')

def unique_keys(frame, columns):
    if frame.duplicated(columns).any(): raise ValueError('Duplicate matrix component keys')

def zip_member_safe(name):
    p=Path(name)
    if name.startswith(('/', '\\')) or '..' in name.replace('\\','/').split('/') or ':' in name:
        raise ValueError('Unsafe archive member')
    return name

def script_deployments(text):
    code='\n'.join(x for x in text.splitlines() if not x.lstrip().startswith('#'))
    return sorted(set(re.findall(r'code_v[0-9]+[a-z0-9_]*',code)))

def literal_name_map(source):
    for item in ast.parse(source).body:
        if isinstance(item,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='NAMES' for t in item.targets):
            value=ast.literal_eval(item.value)
            if not isinstance(value,dict):raise ValueError('Name map must be literal dict')
            return value
    raise ValueError('No literal name map')

def tag_target(refs, tag):
    """Annotated tag objects must be peeled; branch-only inventories are invalid."""
    if tag not in refs: raise ValueError('Missing release tag')
    return refs.get(tag+'^{}',refs[tag])

def same_n_pair(parent, child, level):
    nn=sorted(set(parent)&set(child))
    return {n:child[n]-parent[n]-level for n in nn}

class AuditTests(unittest.TestCase):
    def test_exact_linear(self):
        ns=list(range(5,11)); f=linear_fit(ns,[2+3/n for n in ns])
        self.assertAlmostEqual(f['value'],2,places=13)
        self.assertLess(f['se'],1e-13)
    def test_nonfinite_rejected(self):
        with self.assertRaises(ValueError): linear_fit([5,6,7],[1,float('nan'),3])
    def test_duplicate_axis_rejected(self):
        with self.assertRaises(ValueError): linear_fit([5,5,6],[1,2,3])
    def test_missing_not_zero(self):
        f=audit_fit({6:1.2,7:1.3,8:1.4,9:1.5,10:1.6})
        self.assertEqual(f['N_count'],5)
    def test_quadratic_truth(self):
        ns=list(range(5,11)); y=[2+3/n+4/n**2 for n in ns]
        self.assertAlmostEqual(qr_fit(ns,y),2,places=12)
    def test_exact_sqrt(self):
        ns=list(range(5,13));f=linear_fit(ns,[1+3/math.sqrt(n) for n in ns],.5)
        self.assertAlmostEqual(f['value'],1,places=13)
    def test_model_error_not_bounded_by_err_main(self):
        vals={n:2+3/n+4/n**2 for n in range(5,11)}; f=audit_fit(vals)
        self.assertGreater(abs(f['value']-2),f['err_main'])
    def test_constant_systematic_invisible_to_se(self):
        ns=list(range(5,11)); f=linear_fit(ns,[2+.7+3/n for n in ns])
        self.assertAlmostEqual(f['value'],2.7,places=13)
        self.assertLess(f['se'],1e-13)
    def test_shared_error_cancels_in_pair(self):
        p={n:1+1/n+4/n**2 for n in range(5,11)}
        c={n:p[n]+2 for n in p}; z=same_n_pair(p,c,2)
        self.assertLess(max(map(abs,z.values())),1e-14)
    def test_stale_cache_rejected(self):
        with self.assertRaises(ValueError): assert_digest('a'*64,'b'*64)
    def test_annotated_tag_peeled(self):
        self.assertEqual(tag_target({'refs/tags/v2':'tagobject','refs/tags/v2^{}':'commit'},'refs/tags/v2'),'commit')
    def test_heads_do_not_prove_no_tag(self):
        with self.assertRaises(ValueError): tag_target({'refs/heads/old':'commit'},'refs/tags/v2')
    def test_input_digest_pass(self): assert_digest('a'*64,'a'*64)
    def test_matrix_key_positive(self): unique_keys(pd.DataFrame({'x':[1,2]}),['x'])
    def test_matrix_key_negative(self):
        with self.assertRaises(ValueError): unique_keys(pd.DataFrame({'x':[1,1]}),['x'])
    def test_zip_member_positive(self): self.assertEqual(zip_member_safe('package/code/run.py'),'package/code/run.py')
    def test_zip_member_negative(self):
        with self.assertRaises(ValueError): zip_member_safe('../outside.txt')
    def test_script_version_positive(self):
        self.assertEqual(script_deployments('TCC_SOURCE=/base/code_v023/v023/Tcc.jl'),['code_v023'])
    def test_script_comment_not_code(self):
        self.assertEqual(script_deployments('# old code_v023\nTCC_SOURCE=/base/code_v027/src/Tcc.jl'),['code_v027'])
    def test_literal_names_positive(self):self.assertEqual(literal_name_map('NAMES={"1_l0#3":"S prime"}'),{'1_l0#3':'S prime'})
    def test_literal_names_does_not_execute(self):
        with self.assertRaises(ValueError): literal_name_map('NAMES=dict(a=1)')

def git(*args):
    p=subprocess.run(['git','-C',str(PROJECT),*args],capture_output=True,check=True)
    return p.stdout

def process_fits():
    outputs=[]; failures=[]
    for kind,filename,prefix,intercept_col,se_col,window_col in [
        ('spectrum','spectrum/common_tracks.csv','Delta_N','Delta_infinity','intercept_SE','max_reference_linear_window_shift'),
        ('ope','ope/routes.csv','lambda_3j_N','lambda_3j_inf','SE','sys_window')]:
        frame=pd.read_csv(RESULT/filename,low_memory=False)
        key='track_id' if kind=='spectrum' else 'directed_route_key'
        for idx,row in frame.iterrows():
            values={n:float(row[f'{prefix}{n}']) for n in range(5,11) if f'{prefix}{n}' in row and finite(row[f'{prefix}{n}'])}
            f=audit_fit(values)
            if f is None or not finite(row.get(intercept_col)): continue
            errors={'intercept_error':abs(f['value']-row[intercept_col]),'SE_error':abs(f['se']-row[se_col]),'window_error':abs(f['window']-row[window_col]),'err_main_error':abs(f['err_main']-row['err_main'])}
            for metric,col in [('intercept_error',intercept_col),('SE_error',se_col),('window_error',window_col),('err_main_error','err_main')]:
                if finite(errors[metric]) and errors[metric]>TOL*max(1,abs(row[col])):failures.append({'kind':kind,'row':int(idx)+2,'metric':metric,'error':errors[metric]})
            out={'kind':kind,'source_row':int(idx)+2,'key':row[key],'channel':row.get('channel',row.get('core_name','')),
                 'route':row.get('route',''),'old_error_units':'lambda_3j' if kind=='ope' else 'Delta',**f,**errors}
            if kind=='ope':
                k=row.get('trace_K'); d=row.get('C_rep')
                if finite(k) and k>0:
                    out.update(display_convention='trace',display_value=f['value']/k,display_err_main=f['err_main']/k,
                               display_quadratic=f['quadratic']/k,display_sqrt=f['sqrt']/k)
            outputs.append(out)
    df=pd.DataFrame(outputs); df.to_csv(HERE/'results/independent_fits.csv',index=False)
    summary={'fits':len(df),'arithmetic_failures':failures,'max_intercept_error':float(df.intercept_error.max()),
             'error_interpretation':'Deterministic residual SE plus window shift. Not a statistical CI or bound on all systematics.',
             'model_comparison':'sqrt and quadratic are sensitivity alternatives, not equally justified physical predictions.',
             'model_shift_exceeds_err_main':int((df.model_shift_over_err>1).sum()),
             'model_shift_exceeds_5err_main':int((df.model_shift_over_err>5).sum()),
             'same_window_model_shift_exceeds_err_main':int((df.same_window_model_shift_over_err>1).sum()),
             'same_window_model_shift_exceeds_5err_main':int((df.same_window_model_shift_over_err>5).sum())}
    if failures: raise RuntimeError('Independent arithmetic gate failed: '+str(failures[:3]))
    dump(HERE/'results/fit_summary.json',summary)

def process_provenance():
    source=json.loads((PACKAGE/'inputs/provenance/provenance_verification.json').read_text(encoding='utf-8'))
    livepath=HERE/'evidence/fresh_remote_snapshot.json'
    live=json.loads(livepath.read_text(encoding='utf-8'))
    refs={}; refrows=[]
    for line in git('for-each-ref','--format=%(refname) %(objectname) %(*objectname)','refs/heads','refs/tags').decode().splitlines():
        fields=line.split(); name,obj=fields[:2]; refs[name]=obj
        if len(fields)>2:refs[name+'^{}']=fields[2]
        refrows.append({'ref':name,'object':obj,'peeled_commit':fields[2] if len(fields)>2 else obj})
    target=tag_target(refs,'refs/tags/Tcc_v0.2.7')
    pd.DataFrame(refrows).to_csv(HERE/'results/git_refs.csv',index=False)
    checks=[]
    root=live['code_root']+'/'
    for row in source['source_files']:
        path=row['path']; remote=root+path.removeprefix('Tcc_v0.0.1/')
        expected=hashlib.sha256(git('show',target+':'+path)).hexdigest()
        actual=live['files'][remote]['sha256'];assert_digest(expected,actual)
        checks.append({'type':'Git_blob_vs_live','path':path,'remote':remote,'sha256':actual,'match':True})
    for row in source['result_files']:
        expected=sha(PACKAGE/'inputs'/row['local']); actual=live['files'][row['remote']]['sha256']
        assert_digest(expected,actual)
        checks.append({'type':'input_vs_live','path':row['local'],'remote':row['remote'],'sha256':actual,'match':True})
    stages=[]
    import tomllib
    for path,text in live.get('texts',{}).items():
        if '/supp_v027_20261016/N' not in path or not path.endswith('/manifest.toml'): continue
        manifest=tomllib.loads(text)
        for stage,z in manifest.get('stages',{}).items():
            if z.get('producer_version') is None:continue
            stages.append({'path':path,'stage':stage,'version':z.get('producer_version'),'commit':z.get('producer_commit'),'status':z.get('status')})
            if z.get('producer_commit')!=target or z.get('producer_version')!='0.2.7':raise RuntimeError('Mixed producer in N5-10 source')
    changes=git('diff','--name-only','refs/tags/Tcc_v0.2.7','refs/heads/test/t4-operator-derivation','--','Tcc_v0.0.1/src','Tcc_v0.0.1/kk','Tcc_v0.0.1/bench').decode().splitlines()
    pd.DataFrame(checks).to_csv(HERE/'results/provenance_checks.csv',index=False)
    pd.DataFrame(stages).to_csv(HERE/'results/producer_stages.csv',index=False)
    dump(HERE/'results/provenance_summary.json',{'time':live['time_utc'],'tag_commit':target,'historical_branch_commit':refs.get('refs/heads/Tcc_v0.0.1'),
         'source_files':sum(x['type']=='Git_blob_vs_live' for x in checks),'input_files':sum(x['type']=='input_vs_live' for x in checks),
         'producer_stages':len(stages),'source_diff_vs_later_analysis_branch':changes,
         'scope':'Known local refs and current deployed source snapshot. No assertion about inaccessible clones, untracked code, or global latest code.'})

def supplementary_bindings():
    out=[]; remote='/nfs/work/researcher/Tcc_XY_Missing_20261017'
    for folder,sub in [('fullQ','fullQ'),('half','stageB/half')]:
        for p in sorted((PACKAGE/'inputs'/folder).glob('N*/*')):
            if p.is_file(): out.append({'local':str(p),'remote':remote+'/'+sub+'/'+p.parent.name+'/'+p.name})
    supp=PROJECT/'analysis/xy_missing_submit_20261017'
    for name in ['xy_full_sources.jl','xy_half_extend.jl']:
        out.append({'local':str(supp/'code'/name),'remote':remote+'/code/'+name})
    return out

def process_supplementary():
    import tomllib
    live=json.loads((HERE/'evidence/fresh_remote_snapshot.json').read_text(encoding='utf-8'))
    checks=[]; counts=[]
    for row in supplementary_bindings():
        value=sha(row['local']);assert_digest(value,live['files'][row['remote']]['sha256'])
        checks.append({**row,'sha256':value,'match':True})
    scriptroot=PROJECT/'analysis/xy_missing_submit_20261017/code'
    for n in range(5,11):
        for folder in ['fullQ','half']:
            p=PACKAGE/'inputs'/folder/f'N{n}'
            frame=pd.read_csv(p/'xy_blocks_raw.csv',low_memory=False)
            keys=['sector','insertion','rank','X_label','Z_label']
            unique_keys(frame,keys)
            if not np.isfinite(frame[['me_1','me_2']].to_numpy(dtype=float)).all():raise RuntimeError('Non-finite primitive component')
            if folder=='fullQ':
                m=tomllib.loads((p/'run_manifest.toml').read_text(encoding='utf-8'))
                assert_digest(m['csv_sha256'],sha(p/'xy_blocks_raw.csv'))
                assert_digest(m['script_sha256'],sha(scriptroot/'xy_full_sources.jl'))
                if m['rows']!=len(frame) or m['expected_rows']!=len(frame):raise RuntimeError('Matrix inventory mismatch')
                tail=float(frame.source_discarded_weight.max())
                if tail!=0:raise RuntimeError('Truncated full-Q source')
            else:
                m=tomllib.loads((p/'stageB_manifest.toml').read_text(encoding='utf-8'))
                b=tomllib.loads((p/'input_binding.toml').read_text(encoding='utf-8'))
                assert_digest(b['script_sha'],sha(scriptroot/'xy_half_extend.jl'))
                assert_digest(b['config_sha'],sha(PACKAGE/'inputs/physics'/f'N{n}'/'coverage_run.toml'))
                if m['rows']!=len(frame):raise RuntimeError('Half inventory mismatch')
                tail=None
            counts.append({'N':n,'folder':folder,'rows':len(frame),'unique_keys':True,'finite':True,'source_discarded_weight_max':tail})
    pd.DataFrame(checks).to_csv(HERE/'results/supplementary_provenance.csv',index=False)
    pd.DataFrame(counts).to_csv(HERE/'results/supplementary_counts.csv',index=False)
    import tomllib
    n11path='/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N11/manifest.toml'
    n11=tomllib.loads(live['texts'][n11path])
    n11stages=[{'stage':k,'version':v.get('producer_version'),'commit':v.get('producer_commit'),'status':v.get('status')} for k,v in n11.get('stages',{}).items()]
    dump(HERE/'results/N11_producer_stages.json',{'scope':'Existing N11 source run; not the in-progress half-window supplement','stages':n11stages})
    jobs=[]
    for jid,z in live.get('job_receipts',{}).items():
        jobs.append({'job':jid,'deployment_directories':';'.join(script_deployments(z['script']['stdout'])),'show_job_returncode':z['record']['returncode'],
                     'script_returncode':z['script']['returncode'],'snapshot_time_utc':live['time_utc']})
    pd.DataFrame(jobs).to_csv(HERE/'results/job_script_versions.csv',index=False)

def process_archives():
    rows=[]
    for name in ['N5_N10_stable_spectrum_OPE_20261019.zip','N5_N10_stable_spectrum_OPE_KK_v2_20261019.zip']:
        p=PROJECT/'outputs'/name
        with zipfile.ZipFile(p) as z:
            names=z.namelist()
            if len(set(names))!=len(names):raise RuntimeError('Duplicate archive member')
            for n in names:zip_member_safe(n)
            bad=z.testzip()
            if bad is not None:raise RuntimeError('CRC failure: '+bad)
            manifestname=next(n for n in names if n.endswith('/PACKAGE_SHA256.json'))
            root=manifestname.rsplit('/',1)[0]+'/'
            manifest=json.loads(z.read(manifestname))
            for n,digest in manifest.items():assert_digest(digest,hashlib.sha256(z.read(root+n)).hexdigest())
            rows.append({'archive':str(p),'sha256':sha(p),'members':len(names),'manifest_checks':len(manifest),'CRC':'pass','unsafe_members':0})
    dump(HERE/'results/archive_integrity.json',rows)

def process_historical_fits():
    base=PROJECT/'analysis/so5_spectrum_N12_extrapolation_20261012/results'
    points=pd.read_csv(base/'spectrum_points.csv'); variants=pd.read_csv(base/'fit_variants.csv')
    unique_keys(points,['key','n']); grouped={k:g.set_index('n').Delta.to_dict() for k,g in points.groupby('key')}
    checks=[]
    for i,row in variants.iterrows():
        ns=[int(n) for n in str(row['sizes']).split(';')]; y=[grouped[row['key']][n] for n in ns]
        model=row['model']
        if model=='linearN':value=linear_fit(ns,y)['value']
        elif model=='sqrtN':value=linear_fit(ns,y,.5)['value']
        elif model=='quadraticN':value=qr_fit(ns,y)
        else:raise ValueError('Undefined historical model '+model)
        err=abs(value-row.intercept)
        if err>TOL*max(1,abs(row.intercept)):raise RuntimeError('Historical spectrum fit mismatch')
        checks.append({'source':'old_N12_comparison','source_row':int(i)+2,'key':row['key'],'model':model,'sizes':row['sizes'],'intercept':value,'abs_error':err})
    # Historical merged OPE values are audited under their explicitly saved size lists.
    old=PROJECT/'analysis/xy_ope_final_20261017/combined_tables/final.csv'
    frame=pd.read_csv(old,low_memory=False)
    for i,row in frame.iterrows():
        if not finite(row.get('lambda_3j_inf')) or not isinstance(row.get('fit_Ns'),str):continue
        ns=[int(n) for n in row.fit_Ns.split(';')];y=[row[f'lambda_3j_N{n}'] for n in ns]
        if len(ns)<3 or not all(map(finite,y)):continue
        f=linear_fit(ns,y);err=abs(f['value']-row.lambda_3j_inf)
        if err>TOL*max(1,abs(row.lambda_3j_inf)):raise RuntimeError('Historical OPE fit mismatch')
        checks.append({'source':'old_N5_11_merged_OPE','source_row':int(i)+2,'key':row.channel_key,'model':'linearN','sizes':row.fit_Ns,'intercept':f['value'],'abs_error':err})
    pd.DataFrame(checks).to_csv(HERE/'results/historical_independent_fits.csv',index=False)
    dump(HERE/'results/historical_fit_summary.json',{'checked':len(checks),'by_source':pd.Series([r['source'] for r in checks]).value_counts().to_dict(),
        'max_error':max(r['abs_error'] for r in checks),'scope':'Arithmetic of saved size lists. Does not certify operator identity, raw sources, physical correction exponent, or continuum limit.'})

def process_old_names():
    path=PROJECT/'analysis/xy_ope_20261016/xy_analyze.py'
    mapping=literal_name_map(path.read_text(encoding='utf-8'));c2rep={'1':0,'5':2,'14':5,'30':9,'55':14}
    rows=[]
    for n in range(5,12):
        p=PROJECT/'analysis/xy_ope_final_20261017/inputs'/f'N{n}'/'parity_kk.csv'
        frame=pd.read_csv(p)
        for label,name in mapping.items():
            m=re.fullmatch(r'([^_]+)_l(\d+)#(\d+)',label)
            if m is None or m[1] not in c2rep:continue
            x=frame[(frame.sA==0)&(frame.sB==0)&(frame.L==int(m[2]))&np.isclose(frame.threshold,.25)&np.isclose(frame.C2,c2rep[m[1]])&(frame['mode']==int(m[3]))]
            if len(x)>1:raise RuntimeError('Ambiguous old name to KK key')
            for _,r in x.iterrows():rows.append({'N':n,'legacy_label':label,'legacy_name':name,'C2':r.C2,'L':r.L,'mode':r['mode'],'Delta':r.Delta,'P':r.P,'P_expectation':r.P_expectation,'source':str(p)})
    pd.DataFrame(rows).to_csv(HERE/'results/legacy_name_inventory.csv',index=False)

def build_remote_collector():
    old=json.loads((PACKAGE/'inputs/provenance/live_provenance_20261019.json').read_text(encoding='utf-8'))
    paths=sorted(set(old['files'])|{r['remote'] for r in supplementary_bindings()})
    texts=sorted(set(old['texts'])|{'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N11/manifest.toml'})
    script='''import hashlib,json,pathlib,datetime,subprocess
paths=PATHS
texts=TEXTS
out={"time_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"code_root":ROOT,"files":{},"texts":{}}
for path in paths:
 p=pathlib.Path(path); before=p.stat(); data=p.read_bytes(); after=p.stat()
 if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):raise RuntimeError("Input changed while reading: "+path)
 out["files"][path]={"sha256":hashlib.sha256(data).hexdigest(),"bytes":len(data),"mtime_ns":after.st_mtime_ns}
for path in texts:out["texts"][path]=pathlib.Path(path).read_text()
out["julia_version"]=subprocess.check_output(["/cluster/releases/current/software/julia/1.11.7/bin/julia","--version"],text=True).strip()
out["job_receipts"]={}
for job in ["4221_11","3888","3661","3889","3663","3675","3700","3702"]:
 z={}
 for label,args in [("record",["scontrol","show","job",job]),("script",["scontrol","write","batch_script",job,"-"])]:
  p=subprocess.run(args,capture_output=True,text=True,timeout=15)
  z[label]={"stdout":p.stdout,"stderr":p.stderr,"returncode":p.returncode}
 out["job_receipts"][job]=z
print(json.dumps(out))
'''.replace('PATHS',repr(paths)).replace('TEXTS',repr(texts)).replace('ROOT',repr(old['code_root']))
    (HERE/'tools/collect_remote.py').write_text(script,encoding='utf-8')

def main():
    action=argparse.ArgumentParser();action.add_argument('action',choices=['test','prepare_remote','process']);a=action.parse_args()
    testfile=HERE/'tests/root_tests.json'
    if a.action=='test':
        suite=unittest.defaultTestLoader.loadTestsFromTestCase(AuditTests)
        result=unittest.TextTestRunner(verbosity=2).run(suite)
        dump(testfile,{'tests_run':result.testsRun,'failures':len(result.failures),'errors':len(result.errors),'success':result.wasSuccessful(),'tool_sha256':sha(__file__)})
        sys.exit(0 if result.wasSuccessful() else 1)
    checked=json.loads(testfile.read_text(encoding='utf-8'))
    if not checked['success'] or checked['tool_sha256']!=sha(__file__):raise RuntimeError('Required tests absent or stale')
    if a.action=='prepare_remote':build_remote_collector()
    else:process_provenance();process_supplementary();process_fits();process_archives();process_historical_fits();process_old_names()

if __name__=='__main__':main()
