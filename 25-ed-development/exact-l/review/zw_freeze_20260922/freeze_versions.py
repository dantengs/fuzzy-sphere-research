"""Freeze byte-identical historical deployment unions; never run production code."""
from pathlib import Path
import hashlib,json,re,shutil,zipfile,csv
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
ACQ=HERE/'acquired_extra'
PROJECT=ACQ/'project'
REMOTE='/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write_json(p,v): p.write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def meta(p): return dict(line.split('=',1) for line in p.read_text().splitlines() if '=' in line)
stages=[
 dict(version='zw_v0.0.1',manifest='clusterseu_20260904_batch01_deployment.sha256',
      title='最早可由部署哈希闭合的 N10 求谱及 weight11 态缓存版本',
      prefix='clusterseu_prod_20260904_batch01_',
      scope='新跑 spectrum 14–20、weight11 5–8；复用更早 spectrum 1–13、weight11 1–4 及 zero 结果。不是每个 sector 本轮新算，也不是 KK/OPE 全流程验收。'),
 dict(version='zw_v0.0.2',manifest='clusterseu_20260905_kk_deployment.sha256',
      title='N10 零权重态缓存扩展版本',prefix='clusterseu_prod_20260905_kk_n10_zero_',
      scope='新增 zero sectors 1、2、13，作业 94/96/97 成功。该部署中的初始 N10 cached-OPE 作业98失败，不将其记作成功。'),
 dict(version='zw_v0.0.3',manifest='clusterseu_20260905_kk_wave3_recovery_v3_deployment.sha256',
      title='N10 缓存 KK 投影与 OPE 成功修复版本',prefix='clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3',
      scope='作业120成功：读取11份缓存，完成当时配置的 K†K 投影和 OPE 输出。v2/base 文件是 v3 所需调用依赖，不代表其失败运行被验收；不声称所有 CFT channels 或无限谱完整。')]
expected={};manifest_checks=[];all_runs=[];release_rows=[]
for s in stages:
 target=ROOT/s['version']
 if target.exists(): raise RuntimeError(f'refuse overwrite {target}')
 mf=PROJECT/'docs'/s['manifest'];checks=[]
 for line in mf.read_text().splitlines():
  h,rel=line.split(None,1);rel=rel.removeprefix('project/')
  if rel in expected and expected[rel]!=h: raise RuntimeError(f'conflicting historical source {rel}')
  actual=sha(PROJECT/rel)
  if actual!=h: raise RuntimeError(f'historical manifest mismatch {rel}')
  expected[rel]=h;checks.append({'path':rel,'sha256':h,'matched':True})
 manifest_checks.append({'manifest':s['manifest'],'sha256':sha(mf),'checks':checks})
 expected['docs/'+s['manifest']]=sha(mf)
 target.mkdir()
 for rel,h in sorted(expected.items()):
  out=target/'project'/rel;out.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(PROJECT/rel,out)
  assert sha(out)==h
 evidence=target/'evidence';evidence.mkdir()
 runs=[]
 for d in sorted((ACQ/'results').iterdir()):
  if not d.name.startswith(s['prefix']) or not (d/'SUCCESS').is_file(): continue
  launch=meta(d/'launch.meta');exitmeta=meta(d/'exit.meta')
  assert launch.get('nm')=='10' and exitmeta.get('exit_code')=='0' and exitmeta.get('validation_status')=='PASS'
  assert launch['worker_sha256'] in expected.values()
  assert (d/'VALIDATED').read_bytes()==(d/'SUCCESS').read_bytes()
  marker=meta(d/'SUCCESS');assert marker['manifest_sha256']==sha(d/'sha256.txt')
  verified=[];unverified=[]
  for line in (d/'sha256.txt').read_text().splitlines():
   h,name=line.split(None,1);f=d/name
   if f.exists():
    assert sha(f)==h, str(f)
    verified.append(name)
   else: unverified.append({'file':name,'historical_sha256':h,'status':'large external payload not rehashed this freeze'})
  out=evidence/'results'/d.name;shutil.copytree(d,out)
  row={'version':s['version'],'run':d.name,'remote_result':REMOTE+'/results/'+d.name,
       'job_id':int(launch['job_id']),'started_utc':launch['started_utc'],'finished_utc':exitmeta['finished_utc'],
       'entrypoint_sha256':launch['worker_sha256'],'historical_validation':'PASS',
       'copied_checksum_verified_files':verified,'external_large_payloads':unverified}
  runs.append(row);all_runs.append(row)
 assert runs
 # Each later snapshot retains earlier source bytes and receipts as provenance.
 if s['version']!='zw_v0.0.1':
  previous=ROOT/stages[stages.index(s)-1]['version']/'evidence'
  shutil.copytree(previous,evidence/'inherited')
 else:
  reused=[]
  for line in (PROJECT/'docs/clusterseu_20260904_batch01_reuse.sha256').read_text().splitlines():
   h,rel=line.split(None,1);f=ACQ/rel
   record={'source':REMOTE+'/'+rel,'sha256_at_20260904':h,'copied':f.is_file()}
   if f.is_file():
    assert sha(f)==h
    out=evidence/'reused'/rel;out.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,out)
    record['current_small_file_hash_matches']=True
   reused.append(record)
  write_json(evidence/'reused_result_index.json',reused)
 for p in sorted((ACQ/'logs').glob('*.tsv')):
  # Later receipts are not attached to earlier versions.
  if ('20260904' in p.name or (s['version']!='zw_v0.0.1' and 'kk_submissions' in p.name)
      or (s['version']=='zw_v0.0.3' and 'recovery_v3_submission' in p.name)):
   out=evidence/'submission_receipts'/p.name;out.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,out)
 write_json(evidence/'successful_runs.json',runs)
 write_json(evidence/'historical_manifest_verification.json',manifest_checks)
 # Check explicit local Julia includes without executing imported top-level code.
 include_checks=[]
 for p in (target/'project').rglob('*.jl'):
  for m in re.finditer(r'include\(joinpath\(@__DIR__,([^\n]*?)\)\)',p.read_text(encoding='utf-8-sig')):
   parts=re.findall(r'"([^"\n]+)"',m.group(1))
   if not parts: raise RuntimeError(f'undetermined include {p}')
   dependency=p.parent.joinpath(*parts).resolve()
   if not dependency.is_relative_to(target.resolve()) or not dependency.is_file(): raise RuntimeError(f'missing include {p}: {parts}')
   include_checks.append({'from':p.relative_to(target).as_posix(),'to':dependency.relative_to(target).as_posix()})
 write_json(evidence/'static_include_closure.json',include_checks)
 info={'version':s['version'],'title':s['title'],'scope':s['scope'],
       'ordering_basis':'historical deployment chronology, confirmed by successful launch UTC; numbered in this freeze, not original version tags',
       'first_successful_launch_utc':min(r['started_utc'] for r in runs),
       'freeze_date':'2026-09-22','historical_git_commit':None,'historical_git_branch':None,
       'origin':REMOTE+'/project','source_files':len(expected),'new_successful_jobs':[r['job_id'] for r in runs],
       'historical_manifest_matches':sum(len(m['checks']) for m in manifest_checks),
       'source_hashes':dict(sorted(expected.items()))}
 write_json(target/'VERSION.json',info)
 jobs=', '.join(str(r['job_id']) for r in runs)
 (target/'README.md').write_text(f'''# {s['version']}

{s['title']}。这是本项目对原始 SO5 DQCP 工作的历史复现代码快照，不是论文作者发布的版本号。

- 排序时间：{info['first_successful_launch_utc']}（UTC，所关联成功作业最早启动时间）。
- 新增成功作业：{jobs}。
- 实际范围：{s['scope']}
- `project/`：按历史部署 SHA256 精确恢复的源码与 Project/Manifest；后版累计保留前版代码以覆盖缓存生成依赖。原文件名、字节和项目内部 version 均未改写。
- `evidence/`：成功回执、校验日志、小型数值结果、历史与本次校验清单。参见 VERSION.json。
- 原始部署缺 Git 元数据，因此 branch/commit 为 unknown，不用当前仓库 HEAD 冒充。

求解路径为固定粒子数、Lz、内部权重及离散对称性 Basis → 稀疏 OpMat → Fortran ARPACK → L²/C2 标注；不包含 Exact-L 预约化或 gamma SO5 独立坐标构造。

## 复现边界

Julia/FuzzifiED依赖按 `project/Project.toml` 和 `Manifest.toml` 固定。历史 Slurm 文件保留原部署和结果绝对路径，供审阅，不能在新环境未经路径适配直接提交。本次没有运行这些脚本或重新求谱。

大型 .jls 态缓存留在原远端位置，使用历史哈希和路径引用，本次未重新读取其全部内容计算哈希。因此这是源码及成功证据快照，不是含所有大型输入数据的离线可执行镜像。更早复用结果的成功输出存在，但缺少完整提交时源码关联，不将其推断为另一个已恢复版本。

顶层 `SHA256SUMS` 校验本地完整快照；另有独立 zip 归档和校验值。后续修改应复制到新版本，勿覆盖此快照。
''',encoding='utf-8')
 files=sorted(p for p in target.rglob('*') if p.is_file())
 (target/'SHA256SUMS').write_text(''.join(f'{sha(p)}  {p.relative_to(target).as_posix()}\n' for p in files),encoding='utf-8')
 archive=HERE/(s['version']+'.zip')
 if archive.exists(): raise RuntimeError('archive exists')
 with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(target.rglob('*')):
   if p.is_file(): z.write(p,p.relative_to(ROOT))
 release_rows.append({'version':s['version'],'title':s['title'],'time_utc':info['first_successful_launch_utc'],
       'jobs':jobs,'project_files':len(expected),'snapshot_files':len(files)+1,'archive_sha256':sha(archive),'archive_bytes':archive.stat().st_size})
write_json(HERE/'release_index.json',release_rows)
with (HERE/'successful_jobs.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['version','job_id','run','started_utc','finished_utc','entrypoint_sha256','historical_validation']);w.writeheader()
 for r in all_runs:w.writerow({k:r[k] for k in w.fieldnames})
(HERE/'ARCHIVES.sha256').write_text(''.join(f"{r['archive_sha256']}  {r['version']}.zip\n" for r in release_rows),encoding='utf-8')
print(json.dumps(release_rows,ensure_ascii=False,indent=2))
