"""Read-only Git/source inventory. No checkout, deletion or numerical execution."""
from pathlib import Path
import subprocess, json, collections, hashlib

OUT = Path(__file__).resolve().parent
DQ = Path('E:/CodeXFiles/SO5 DQCP fuzzy sphere')
O5 = Path('E:/CodeXFiles/O5 vector model fuzzy sphere')
ST = Path('E:/CodeXFiles/fuzzy sphere技术学习')
EXT = {'.jl', '.py', '.cpp', '.c', '.h', '.f90', '.sh', '.sbatch', '.ps1'}
def git(repo, *args):
    return subprocess.check_output(['git','-C',str(repo),*args])
def tree(repo, ref):
    rows=[]
    for entry in git(repo,'ls-tree','-r','-l','-z',ref).split(b'\0'):
        if not entry: continue
        info,name=entry.split(b'\t',1)
        mode,kind,oid,size=info.split()
        if kind != b'blob': continue
        rows.append(dict(path=name.decode('utf-8'),oid=oid.decode(),bytes=int(size)))
    return rows
def summarize(rows):
    code=[r for r in rows if Path(r['path']).suffix.lower() in EXT]
    by=collections.defaultdict(list)
    for r in code: by[r['oid']].append(r['path'])
    return dict(files=len(rows),bytes=sum(r['bytes'] for r in rows),code_files=len(code),
        code_bytes=sum(r['bytes'] for r in code),unique_code_blobs=len(by),
        duplicate_groups=[v for v in by.values() if len(v)>1],
        largest_code=sorted(code,key=lambda r:r['bytes'],reverse=True)[:12])
def blobs(repo, ids):
    ids=list(dict.fromkeys(ids))
    raw=subprocess.check_output(['git','-C',str(repo),'cat-file','--batch'],input=('\n'.join(ids)+'\n').encode())
    pos=0; result={}
    for oid in ids:
        end=raw.index(b'\n',pos); hdr=raw[pos:end].split(); size=int(hdr[2]); pos=end+1
        result[oid]=raw[pos:pos+size]; pos+=size+1
    return result
data={'date':'2026-09-14','method':'Git blob identity; code includes tests/launchers, excludes Markdown/data. Counts are per-tip, not summed history.','branches':{},'comparisons':{}}
refs=git(O5,'for-each-ref','--format=%(refname:short)','refs/heads/archive/o5').decode().splitlines()
allrows={}
for label,repo,ref in [('dqcp_exactl',DQ,'e55410c'),('dqcp_exactl_previous',DQ,'aa4c77d'),('dqcp_k',ST,'6cf69dc'),('dqcp_census_local',ST,'270683c')]+[(r,O5,r) for r in refs]:
    rows=tree(repo,ref); allrows[label]=rows
    code=[r for r in rows if Path(r['path']).suffix.lower() in EXT]
    content=blobs(repo,[r['oid'] for r in code]) if code else {}
    record={'repo':str(repo),'ref':ref,'commit':git(repo,'rev-parse',ref).decode().strip(),**summarize(rows)}
    record['code_lines']=sum(len(content[r['oid']].splitlines()) for r in code)
    data['branches'][label]=record

# Current archived census snapshot is not the same as the available study ref.
snap=DQ/'SO5DQCP_branches/so5-dqcp-n11-census-scale_a25da0f/git_snapshot'
rows=[]
for p in snap.rglob('*'):
    if p.is_file():
        b=p.read_bytes(); rows.append(dict(path=p.relative_to(snap).as_posix(),oid=hashlib.sha256(b).hexdigest(),bytes=len(b)))
data['snapshot_a25da0f']=summarize(rows)
data['snapshot_a25da0f']['code_lines']=sum(len((snap/r['path']).read_bytes().splitlines()) for r in rows if Path(r['path']).suffix.lower() in EXT)

a=allrows['dqcp_exactl']; b=allrows['archive/o5/fuzzy-sphere-extensions']
def core_map(rows):
    return {r['path'].split('/lib/ExactLKKCore/',1)[1]:r for r in rows if '/lib/ExactLKKCore/' in r['path']}
am,bm=core_map(a),core_map(b)
data['comparisons']['ExactLKKCore']=[{'relative_path':p,'equal':am[p]['oid']==bm[p]['oid'],'dqcp':am[p],'o5':bm[p]} for p in sorted(am.keys() & bm.keys())]

# Compare only primary sources under lib / src / exact_l / rbm, excluding receipts and copied run inputs.
ap={r['oid']:r for r in a if Path(r['path']).suffix in EXT}
bp=collections.defaultdict(list)
for r in b:
    if Path(r['path']).suffix in EXT: bp[r['oid']].append(r['path'])
data['comparisons']['cross_project_exact_blobs']=[{'dqcp':r['path'],'o5':bp[k]} for k,r in ap.items() if k in bp]
OUT.joinpath('audit_inventory.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
lines=['# Git 分支定量盘点（2026-09-14）','','只读统计；源码扩展名包括 Julia/Python/C/C++/Fortran/启动脚本，含测试。历史分支共享 blob 不计作现行代码重复。字节和行数不直接衡量计算效率。','','| 引用 | commit | 全部文件 | 源码文件 | 源码行数 | 源码字节 | 同 tip 重复组 |','|---|---|---:|---:|---:|---:|---:|']
for label,r in data['branches'].items():
    lines.append(f"| {label} | {r['commit'][:7]} | {r['files']} | {r['code_files']} | {r['code_lines']} | {r['code_bytes']} | {len(r['duplicate_groups'])} |")
r=data['snapshot_a25da0f']; lines += [f"| census 目录快照 | a25da0f（目录标签） | {r['files']} | {r['code_files']} | {r['code_lines']} | {r['code_bytes']} | {len(r['duplicate_groups'])} |",'', '## 两项目 ExactLKKCore 比对','','| 文件 | Git blob 相同 |','|---|---|']
for r in data['comparisons']['ExactLKKCore']: lines.append(f"| {r['relative_path']} | {r['equal']} |")
lines += ['', '完整路径、重复组及大文件清单见 audit_inventory.json；复算：python audit_inventory.py。']
OUT.joinpath('audit_inventory.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print('\n'.join(lines))
