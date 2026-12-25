import os,json
roots=[
 '/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10scale_f7e1013_merge/mergedcache',
 '/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10fine_f7e1013_retry_afb7f7c6d15f58d8_00p']
out=[]
for root in roots:
    entry=dict(root=root,exists=os.path.isdir(root),files=[])
    if entry['exists']:
        for directory,dirs,files in os.walk(root):
            if os.path.relpath(directory,root).count(os.sep)>=3:dirs[:]=[]
            dirs[:]=[d for d in dirs if not d.startswith(('tmp','.'))]
            for name in files:
                if name.endswith(('.fitzec','.sha256','.csv','.toml','.json')):
                    p=os.path.join(directory,name)
                    entry['files'].append(dict(path=p,bytes=os.stat(p).st_size))
    out.append(entry)
print(json.dumps(out,indent=2))
