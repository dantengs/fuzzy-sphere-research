import json, pathlib, os
out=[]
for p in pathlib.Path('/proc').glob('[0-9]*'):
    try:
        if (p/'comm').read_text().strip()!='julia': continue
        masks={tuple(sorted(os.sched_getaffinity(int(t.name)))) for t in (p/'task').iterdir()}
        checks=[]
        for mask in masks:
            cores=[]
            for c in mask:
                q=pathlib.Path('/sys/devices/system/cpu')/('cpu'+str(c))/'topology'
                cores.append(((q/'physical_package_id').read_text().strip(),(q/'core_id').read_text().strip()))
            checks.append(dict(allowed_cpus=len(mask),physical_cores=len(set(cores)),smt_siblings_used=len(mask)!=len(set(cores))))
        out.append(dict(pid=p.name,threads=len(list((p/'task').iterdir())),affinity_checks=checks))
    except (FileNotFoundError,ProcessLookupError): pass
print(json.dumps(out))
