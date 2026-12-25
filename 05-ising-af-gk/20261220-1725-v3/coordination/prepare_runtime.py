"""Create an isolated Python dependency environment from explicit pinned metadata."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import venv

def sha(data):return hashlib.sha256(data).hexdigest()
def write(path,data):
    with path.open('xb') as stream:stream.write(data);stream.flush();os.fsync(stream.fileno())
    path.chmod(0o400)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ops',required=True,type=Path)
    parser.add_argument('--baseline',required=True,type=Path)
    parser.add_argument('--baseline-sha256',required=True)
    parser.add_argument('--interpreter-sha256',required=True)
    parser.add_argument('--dependency-site',required=True,type=Path)
    args=parser.parse_args();os.umask(0o077)
    ops=args.ops
    if not ops.is_absolute() or '..' in ops.parts or ops.resolve()!=ops or not ops.is_dir() or ops.stat().st_mode & 0o077:
        raise ValueError('existing private absolute OPS directory required')
    baseline_raw=args.baseline.read_bytes()
    if sha(baseline_raw)!=args.baseline_sha256:raise ValueError('baseline inventory digest')
    baseline=json.loads(baseline_raw)
    if sys.version!=baseline['python'] or sha(Path(sys.executable).read_bytes())!=args.interpreter_sha256:
        raise ValueError('base interpreter identity mismatch')
    paths=str(args.dependency_site)+'\n'
    if not args.dependency_site.is_absolute() or not args.dependency_site.is_dir() or sha(paths.encode())!=baseline['pth_sha256']:
        raise ValueError('explicit dependency site mismatch')
    runtime=ops/'runtime'
    if runtime.exists() or (ops/'runtime-inventory.json').exists() or (ops/'RUNTIME_READY.json').exists():
        raise FileExistsError('fresh runtime namespace required')
    write(ops/'RUNTIME_INCOMPLETE.json',json.dumps(dict(kind='infrastructure_only',baseline_sha256=args.baseline_sha256)).encode())
    venv.EnvBuilder(system_site_packages=True,with_pip=False).create(str(runtime))
    python=runtime/'bin/python'
    site=Path(subprocess.check_output([str(python),'-I','-c','import sysconfig;print(sysconfig.get_path("purelib"))'],text=True).strip())
    if runtime not in site.parents:raise ValueError('venv purelib outside runtime')
    write(site/'ising_af_gk_dependencies.pth',paths.encode())
    probe=('import sys,json,numpy,scipy,cryptography;'
           'print(json.dumps({"python":sys.version,"executable":sys.executable,'
           '"modules":{m.__name__:{"version":m.__version__,"path":m.__file__}'
           ' for m in (numpy,scipy,cryptography)}}))')
    record=json.loads(subprocess.check_output([str(python),'-B','-E','-s','-c',probe],text=True))
    record.update(kind='infrastructure_only',pth_sha256=sha(paths.encode()),
                  pyvenv_config=(runtime/'pyvenv.cfg').read_text(),interpreter_sha256=sha(python.read_bytes()))
    if record['modules']!=baseline['modules'] or record['python']!=baseline['python'] or record['pyvenv_config']!=baseline['pyvenv_config'] or record['interpreter_sha256']!=args.interpreter_sha256:
        raise ValueError('runtime live probe differs from pinned metadata')
    data=(json.dumps(record,sort_keys=True,indent=2)+'\n').encode();write(ops/'runtime-inventory.json',data)
    ready=dict(kind='infrastructure_only',status='PYTHON_RUNTIME_READY',executable=str(python),
               inventory_sha256=sha(data),interpreter_sha256=record['interpreter_sha256'],
               baseline_sha256=args.baseline_sha256,science_executed=False,compute_node_verified=False)
    write(ops/'RUNTIME_READY.json',(json.dumps(ready,sort_keys=True,indent=2)+'\n').encode())
    print(json.dumps(ready,sort_keys=True))

if __name__=='__main__':main()
