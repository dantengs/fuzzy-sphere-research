"""Create a study-local dependency environment; no scientific inputs."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import venv

root = Path('/nfs/work/researcher/ising_af_gk_v2_20261220_ops/runtime')
if root.exists():
    raise FileExistsError(root)
venv.EnvBuilder(system_site_packages=True, with_pip=False).create(str(root))
python = root / 'bin/python'
site = Path(subprocess.check_output([str(python), '-I', '-c',
    'import sysconfig;print(sysconfig.get_path("purelib"))'], text=True).strip())
paths = '/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages\n'
(site / 'ising_af_gk_dependencies.pth').write_text(paths)
probe = ('import sys,json,numpy,scipy,cryptography;'
         'print(json.dumps({"python":sys.version,"executable":sys.executable,'
         '"modules":{m.__name__:{"version":m.__version__,"path":m.__file__}'
         ' for m in (numpy,scipy,cryptography)}}))')
result = json.loads(subprocess.check_output([str(python), '-B', '-E', '-s', '-c', probe], text=True))
result['kind'] = 'infrastructure_only'
result['pth_sha256'] = hashlib.sha256(paths.encode()).hexdigest()
result['pyvenv_config'] = (root / 'pyvenv.cfg').read_text()
(root.parent / 'runtime-inventory.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({'status':'RUNTIME_CREATED','kind':'infrastructure_only','executable':str(python)}))
