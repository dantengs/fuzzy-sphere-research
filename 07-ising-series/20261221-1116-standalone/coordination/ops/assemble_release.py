"""Collect result-free build metadata, performance, and the two approved fresh inputs."""
import hashlib
from pathlib import Path

base = Path(__file__).resolve().parents[1]
out = base / 'standalone'
prod = out/'provenance'
def digest(data):
    return hashlib.sha256(data).hexdigest()

def write(dest, data):
    if dest.exists() and dest.read_bytes()!=data:
        raise ValueError('unexpected changes to '+dest.name)
    dest.write_bytes(data)

def portable(data):
    for a,b in (
        ("/nfs/work/researcher/ising_native_20261221/snapshots/build-standalone-1/candidate","$STANDALONE_SRC"),
        ("/nfs/work/researcher/ising_native_20261221/snapshots/build-1/candidate","$EXTENSION_SRC"),
        ("/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python", "$PYTHON"),
        ("/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages/numpy", "$NUMPY"),
        ("/nfs/work/researcher/ising_native_20261221/py-devel/usr/include/python3.9", "$PYTHON_INCLUDE"),
        ("py-devel/usr/include/python3.9/", "$PYTHON_INCLUDE/"),
        ("snapshots/ssl-headers/openssl/", "$OPENSSL_INCLUDE/openssl/"),
    ):
        data = data.replace(a.encode(),b.encode())
    if b'/nfs/' in data or b'\\Users\\' in data or b'/attempts/' in data:
        raise ValueError('private paths')
    return data

# The original paths and outputs stay in the local operational archive.
for file in ('environment','program.out','check.out'):
    write(prod/(file+'.portable'), portable((prod/file).read_bytes()))
for file in ('includes.sha256','numpy-link.sha256','ssl-headers.sha256','gcc11.versions'):
    write(prod/file,portable((base/'deps'/file).read_bytes()))
for file in ('build.out','full.sha256'):
    write(prod/('extension.'+file),portable((base/'build01'/file).read_bytes()))
write(out/'performance'/'Ising_speed.html',(base/'Ising_speed.html').read_bytes())
names={
 'linux/ising-standalone','linux/inputs/boundary.pack','linux/inputs/vector.pack','linux/inputs/inputs.sha256',
 'performance/boundary.json','performance/vector.json','performance/compile.json','performance/timing_v2.csv','performance/Ising_speed.html'
}
names.update('provenance/'+n for n in (
    'binary.sha256','preflight.sha256','full.sha256','shared.sha256','ising-standalone.elf',
    'ising-standalone.ldd','ising-standalone.symbols','environment.portable','program.out.portable',
    'check.out.portable','includes.sha256','numpy-link.sha256','ssl-headers.sha256','gcc11.versions',
    'extension.build.out','extension.full.sha256'))
allow=[]
for n in sorted(names):
    f=out/n
    if f.is_symlink() or not f.is_file() or out.resolve() not in f.resolve().parents:
        raise ValueError('unsafe path')
    allow.append(digest(f.read_bytes())+'  '+n+'\n')
write(out/'release.sha256',''.join(allow).encode())
print('Allowed supplemental files:',len(allow))
