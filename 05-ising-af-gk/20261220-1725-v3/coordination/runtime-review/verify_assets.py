"""Read-only byte, path and setup-metadata audit. Never import Julia or model code."""
import hashlib
import json
import os
from pathlib import Path
import re
import stat
from datetime import datetime, timezone

ROOT = Path('/nfs/work/researcher/ising_af_gk_v3_20261220_ops/fuzzified')
INVENTORY = '71bad1b2399c0cb7078f4eeea9f58de7da59469cb6d7851de5b8eb4eb449dfaf'
BINDINGS = '632c0dc9fb4cb8ce0ce1bb7e478fafe7efdede973363ad04f958bf01d99dd355'
started = datetime.now(timezone.utc).isoformat()


def digest(path, algorithm='sha256', header=b''):
    before = path.stat()
    h = hashlib.new(algorithm); h.update(header)
    with path.open('rb') as stream:
        for data in iter(lambda: stream.read(1024*1024), b''):
            h.update(data)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
        raise ValueError('file changed during hash: '+str(path))
    return h.hexdigest()


def git_tree(directory):
    rows = []
    for entry in os.scandir(directory):
        p = Path(entry.path); mode = p.lstat().st_mode
        name = os.fsencode(entry.name)
        if stat.S_ISDIR(mode):
            order = name+b'/'; gitmode = b'40000'; value = git_tree(p)
        elif stat.S_ISLNK(mode):
            order = name; gitmode = b'120000'; data = os.fsencode(os.readlink(p))
            value = hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).digest()
        elif stat.S_ISREG(mode):
            order = name; gitmode = b'100755' if mode & 0o111 else b'100644'
            value = bytes.fromhex(digest(p, 'sha1', b'blob '+str(p.stat().st_size).encode()+b'\0'))
        else:
            raise ValueError('special source entry')
        rows.append((order, gitmode+b' '+name+b'\0'+value))
    body = b''.join(row for _, row in sorted(rows))
    return hashlib.sha1(b'tree '+str(len(body)).encode()+b'\0'+body).digest()


assert digest(ROOT/'fuzzified-runtime-inventory.json') == INVENTORY
assert digest(ROOT/'runtime-file-bindings.json') == BINDINGS
inv = json.loads((ROOT/'fuzzified-runtime-inventory.json').read_text())
manifest = json.loads((ROOT/'runtime-file-bindings.json').read_text())
assert inv['schema'] == 'fuzzified-runtime-inventory/1'
assert manifest['schema'] == 'runtime-file-bindings/1'
roots = [ROOT/'runtime/julia-1.11.7', ROOT/'project-r4', ROOT/'depot-r4']
for root in roots:
    assert root.resolve(strict=True) == root and not root.is_symlink()
allowed_system = {'/usr/lib64/'+name for name in (
    'ld-linux-x86-64.so.2','libc.so.6','libdl.so.2','libm.so.6','libpthread.so.0','librt.so.1')}
actual_files = set(); actual_links = {}; writable = []; total_bytes = 0


def register(path):
    p = Path(os.path.abspath(str(path)))
    for ancestor in list(p.parents)[::-1]+[p]:
        if ancestor.is_symlink():
            actual_links[str(ancestor)] = os.readlink(ancestor)
    resolved = p.resolve(strict=True)
    if resolved.is_file():
        actual_files.add(str(resolved))


for root in roots:
    if root.stat().st_mode & 0o222: writable.append(str(root))
    for base, dirs, files in os.walk(root, followlinks=False):
        for name in dirs+files:
            p = Path(base)/name
            if p.is_symlink():
                register(p)
            else:
                if p.stat().st_mode & 0o222: writable.append(str(p))
                if p.is_file(): register(p)
for name in inv['metadata']['loaded_libraries']:
    register(Path(name))
assert actual_files == set(manifest['files']), 'regular-file inventory differs'
assert actual_links == manifest['symlinks'], 'symlink inventory differs'
assert not writable, 'write bits remain on asset files/directories'
for name, expected in manifest['files'].items():
    path = Path(name)
    assert path.is_absolute() and not path.is_symlink() and path.resolve(strict=True) == path
    assert any(root in path.parents for root in roots) or name in allowed_system, 'file outside approved bounds'
    assert path.is_file() and digest(path) == expected, 'file digest mismatch: '+name
    total_bytes += path.stat().st_size
for name, literal in manifest['symlinks'].items():
    path = Path(name); resolved = path.resolve(strict=True)
    assert path.is_symlink() and os.readlink(path) == literal
    assert any(root == resolved or root in resolved.parents for root in roots) or (name == '/lib64' and str(resolved) == '/usr/lib64'), 'link escapes bounds'
loaded = []
for original in inv['metadata']['loaded_libraries']:
    canonical = str(Path(original).resolve(strict=True))
    assert canonical in manifest['files']
    loaded.append(dict(original=original, canonical=canonical, sha256=manifest['files'][canonical]))
assert inv['fuzzified']['library'] in inv['metadata']['loaded_libraries']
assert digest(Path(inv['julia']['executable'])) == inv['julia']['executable_sha256']
installed = git_tree(Path(inv['fuzzified']['source'])).hex()
assert installed == inv['fuzzified']['registered_tree_sha1'] == 'c2b1d1622d0b8d9d652a19cf19b341de4e673385'
artifacts = {}
for p in (roots[2]/'artifacts').iterdir():
    if p.is_dir() and re.fullmatch('[0-9a-f]{40}', p.name):
        actual = git_tree(p).hex(); artifacts[p.name] = actual
        assert actual == p.name, 'artifact tree differs from content address'
validation = inv['nonphysical_validation']
for field, checksum in [('metadata','metadata_sha256'),('syntax_record','syntax_sha256'),('terminal_record','terminal_sha256')]:
    assert digest(Path(validation[field])) == validation[checksum]
attempts = {}
for number, job in [(1,'32038'),(2,'32041'),(3,'32042'),(4,'32043')]:
    directory = ROOT/('install-attempt-'+str(number))
    assert directory.is_dir()
    files = {}
    for base, dirs, names in os.walk(directory, followlinks=False):
        for name in names:
            p = Path(base)/name
            assert not p.is_symlink() and p.is_file()
            files[str(p.relative_to(directory))] = dict(sha256=digest(p), bytes=p.stat().st_size)
    terminal = directory/'terminal-scheduler.txt'
    assert terminal.is_file()
    record = terminal.read_text()
    assert 'JobId='+job+' ' in record
    states = re.findall(r'(?:^|\s)JobState=(\S+)', record)
    assert len(states) == 1 and states[0] in {'COMPLETED','FAILED','CANCELLED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY'}
    attempts[str(number)] = dict(job=job, state=states[0], files=files)
report = dict(schema='runtime-independent-assets-review/1', started_utc=started,
    finished_utc=datetime.now(timezone.utc).isoformat(), scope='byte/path/metadata only; no Julia or scientific execution',
    inventory_sha256=INVENTORY, file_manifest_sha256=BINDINGS, regular_files_verified=len(actual_files),
    symlinks_verified=len(actual_links), total_regular_bytes=total_bytes, readonly_asset_roots=[str(p) for p in roots],
    writable_asset_entries=writable, installed_fuzzified_git_tree=installed, verified_artifact_trees=artifacts,
    loaded_library_origins=loaded, setup_attempts=attempts, physics_executed=False)
print(json.dumps(report, sort_keys=True))
