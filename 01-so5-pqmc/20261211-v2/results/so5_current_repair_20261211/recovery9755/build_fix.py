"""Transplant only the validator, never the workspace's other backend changes."""
import hashlib, json, tarfile, difflib
from pathlib import Path

here = Path(__file__).resolve().parent
archive = here.parent / 'source.tar.gz'
def sha(b):
    return hashlib.sha256(b).hexdigest()

assert sha(archive.read_bytes()) == '8924d7733610706b0d10042fde65b8f4b9a8891dffe819836416fc7b5049c1ad'
name = 'dqcp_v2/stabilization.py'
with tarfile.open(archive) as tar:
    old = tar.extractfile(name).read().decode()
new = Path(name).read_text(encoding='utf8')
def validator(src):
    return src[src.index('def _validate_dd_cuts('):src.index('def _validate_dd_pairs(')]
patched = old.replace(validator(old), validator(new))
assert old != patched
(here / 'stabilization_fixed.py').write_bytes(patched.encode())
(here / 'validator.diff').write_bytes(''.join(difflib.unified_diff(old.splitlines(True),
    patched.splitlines(True), 'original/' + name, 'checked/' + name)).encode())
print(sha(old.encode()), sha(patched.encode()))
