from pathlib import Path
import sys,difflib,shutil,subprocess,os
d=Path(__file__).resolve().parent
src=d/'stage3'
shutil.copytree(d/'stage',src)
p=src/'frontend/masked.py'
orig=p.read_text()
s=orig.replace('        source = path.read_bytes()', '        with open(path, "rb") as f:\n            source = f.read()').replace('with (folder/"estimates.json").open("xb") as f:', 'with open(folder/"estimates.json", "xb") as f:')
s=s.replace("import scipy\n","import scipy\nimport scipy.linalg\nimport scipy.optimize\n")
assert s!=orig
p.write_text(s)
(d/'py39-3.diff').write_text(''.join(difflib.unified_diff(orig.splitlines(True),s.splitlines(True),fromfile='git/frontend/masked.py',tofile='stage3/frontend/masked.py')))
subprocess.run([sys.executable,'-B','-m','unittest','-v','tests.test_mask_archive'],check=True,cwd=src)
