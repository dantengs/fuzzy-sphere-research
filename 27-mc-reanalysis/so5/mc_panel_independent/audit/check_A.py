"""Post-hoc colour-matching check for the three auxiliary ratios. Original output untouched."""
from pathlib import Path
import contextlib,io,sys,os,tempfile,shutil
from importlib.util import spec_from_file_location,module_from_spec
import pandas as pd
here=Path(__file__).resolve().parent
base=here.parent/'A'
def run(module):
    stream=io.StringIO()
    with contextlib.redirect_stdout(stream):module.main()
    return stream.getvalue()
def load(file):
    spec=spec_from_file_location(file.stem,file)
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
e=load(base/'extract_v2.py')
f=load(base/'fit.py')
distance=e.color_dist
def exact(a,b):
    return 0 if distance(a,b)<1e-7 else 1
e.color_dist=exact
cwd=Path.cwd()
try:
    os.chdir(base)
    extracted=run(e)
    old=(base/'A3.txt').read_text(encoding='utf-8-sig')
    diff=[(a,b) for a,b in zip(old.splitlines(),extracted.splitlines()) if a!=b and 'N=' in a]
    assert len(diff)==3
    with tempfile.TemporaryDirectory(dir=here) as d:
        os.chdir(d)
        Path('A3.txt').write_text(extracted,encoding='utf-8')
        corrected=run(f)
        os.chdir(base)
finally:
    os.chdir(cwd)
prev=(base/'A4.txt').read_text(encoding='utf-8-sig')
assert len(prev.splitlines())==len(corrected.splitlines())
panel=None
for old,new in zip(prev.splitlines(),corrected.splitlines()):
    if old.startswith('--- '):panel=old.split()[1]
    if panel in ('Fig2(a)','FigS1(r3)'):assert old==new,(old,new)
(here/'A_strict_extraction.txt').write_text(extracted,encoding='utf8')
(here/'A_strict_fit.txt').write_text(corrected,encoding='utf8')
print('Changed three auxiliary rows. Common observable identical under strict colour matching.')

