"""Reproduce E1 with the identity at t=0 exact. Run in a fresh directory only."""
import hashlib, json, os, subprocess, sys
from pathlib import Path
from datetime import datetime, timezone

base = Path(__file__).resolve().parent
source = base / "evolution"
dest = base / "evolution_fixed"
dest.mkdir(exist_ok=False)
lock = json.loads((source/'RUN.lock.json').read_bytes())['hashes']
for name, expected in lock.items():
    buf = (source/name).read_bytes()
    assert hashlib.sha256(buf).hexdigest()==expected
    if name=='checks.json':
        continue
    if name=='flow.py':
        old=b'        latent=z+.5'
        assert buf.count(old)==1
        buf=buf.replace(old, old+b'\n        latent[-1]=u  # t=0, exact initial value even if u is very small')
    if name=='fit.py':
        buf=buf.replace(b"run_id='E1_01'",b"run_id='E1_identity_fix'")
    (dest/name).write_bytes(buf)
env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
def run(*args):
    subprocess.run([sys.executable,'-B',*args],env=env,cwd=dest,check=True)
run("check.py")
run("-c",'''from flow import *
u=np.array([1e-35, .25, .75])
assert (u[0]-.5)+.5==0
for br in BRANCHES:
    model=Model(np.array([97,193]),np.arange(3),np.ones((2,3))*.3,np.ones((2,3))*.01,'linear',br)
    x=model.start(0)
    x[:3]=u
    f=model.evaluate(x)
    assert np.array_equal(f['latent'][-1],u)
    assert np.array_equal(f['pred'][-1],u)
print("8/8 t=0 checks passed")''')
(dest/'CORRECTION.json').write_text(json.dumps({
    'UTC':datetime.now(timezone.utc).isoformat(),
    'purpose':'Fix cancellation at zero evolution time, restore exact initial value. Otherwise same E1 plan, 36 groups and starts. The first run remains separately archived.',
    'regression_test':'Every branch returned the initial values exactly including 1e-35 at t=0.',
    'generator_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2))
run("fit.py")
print("Corrected run sealed")
