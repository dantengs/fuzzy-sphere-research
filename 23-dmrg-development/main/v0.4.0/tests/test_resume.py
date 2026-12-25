"""Compare continuation in a fresh process with an uninterrupted second sweep."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import warnings

import numpy as np

from spin_dmrg.checkpoint import save, restore
from spin_dmrg.sweep import Sweeps, end_sites
from spin_dmrg.verify import verify


def config(n):
    return dict(N=n, g=.957361, threads=1, seed=1200702+n*10000,
                init_cap={4:12,6:64}[n], extra=2, tol=1.e-9, space=32)


def same(a, b):
    assert a[0] == b[0] and a[1].keys() == b[1].keys()
    for k in [0,*a[1]]:
        x,y = (s[1][k] if k else s[2] for s in (a,b))
        assert list(x) == list(y)
        for q in x:
            np.testing.assert_array_equal(x[q],y[q])


def checks(s):
    return verify(end_sites(s.N,s.frames,s.x,not s.rev), .957361, 1)


def worker(path, cfg):
    records,state = restore(path,cfg,generation=1)
    run = Sweeps(**cfg, state=state)
    records.append(run.sweep(cfg["init_cap"]))
    save(path/"branch", cfg, records, run.state())
    (path/"checks.json").write_text(json.dumps(checks(run), allow_nan=False))


def trial(n, path):
    cfg = config(n)
    run = Sweeps(**cfg)
    assert restore(path,cfg) == (None,None)
    history = [run.sweep(cfg["init_cap"])]
    with np.testing.assert_raises(ValueError):
        save(path, cfg, history, (run.rev, {1:run.frames[1]}, run.x))
    save(path,cfg,history,run.state())
    saved,first = restore(path,cfg)
    same(first,run.state())
    assert saved == history
    history.append(run.sweep(cfg["init_cap"]))
    latest = save(path,cfg,history,run.state())
    second = restore(path,cfg)
    same(second[1],run.state())
    assert second[0] == history
    # An explicit read must not silently use the current generation.
    same(first,restore(path,cfg,generation=1)[1])
    subprocess.run([sys.executable,"-Bu",__file__,str(n),str(path)],check=True)
    branch,state = restore(path/"branch",cfg)
    assert branch[0] == history[0] and state[0] == run.rev
    diff = max(abs(np.asarray(s["aux"])-t["aux"]).max()
               for s,t in zip(history[-1]["records"],branch[-1]["records"]))
    assert diff < 1.e-8
    actual = checks(run)
    other = json.loads((path/"checks.json").read_text())
    error = max(abs(x[k]-y[k]) for x,y in zip(actual,other) for k in x)
    assert error < 1.e-8
    with np.testing.assert_raises(RuntimeError):
        restore(path,dict(cfg,seed=42))
    with np.testing.assert_raises(RuntimeError):
        save(path,cfg,history,run.state())
    with np.testing.assert_raises(FileNotFoundError):
        restore(path,cfg,generation=3)
    (path/".staging-interrupted").mkdir()
    (latest/"state.npz").write_bytes(b"interrupted test payload")
    with np.testing.assert_raises(RuntimeError):
        restore(path,cfg,generation=2)
    with warnings.catch_warnings(record=True) as warns:
        warnings.simplefilter("always")
        records,state = restore(path,cfg)
        assert len(warns)==1 and "checksum mismatch" in str(warns[0].message)
    same(state,first)
    assert records == saved
    new = save(path,cfg,history,run.state())
    assert new.name == "generation_00000003"
    same(restore(path,cfg)[1],run.state())
    print(json.dumps(dict(N=n, max_aux_error=float(diff), max_check_error=error,
                          exact_reload=True, fallback=True, identity_gate=True)))


if __name__ == "__main__":
    n = int(sys.argv[1])
    if len(sys.argv)==2:
        with TemporaryDirectory(prefix="resume-test-") as tmp:
            trial(n,Path(tmp))
    else:
        worker(Path(sys.argv[2]),config(n))
