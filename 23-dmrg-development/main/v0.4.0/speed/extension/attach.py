"""Opt-in attachment for a *new* two-root worker with frozen original inputs.

This only affects this interpreter. Call once, before importing any spin_dmrg
submodules or instantiating the prior Batch. Stage exactly MODULES in an
independent directory in the new worker's source manifest. The Model, Davidson
implementation, readout, input policy and original files are not replaced.
"""
from hashlib import sha256
from importlib import import_module
from pathlib import Path
import sys


MODULES = ("action","env_share","environment","expand","fastenv","seed","sweep","truncate")
OPTIONS = dict(share_environment=True,share_tables=True,keep_boundary=True,
               coupling_bytes=32<<20,local_only=True,reuse_support=True)


def activate(folder,*,coupling_bytes=32<<20):
    import spin_dmrg
    if type(coupling_bytes) is not int or coupling_bytes<0:
        raise ValueError("expected a nonnegative coupling budget in bytes")
    options = dict(OPTIONS,coupling_bytes=coupling_bytes)
    if any(name.startswith("spin_dmrg.") for name in sys.modules):
        raise RuntimeError("activate in a fresh interpreter before importing the solver")
    root = Path(folder).resolve(strict=True)
    files = sorted(root.iterdir())
    if {f.name for f in files}!={name+".py" for name in MODULES}:
        raise ValueError("expected the isolated eight-module numerical overlay")
    if any(f.is_symlink() or not f.is_file() for f in files):
        raise ValueError("overlay must contain regular files")
    # Resolve just these numerical modules, then restore normal package search.
    spin_dmrg.__path__.insert(0,str(root))
    try:
        for name in MODULES:
            module = import_module("spin_dmrg."+name)
            if Path(module.__file__).resolve().parent!=root:
                raise RuntimeError("unexpected overlay module "+name)
    finally:
        spin_dmrg.__path__.remove(str(root))
    from spin_dmrg import action, sweep
    from env_batch import benchmark
    from env_reuse.views import Views

    class Pair(sweep.Sweeps):
        def __init__(self,*args,**kwargs):
            super().__init__(*args,**kwargs,**options)
            for model in self.models:
                model.action_tables = action.Tables(model)

    sweep.Sweeps = Pair
    benchmark.Batch = Views
    return {path.name:sha256(path.read_bytes()).hexdigest() for path in files}
