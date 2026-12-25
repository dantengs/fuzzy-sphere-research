"""Frozen, label-free reanalysis worker. Execute only from a prepared release."""
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import platform
import sys

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy

FILES = ("masked.py", "masked_projection.py", "masked_spectrum.py", "samples.npz")
STATUS = "EXPLORATORY_REUSED_CHAINS"
SCHEMA = "masked-v1"


def encode(x):
    return (json.dumps(x, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n").encode()


def digest(data):
    return sha256(data).hexdigest()


def runtime():
    return [platform.python_version(), np.__version__, scipy.__version__]


def verify(folder, pin):
    """The caller supplies the digest recorded independently at preparation."""
    ticket = (folder/"ticket.json").read_bytes()
    if digest(ticket) != pin:
        raise ValueError("wrong ticket pin")
    plan = json.loads(ticket)
    if (plan["schema"] != SCHEMA or plan["status"] != STATUS or plan["runtime"] != runtime()
            or set(plan["files"]) != set(FILES) or plan["cases"] != 8):
        raise ValueError("unsupported study or runtime")
    for name in FILES:
        p = folder/name
        if p.is_symlink() or digest(p.read_bytes()) != plan["files"][name]:
            raise ValueError("changed file "+name)
    return plan


def samples(data, plan):
    if digest(data) != plan["files"]["samples.npz"]:
        raise ValueError("sample digest mismatch")
    count = plan["cases"]
    with np.load(io.BytesIO(data), allow_pickle=False) as z:
        fields = {prefix+str(i) for prefix in ("c", "w") for i in range(count)}
        if len(z.files) != len(fields) or set(z.files) != fields:
            raise ValueError("only anonymous numerators and weights allowed")
        for i in range(count):
            c, w = z[f"c{i}"], z[f"w{i}"]
            if (w.dtype != np.float64 or c.dtype != np.float64 or w.ndim != 1
                    or w.size < 64 or w.size % 32 or not np.all(w > 0)
                    or c.ndim != 4 or c.shape[0] != w.size or c.shape[1] < 8
                    or c.shape[2:] != (2,2) or not np.array_equal(c, c.swapaxes(-1, -2))
                    or not np.isfinite(c).all() or not np.isfinite(w).all()):
                raise ValueError("invalid anonymous sample")
            train = np.arange(w.size) < w.size//2
            c.flags.writeable = w.flags.writeable = train.flags.writeable = False
            yield str(i), c, w, train


def restrict(folder):
    """Best-effort Python I/O audit, not OS sandboxing. Read inputs before entering this scope."""
    system = Path(sys.base_prefix).resolve()
    # A venv may keep SciPy outside the interpreter tree. Load both fitting
    # modules now so the audit hook need not allow reads from the venv.
    import scipy.linalg
    import scipy.optimize

    # On Windows, Python may invoke ver once during the first NumPy/SciPy import.
    platform.machine()
    def audit(event, args):
        if event in ("socket.connect", "socket.getaddrinfo", "subprocess.Popen", "os.system"):
            raise RuntimeError("external access during fitting")
        if event == "open" and isinstance(args[0], (str,bytes)):
            p = Path(os.fsdecode(args[0])).resolve()
            if p == folder/"estimates.json" and args[1] in ("x", "xb"):
                return
            if p.parent == folder and p.name in FILES[:3] and args[1] in ("r", "rb"):
                return
            if not p.is_relative_to(system) or args[1] not in ("r","rb"):
                raise RuntimeError("unregistered file access: "+str(p))
    sys.addaudithook(audit)


def run(folder, pin):
    if not (sys.flags.isolated and sys.dont_write_bytecode):
        raise ValueError("use python -I -B")
    if {p.name for p in folder.iterdir()} != {*FILES, "ticket.json"}:
        raise ValueError("use a fresh sealed directory, with no previous results")
    plan = verify(folder, pin)
    batch = list(samples((folder/"samples.npz").read_bytes(), plan))
    restrict(folder)
    # Load the exact checked implementation bytes without adding a search directory.
    methods = {}
    for name in ("projection", "spectrum"):
        path = folder/("masked_"+name+".py")
        source = path.read_bytes()
        if digest(source) != plan["files"][path.name]:
            raise ValueError("changed implementation")
        import types
        module = types.ModuleType(path.stem)
        sys.modules[path.stem] = module
        exec(compile(source, str(path), "exec"), module.__dict__)
        methods[name] = module.analyze
    results = {}
    for tag, c, w, train in batch:
        results[tag] = {k:fn(c,w,train) for k,fn in methods.items()}
        print("Completed anonymous case", tag, flush=True)
    raw = encode(dict(status=STATUS, ticket=pin, cases=results))
    with (folder/"estimates.json").open("xb") as f:
        f.write(raw)
    print("SHA256", digest(raw))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("python -I -B masked.py TICKET_SHA256")
    run(Path(__file__).resolve().parent, sys.argv[1])
