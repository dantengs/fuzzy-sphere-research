"""Launch the original calibration pair script in a fresh instrumented worker."""
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
import sys


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def main():
    if len(sys.argv)!=4 or sys.argv[3]!="pair":
        raise ValueError("usage: worker.py path/to/solve14.py point pair")
    _,script,point,role = sys.argv
    root = Path(__file__).resolve().parent
    manifest = root/"bundle.sha256"
    identity = digest(manifest)
    require(identity==os.environ["DQCP_ENV_MANIFEST_SHA256"],"extension identity differs")
    for line in manifest.read_text().splitlines():
        expected,filename = line.split("  ",1)
        path = (root/filename).resolve(strict=True)
        require(root in path.parents and digest(path)==expected,"extension mismatch: "+filename)
    budget = int(os.environ.get("DQCP_ENV_MIB","32"))
    original = Path(script).resolve(strict=True)
    # Keep the original script's import resolution for all project modules.
    # The extension directory contains no copy of spin_dmrg or env_batch.
    import spin_dmrg
    base = Path(spin_dmrg.__file__).resolve().parent
    from attach import activate
    hashes = activate(root/"overlay",coupling_bytes=budget<<20)
    from spin_dmrg import channels, checkpoint, davidson, sweep
    from env_batch import benchmark
    from env_reuse.views import Views
    for mod in (channels,checkpoint,davidson):
        require(Path(mod.__file__).resolve().parent==base,"unexpected original module: "+mod.__name__)
    require(sweep.Model is channels.Model and sweep.solve is davidson.solve and benchmark.Batch is Views,
            "inconsistent numerical extension")
    require(Path(sweep.__file__).resolve().parent==root/"overlay","missing sweep extension")
    info = dict(bundle=identity,commit=(root/"source.commit").read_text().strip(),
                coupling_mib=budget,solver=script,solver_sha256=digest(original),
                channels=str(channels.__file__),channels_sha256=digest(Path(channels.__file__)),
                batch=str(benchmark.__file__),overrides=hashes)
    print("PAIR_EXTENSION",json.dumps(info,sort_keys=True),flush=True)
    sys.path.insert(0,str(original.parent))
    sys.argv = [script,point,role]
    runpy.run_path(script,run_name="__main__")


if __name__=="__main__":
    main()
