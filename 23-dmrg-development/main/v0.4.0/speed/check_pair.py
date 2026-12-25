"""N=6 only. Enter the exact pair worker, protecting even its numerical imports."""
import json
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "qa/n6"))
from gate import filehash, install_guards, need


if __name__ == "__main__":
    tag, role = sys.argv[1:]
    need(tag in ("small", "warm") and role == "pair", "pair QA only")
    cpus = list(map(int, os.environ["DQCP_PINNED"].split(",")))
    need(len(cpus) == 4 and set(cpus) == os.sched_getaffinity(0), "physical cores")
    os.environ["OMP_PLACES"] = ",".join("{%s}" % cpu for cpu in cpus)
    before = install_guards()
    ext = HERE / "extension"
    os.environ["DQCP_ENV_MANIFEST_SHA256"] = "e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac"
    os.environ["DQCP_ENV_MIB"] = "96"
    sys.path.insert(0, str(ext))
    import worker

    need(Path(worker.__file__).resolve() == ext / "worker.py", "unexpected worker")
    sys.argv = [worker.__file__, "qa/n6/gate.py", tag, role]
    # gate.py installs the same restrictions when control passes to the original
    # test. Keep both sets of counters to cover imports and actual computation.
    worker.main()
    need(before["forbidden"] == 0, "forbidden operation before gate")
    print("PAIR_GUARD", tag, filehash(__file__), json.dumps(before), flush=True)
