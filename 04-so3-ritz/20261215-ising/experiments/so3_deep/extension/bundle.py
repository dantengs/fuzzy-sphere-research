"""Submit and collect blind, single-use jobs with the existing coordinator."""
import sys
from pathlib import Path

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from campaign import build
import importlib.util
module_file = Path(__file__).resolve().parents[2]/"so3_ritz_v1"/"lifecycle.py"
spec = importlib.util.spec_from_file_location("so3_block_lifecycle",module_file)
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)
if Path(runner.__file__).resolve()!=module_file:
    raise RuntimeError("lifecycle origin")
operation = runner.operation


if __name__ == "__main__":
    try:
        if len(sys.argv) == 2:
            build(sys.argv[1])
        else:
            operation(*sys.argv[1:])
    except BaseException:
        sys.exit("SO3-EXTENSION JOB MANAGEMENT BLOCKED")
