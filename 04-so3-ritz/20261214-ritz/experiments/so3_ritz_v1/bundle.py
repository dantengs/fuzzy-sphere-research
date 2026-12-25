"""Submit and collect blind, single-use jobs with the existing coordinator."""
import sys
from pathlib import Path

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from campaign import build
from lifecycle import operation


if __name__ == "__main__":
    try:
        if len(sys.argv) == 2:
            build(sys.argv[1])
        else:
            operation(*sys.argv[1:])
    except BaseException:
        sys.exit("SO3-RITZ JOB MANAGEMENT BLOCKED")
