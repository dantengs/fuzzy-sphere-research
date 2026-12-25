"""Offline entry point from a source distribution. No installation needed."""
from pathlib import Path
import sys


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
    from so3_ritz.cli import main
    raise SystemExit(main())
