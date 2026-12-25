"""Local verification only; persist counts and skip reasons, never submit jobs."""
import argparse
import json
import os
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "cpp_cpu")]
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
# This repository may contain the previous verification's pure Python mpmath.
# Append (never prepend) so platform-specific NumPy/SciPy in the active venv win.
if (ROOT / ".tmp_caller_deps" / "mpmath").is_dir():
    sys.path.append(str(ROOT / ".tmp_caller_deps"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("python", "cpp", "cluster", "new", "highprecision"), default="new")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    loader = unittest.defaultTestLoader
    if args.suite == "python":
        suite = loader.discover(str(ROOT / "so5_sphere_qmc"), top_level_dir=str(ROOT))
    elif args.suite == "cpp":
        suite = loader.discover(str(ROOT / "cpp_cpu"))
    elif args.suite == "cluster":
        suite = loader.loadTestsFromName("cluster.test_fss_g_cal")
    else:
        names = (["so5_sphere_qmc.test_strang4_and_fss", "so5_sphere_qmc.test_fss_observables",
                  "cluster.test_fss_g_cal", "test_strang4_fss"] if args.suite == "new" else
                 ["so5_sphere_qmc.test_deep_certificate", "so5_sphere_qmc.test_deep_reference"])
        suite = loader.loadTestsFromNames(names)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    summary = {"suite": args.suite, "tests_run": result.testsRun,
               "passed": result.testsRun-len(result.failures)-len(result.errors)-len(result.skipped),
               "failures": [(str(t), tb) for t,tb in result.failures],
               "errors": [(str(t), tb) for t,tb in result.errors],
               "skipped": [(str(t), why) for t,why in result.skipped],
               "allocation_audit": os.getenv("DQCP_AUDIT_NEW") == "1",
               "success": result.wasSuccessful()}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    return int(not result.wasSuccessful())


if __name__ == "__main__":
    raise SystemExit(main())
