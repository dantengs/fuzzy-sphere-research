"""Run small archived model tests locally. No downloads, remote jobs or chain data."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
COMMON = ROOT / "01-so5-pqmc/20261211-v2"
TESTS = {
    "so5": (COMMON, "dqcp_v2/tests", "test_foundation"),
    "ising": (ROOT / "03-ising-sphere/20261211-ising", "fuzzy_ising_3d_v2/tests", "test_fuzzy_ising_3d"),
    "gny": (ROOT / "03-ising-sphere/20261210-gny", "ising_sphere_v2/tests", "test_ising_sphere"),
}
QUICK = {
    "so5": ["ModelTests", "PropagatorTests.test_centered_hs_infinitesimal_generator_matches_ed",
            "EDTests.test_finite_theta_spin_changing_sector", "StabilizationTests"],
    "ising": ["TestFuzzyIsing3D.test_multipole_and_hs_operator_identities",
              "TestFuzzyIsing3D.test_unequal_time_general_qr_vs_dqcp_v2_and_fock"],
    "gny": ["ModelAndPropagatorTests", "ExactDiagonalizationAndWickTests.test_fixed_path_fock_lift_dqcp_v2_and_50_digit_precision"],
}


def run(model, full):
    package, directory, module = TESTS[model]
    tests = [module] if full else [module + "." + case for case in QUICK[model]]
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(str(p) for p in dict.fromkeys([package, COMMON]))
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env[key] = "1"
    print(f"\n[{model}] {directory}/{module}.py", flush=True)
    return subprocess.run([sys.executable, "-B", "-m", "unittest", "-v", *tests],
                          cwd=package / directory, env=env).returncode


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", nargs="?", default="all", choices=["all", *TESTS])
    parser.add_argument("--full", action="store_true",
                        help="run all tests from these three modules, including small sampling comparisons")
    args = parser.parse_args()
    selected = TESTS if args.model == "all" else [args.model]
    raise SystemExit(max(run(key, args.full) for key in selected))

