"""Item 1b and relevant regression tests, with explicit native exclusions on Windows."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import platform
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT/'cpp_cpu')]
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--suite', choices=('all', 'bracket'), default='all')
    args = parser.parse_args()
    loader = unittest.defaultTestLoader
    suite = unittest.TestSuite()
    if args.suite == 'all':
        suite.addTests(loader.discover(str(ROOT/'so5_sphere_qmc'), top_level_dir=str(ROOT)))
    modules = ('cluster.test_bracket_spectroscopy',)
    if args.suite == 'all':
        modules += ('cluster.test_fss_g_cal', 'cpp_cpu.test_g_cal_analysis', 'cpp_cpu.test_g_cal_runner')
    for module in modules:
        suite.addTests(loader.loadTestsFromName(module))
    excluded = []
    classes = ('cpp_cpu.test_operator_dsl.OperatorDSLTests', 'cpp_cpu.test_high_rank_runner.RunnerTests',
               'cpp_cpu.test_stress_integration.StressAnalysisIntegration',
               'cpp_cpu.test_stress_wick.TensorCoefficientTests',
               'cpp_cpu.test_stress_wick.StressWickTests',
               'cpp_cpu.test_stress_ed.StressInteractingEDTests',
               'cpp_cpu.test_high_rank_framework.HighRankFramework',
               'cpp_cpu.test_high_rank_integration.HighRankIntegration') if args.suite == 'all' else ()
    for cls in classes:
        tests = loader.loadTestsFromName(cls)
        for test in tests:
            name = test._testMethodName
            if not sys.platform.startswith('linux') and (name.startswith('test_native_') or
                    name == 'test_projected_ed_and_real_richardson_energy' or
                    cls in ('cpp_cpu.test_stress_wick.StressWickTests',
                            'cpp_cpu.test_stress_ed.StressInteractingEDTests',
                            'cpp_cpu.test_high_rank_framework.HighRankFramework',
                            'cpp_cpu.test_high_rank_integration.HighRankIntegration')):
                excluded.append(test.id())
            else:
                suite.addTest(test)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    import numpy
    import scipy
    record = {'suite': args.suite, 'python': platform.python_version(), 'numpy': numpy.__version__, 'scipy': scipy.__version__,
              'platform': sys.platform, 'tests_run': result.testsRun,
              'passed': result.testsRun-len(result.skipped)-len(result.errors)-len(result.failures),
              'failures': [(str(t), detail) for t, detail in result.failures],
              'errors': [(str(t), detail) for t, detail in result.errors],
              'skipped': [(str(t), reason) for t, reason in result.skipped],
              'excluded_native_regressions': excluded,
              'exclusion_reason': 'Linux ELF C++ shared object cannot execute on Windows',
              'success': result.wasSuccessful()}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(record, indent=2)+'\n', encoding='utf-8')
    return int(not result.wasSuccessful())


if __name__ == '__main__':
    raise SystemExit(main())
